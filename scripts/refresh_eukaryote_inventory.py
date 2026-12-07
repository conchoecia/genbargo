"""Build the routine inventory from the public eukaryotic Chromosome and Complete Genome cohort."""

import argparse
import csv
import gzip
import io
import json
import os
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from tempfile import NamedTemporaryFile

from animal_publication_snapshot import Archive, chunks

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genbargo.scope import ACCESSION, ENTREZ_SCOPE, EUKARYOTA, LEVELS  # noqa: E402
from genbargo.scrape import download_summary_json  # noqa: E402


def datasets_records(path):
    records = {}
    with path.open() as stream:
        for line in stream:
            record = json.loads(line)
            acc = record["accession"]
            level = record["assembly_info"]["assembly_level"]
            organism = record["organism"]
            if level not in LEVELS or not ACCESSION.fullmatch(acc):
                raise ValueError(f"Unexpected Datasets record: {acc}, {level}")
            metadata = (level, str(organism["tax_id"]), organism["organism_name"])
            if acc in records and records[acc] != metadata:
                raise ValueError(f"Conflicting Datasets records for {acc}")
            records[acc] = metadata
    if not records:
        raise ValueError("Empty Datasets cohort")
    return records


def collect(archive, datasets_path, output, day):
    ids = archive.frame(ENTREZ_SCOPE)
    if not ids:
        raise ValueError("Empty eukaryotic assembly cohort")

    def batch(group):
        result = archive.request("esummary", {"db": "assembly", "id": ",".join(group)})["result"]
        if set(result["uids"]) != set(group):
            raise ValueError("Incomplete Assembly summary batch")
        rows = []
        for uid in group:
            record = result[uid]
            level = record["assemblystatus"]
            if level not in LEVELS:
                raise ValueError(f"Assembly level changed for UID {uid}; refresh the snapshot")
            alias = record.get("synonym") or {}
            accessions = {a for a in (record["assemblyaccession"], alias.get("genbank"), alias.get("refseq")) if a}
            if not accessions or not all(ACCESSION.fullmatch(a) for a in accessions):
                raise ValueError(f"Invalid assembly accession in UID {uid}")
            rows.extend((acc, uid, level, str(record["taxid"]), record["organism"]) for acc in sorted(accessions))
        return rows

    rows = []
    with ThreadPoolExecutor(3) as pool:
        for group in pool.map(batch, chunks(sorted(ids), 120)):
            rows.extend(group)
    datasets = datasets_records(datasets_path)
    entrez_accessions = {row[0] for row in rows}
    counts = Counter(dict((r[1], r[2]) for r in rows).values())
    rows = [(*row, datasets[row[0]][0] if row[0] in datasets else "") for row in rows]
    for acc in datasets.keys() - entrez_accessions:
        level, taxid, organism = datasets[acc]
        rows.append((acc, "", "", taxid, organism, level))
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, delete=False) as tmp:
        name = tmp.name
    try:
        with open(name, "wb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                writer = csv.writer(text, delimiter="\t", lineterminator="\n")
                writer.writerow(
                    (
                        "accession",
                        "assembly_uid",
                        "entrez_assembly_level",
                        "taxid",
                        "organism",
                        "datasets_assembly_level",
                        "snapshot_date",
                    )
                )
                writer.writerows((*row, day.isoformat()) for row in sorted(rows))
        os.chmod(name, 0o644)
        os.replace(name, output)
    finally:
        Path(name).unlink(missing_ok=True)
    print(
        f"{len(ids):,} Entrez records {dict(counts)}, {len(datasets):,} Datasets versions, "
        f"{len(entrez_accessions | datasets.keys()):,} distinct exact versions combined"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, required=True, help="fresh local directory, reuse to resume this snapshot"
    )
    parser.add_argument("--date", type=date.fromisoformat, required=True)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "assembly_specifications/eukaryote_inventory.tsv.gz",
    )
    args = parser.parse_args()
    archive = Archive(args.cache)
    dataset = args.cache / "eukaryote_chromosome_complete.jsonl"
    if not dataset.exists():
        with NamedTemporaryFile(dir=args.cache, delete=False) as partial:
            tmp = Path(partial.name)
        try:
            download_summary_json(EUKARYOTA, tmp)
            datasets_records(tmp)
            tmp.replace(dataset)
        finally:
            tmp.unlink(missing_ok=True)
    collect(archive, dataset, args.output, args.date)
