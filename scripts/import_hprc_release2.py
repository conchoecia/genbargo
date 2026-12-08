"""Match the HPRC2 producer manifest to public GenBank assembly versions and haplotypes."""

import argparse
import csv
import hashlib
import sqlite3
from pathlib import Path

DIGEST = "9311710555ca61ab0227a09c2bf3194dc666f60c76ab691b1d6c1553b5f93ef1"
SWAPPED = {"HG01978", "HG02257", "HG03516"}


def extract(manifest, index):
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("The Release 2 manifest differs from the reviewed October 2025 revision")
    builds = dict(index.execute("SELECT accession,assembly_name FROM assemblies"))
    matches = {}
    with manifest.open(newline="") as stream:
        for line, r in enumerate(csv.DictReader(stream), 2):
            if r["source"] != "hprc" or r["sample_id"] in SWAPPED:
                continue
            acc = r["genbank_accession"]
            haplotype, separator, _ = r["assembly_name"].partition("_hprc_")
            if (
                not separator
                or not haplotype.startswith(r["sample_id"] + "_")
                or not builds.get(acc, "").casefold().startswith(haplotype.casefold() + "_")
            ):
                continue
            if acc in matches:
                raise ValueError(f"Duplicate assembly in release manifest at row {line}")
            matches[acc] = line
    return matches


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("evidence_index", type=Path, help="Decompressed public annotation SQLite file")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with sqlite3.connect(args.evidence_index.resolve().as_uri() + "?mode=ro", uri=True) as db:
        matches = extract(args.manifest, db)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("accession", "manifest_row"))
        writer.writerows(sorted(matches.items()))
    print(f"Matched {len(matches)} exact HPRC-produced versions")
