"""Annotate the dated public eukaryote inventory with publications and archive policy evidence."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import sys
from datetime import date
from pathlib import Path
from tempfile import NamedTemporaryFile

from animal_publication_literature import records
from animal_publication_snapshot import table
from evidence_snapshots import snapshot as evidence_snapshot

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from genbargo import scope  # noqa: E402

INVENTORY = ROOT / "assembly_specifications/eukaryote_inventory.tsv.gz"


def complete_inventory(snapshot, datasets, day):
    with gzip.open(INVENTORY, "rt") as src:
        items = list(csv.DictReader(src, delimiter="\t"))
    if {r["snapshot_date"] for r in items} != {day}:
        raise ValueError("Use the collection date of the packaged inventory")
    expected_pairs = {(r["accession"], r["assembly_uid"]) for r in items if r["assembly_uid"]}
    actual = records(snapshot / "assembly_records.tsv")
    if {(r["accession"], r["uid"]) for r in actual} != expected_pairs:
        raise ValueError("Entrez records have changed since the inventory. Refresh the inventory first.")
    rows = {r["accession"]: r for r in records(snapshot / "assemblies.tsv")}
    fields = list(next(iter(rows.values())))
    dataset_levels = {}
    with datasets.open() as stream:
        for line in stream:
            r = json.loads(line)
            acc = r["accession"]
            dataset_levels[acc] = r["assembly_info"]["assembly_level"]
            if acc in rows:
                continue
            a, org = r["assembly_info"], r["organism"]
            row = dict.fromkeys(fields, "")
            row.update(
                accession=acc,
                species=org["organism_name"],
                taxid=str(org["tax_id"]),
                assembly_name=a["assembly_name"],
                biosample=(a.get("biosample") or {}).get("accession", ""),
                record_date=a["release_date"],
                projects=a.get("bioproject_accession", ""),
                latest_uid=int(a.get("assembly_status") == "current"),
            )
            rows[acc] = row
    expected_levels = {r["accession"]: r["datasets_assembly_level"] for r in items if r["datasets_assembly_level"]}
    if dataset_levels != expected_levels or set(rows) != {r["accession"] for r in items}:
        raise ValueError("Datasets versions have changed since the inventory. Refresh the inventory first.")
    table(snapshot / "assemblies.tsv", fields, ([rows[acc][k] for k in fields] for acc in sorted(rows)))


def gather_literature(work):
    from animal_publication_literature import run as literature
    from animal_publication_publishers import run as publishers
    from animal_publication_titles import run as titles

    raw, http = work / "snapshot", work / "http"
    literature(http, raw)
    titles(http, raw)
    publishers(work, raw)


def additional_project_links(work, datasets):
    from animal_publication_snapshot import Archive

    raw = work / "snapshot"
    archive = Archive(work / "http")
    project_uids = {}
    members = set()
    for row in records(raw / "assembly_records.tsv"):
        for pkey, ukey in (("projects", "project_uids"), ("refseq_projects", "refseq_project_uids")):
            for project, uid in zip(row[pkey].split(","), row[ukey].split(",")):
                if uid:
                    project_uids[project] = uid
                    members.add((row["accession"], project))
    extra = set()
    with datasets.open() as src:
        for line in src:
            record = json.loads(line)
            project = record["assembly_info"].get("bioproject_accession")
            pair = (record["accession"], project)
            if project and pair not in members:
                extra.add(pair)
    for project in sorted({p for _, p in extra} - project_uids.keys()):
        ids = archive.frame(f'"{project}"[Project Accession]', db="bioproject")
        matches = [
            uid for uid, doc in archive.summaries(ids, "bioproject").items() if doc.get("project_acc") == project
        ]
        if len(matches) != 1:
            raise ValueError("Cannot verify Datasets BioProject " + project)
        project_uids[project] = matches[0]
    links = archive.links({project_uids[p] for _, p in extra}, "bioproject")
    table(
        raw / "datasets_project_links.tsv",
        ["accession", "project", "pmid"],
        sorted((acc, project, pmid) for acc, project in extra for pmid in links[project_uids[project]]),
    )


def selected_articles(work):
    raw = work / "snapshot"
    ids = {
        r["pmcid"].removeprefix("PMC")
        for file in ("article_search.tsv", "title_search.tsv", "europe_pmc_articles.tsv")
        for r in records(raw / file)
        if r["availability"] == "retrieved"
    }
    directory = work / "selected_articles"
    directory.mkdir(exist_ok=True)
    for name in sorted(ids):
        dst = directory / (name + ".xml")
        if dst.exists():
            continue
        src = next(
            folder / dst.name for folder in (work / "articles", work / "title_articles") if (folder / dst.name).exists()
        )
        os.link(src, dst)
    if {p.stem for p in directory.glob("*.xml")} != ids:
        raise ValueError("Use a clean working directory for a new article selection")
    return [directory, work / "publisher_articles"]


def verification_manifest(verified, day):
    names = (
        "producer_evidence.tsv.gz",
        "article_observations.tsv.gz",
        "article_mentions.tsv.gz",
        "article_metadata.tsv.gz",
        "article_bodies.tsv.gz",
        "animal_journal_approvals.tsv",
    )
    return {
        "date": day,
        "inventory": hashlib.sha256(INVENTORY.read_bytes()).hexdigest(),
        "verified_tables": {n: hashlib.sha256((verified / n).read_bytes()).hexdigest() for n in names},
    }


def finalize(work, datasets, day):
    from eukaryote_scholarly_scan import unarchived_accessions
    from eukaryote_supplement_evidence import collect as crop_supplements
    from verify_animal_publications import verify

    raw = work / "snapshot"
    complete_inventory(raw, datasets, day)
    verified = work / "verified"
    # Existing animal supplements were checked against competing animal builds of every level.
    # Reuse those reviewed matches. A subset of assembly levels cannot establish uniqueness.
    table(raw / "supplement_evidence.tsv", ["Assembly Accession", "DOI", "EvidenceLocator"], [])
    table(raw / "supplement_leads.tsv", ["Assembly Accession", "DOI", "EvidenceLocator"], [])
    unarchived_accessions(work)
    additional_project_links(work, datasets)
    crop_supplements(work, datasets)
    crop_rows = records(raw / "crop_supplements.tsv")
    verify(raw, verified, selected_articles(work), exact_only=True, additional_reviews=crop_rows)
    (verified / "verification.json").write_text(json.dumps(verification_manifest(verified, day), sort_keys=True))
    package(work, datasets, day)


def package(work, datasets, day):
    from animal_publication_database import build
    from eukaryote_annotation_database import (
        SCHEMA,
        add_indexed,
        add_policy,
        add_species_declarations,
        annotate,
        carry_animal_evidence,
        write_approvals,
    )
    from eukaryote_scholarly_scan import add_europe_evidence

    raw, verified = work / "snapshot", work / "verified"
    complete_inventory(raw, datasets, day)
    if json.loads((verified / "verification.json").read_text()) != verification_manifest(verified, day):
        raise ValueError("Verified literature tables do not match the dated inventory. Run the finalize stage.")
    crop_rows = records(raw / "crop_supplements.tsv")
    approvals = write_approvals(verified, work / "eukaryote_journal_approvals.tsv", ROOT / "assembly_specifications")
    scan = json.loads((work / "policy_scan.json").read_text())

    animal_archive = evidence_snapshot("animal")
    if animal_archive is None:
        raise FileNotFoundError("Fetch the pinned animal index with: python scripts/evidence_snapshots.py fetch animal")

    def enrich(db):
        db.executescript(SCHEMA)
        carry_animal_evidence(db, animal_archive, work)
        for r in [*crop_rows, *records(ROOT / "assembly_specifications/initiative_journal_approvals.tsv")]:
            acc, doi, loc = r["Assembly Accession"], r["DOI"], r["EvidenceLocator"]
            if db.execute(
                "SELECT 1 FROM assembly_papers WHERE accession=? AND paper_id=? AND relationship='producer_journal'",
                (acc, doi),
            ).fetchone():
                db.executemany(
                    "INSERT INTO paper_observations VALUES (?,?,?,?,?,NULL,NULL,NULL)",
                    [
                        (acc, doi, kind, loc, url)
                        for kind, url in (
                            (r.get("EvidenceType", "producer_supplement_row"), r["Source"]),
                            ("archive_build_match", "https://www.ncbi.nlm.nih.gov/datasets/genome/" + acc + "/"),
                        )
                    ],
                )
        from genbargo.initiatives import hprc_preprints

        for r in hprc_preprints():
            db.execute(
                """INSERT INTO paper_observations
                SELECT accession,paper_id,'producer_release_manifest',?,?,NULL,NULL,NULL FROM assembly_papers
                WHERE accession=? AND paper_id=? AND relationship='producer_preprint'""",
                (r["EvidenceLocator"], r["Source"], r["Assembly Accession"], r["DOI"]),
            )
        add_indexed(db, work)
        add_europe_evidence(db, work)
        add_policy(db, scan, work / "project_records")
        add_species_declarations(db, work, scan)
        producers = set(
            db.execute("""SELECT a.accession,p.doi FROM assembly_papers a JOIN papers p USING(paper_id)
                    WHERE a.relationship='producer_journal' AND p.retracted=0""")
        )
        current = {acc: row for acc, row in approvals.items() if (acc, row["DOI"].lower()) in producers}
        annotate(db, work, datasets, day, current)
        db.execute(
            "INSERT INTO metadata VALUES ('inventory_sha256',?)",
            (hashlib.sha256(INVENTORY.read_bytes()).hexdigest(),),
        )
        db.execute(
            "INSERT INTO metadata VALUES ('intended_use','third-party genome-wide publication using the assembly')"
        )
        db.execute(
            "INSERT INTO metadata VALUES ('datasets_cohort','Eukaryota, Chromosome or Complete Genome, all versions')"
        )
        db.execute("UPDATE metadata SET value='4' WHERE key='schema_version'")
        db.executemany(
            "INSERT INTO metadata VALUES (?,?)",
            [
                (
                    "entrez_assembly_records_checked",
                    str(db.execute("SELECT count(DISTINCT assembly_uid) FROM assembly_records").fetchone()[0]),
                ),
                (
                    "europe_pmc_batch_queries",
                    str(db.execute("SELECT count(DISTINCT batch_id) FROM scholarly_batch_members").fetchone()[0]),
                ),
                (
                    "europe_pmc_accession_queries_cover",
                    str(db.execute("SELECT count(*) FROM scholarly_batch_members").fetchone()[0]),
                ),
                ("title_search_scope", "Archive taxon names with two or three words in PubMed genome/assembly titles"),
            ],
        )
        from verify_animal_publications import gztable

        summary = db.execute("""SELECT a.*,coalesce(r.resolved_comment_digest,'') AS resolved_comment_digest,
                              coalesce(c.initiative_policies,'') AS initiative_policies,
                              coalesce(c.initiative_blocked,0) AS initiative_blocked,coalesce(c.removal_present,0) AS removal_present
                              FROM routine_annotations a LEFT JOIN resolved_sample_notices r USING(accession) LEFT JOIN initiative_context c USING(accession) ORDER BY a.accession""")
        scratch = work / "eukaryote_annotations.tsv.gz"
        gztable(scratch, [c[0] for c in summary.description], summary)
        print(
            "Policy decisions:",
            list(db.execute("SELECT status, count(*) FROM routine_annotations GROUP BY status")),
            flush=True,
        )

    build(raw, verified, work / "eukaryote_annotations.sqlite.gz", day, cohort=scope.ENTREZ_SCOPE, enrich=enrich)
    for dest in (
        ROOT / "assembly_specifications/eukaryote_annotations.tsv.gz",
        ROOT / "assembly_specifications/eukaryote_journal_approvals.tsv",
    ):
        with NamedTemporaryFile(dir=dest.parent, delete=False) as tmp:
            partial = Path(tmp.name)
        try:
            shutil.copyfile(work / dest.name, partial)
            partial.chmod(0o644)
            partial.replace(dest)
        finally:
            partial.unlink(missing_ok=True)


def main():
    from animal_publication_snapshot import collect
    from eukaryote_policy_scan import collect as policies
    from eukaryote_scholarly_scan import articles
    from eukaryote_scholarly_scan import collect as scholarly

    from genbargo.scrape import download_summary_json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="cache/work directory specific to this public snapshot")
    parser.add_argument("--date", required=True, type=date.fromisoformat)
    parser.add_argument(
        "--stage", choices=("all", "archive", "policy", "scholarly", "literature", "finalize", "package"), default="all"
    )
    args = parser.parse_args()
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    day = args.date.isoformat()
    datasets = work / "eukaryote_chromosome_complete.jsonl"
    if not datasets.exists():
        temp = datasets.with_suffix(".part")
        download_summary_json(scope.EUKARYOTA, temp)
        temp.replace(datasets)
    raw = work / "snapshot"
    if args.stage in ("all", "archive"):
        collect(work / "http", raw, scope.ENTREZ_SCOPE)
        complete_inventory(raw, datasets, day)
    if args.stage in ("all", "policy"):
        with gzip.open(INVENTORY, "rt") as stream:
            inventory = list(csv.DictReader(stream, delimiter="\t"))
        policies(work, inventory, datasets)
    if args.stage in ("all", "scholarly"):
        scholarly(work)
    if args.stage in ("all", "literature"):
        gather_literature(work)
        articles(work)
    if args.stage in ("all", "finalize"):
        finalize(work, datasets, day)
    elif args.stage == "package":
        package(work, datasets, day)


if __name__ == "__main__":
    main()
