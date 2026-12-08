"""Rebuild the animal-wide publication snapshot, offline approval table and evidence database."""

import argparse
import shutil
from datetime import date
from pathlib import Path

from animal_publication_database import build
from animal_publication_literature import run as literature
from animal_publication_publishers import run as publishers
from animal_publication_snapshot import collect
from animal_publication_supplements import collect as supplements
from animal_publication_titles import run as titles
from verify_animal_publications import verify

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="working directory; reuse only to resume the same snapshot")
    parser.add_argument("--date", required=True, type=date.fromisoformat, help="collection date, YYYY-MM-DD")
    parser.add_argument("--articles", type=Path, action="append", default=[], help="additional JATS corpus")
    args = parser.parse_args()
    http = args.work / "http"
    raw = args.work / "snapshot"
    verified = args.work / "verified"
    collect(http, raw)
    literature(http, raw)
    titles(http, raw)
    publishers(args.work, raw)
    supplements(raw, args.work / "consortia", raw / "supplement_evidence.tsv")
    verify(
        raw,
        verified,
        [args.work / "articles", args.work / "title_articles", args.work / "publisher_articles", *args.articles],
    )
    build(raw, verified, args.work / "animal_publications.sqlite.gz", args.date.isoformat())
    shutil.copyfile(
        verified / "animal_journal_approvals.tsv", ROOT / "assembly_specifications/animal_journal_approvals.tsv"
    )


if __name__ == "__main__":
    main()
