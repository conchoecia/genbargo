"""Locate exact accession versions in a local copy of a public paper's supplementary table."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

from find_assembly_papers import version
from scholarly_assembly_search import literal_accession


def rows(path):
    if path.suffix.lower() in {".csv", ".tsv"}:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
            for index, row in enumerate(csv.reader(stream, delimiter=delimiter), 1):
                yield "", index, row
    elif path.suffix.lower() == ".xlsx":
        from openpyxl import load_workbook

        workbook = load_workbook(path, read_only=True, data_only=True)
        try:
            for sheet in workbook.worksheets:
                for index, row in enumerate(sheet.values, 1):
                    yield sheet.title, index, row
        finally:
            workbook.close()
    else:
        raise ValueError("Supply an XLSX, CSV or TSV table")


def locate(path, accession):
    pattern = literal_accession(accession)
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    hits = []
    for sheet, index, row in rows(path):
        for column, value in enumerate(row, 1):
            if isinstance(value, str) and pattern.search(value):
                hits.append({"sheet": sheet, "row": index, "column": column})
    return {"accession": accession, "sha256": digest.hexdigest(), "matches": hits}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", type=Path)
    parser.add_argument("accession", type=version)
    args = parser.parse_args()
    print(json.dumps(locate(args.supplement, args.accession), ensure_ascii=False))
