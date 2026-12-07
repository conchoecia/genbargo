"""Extract the versioned nuclear assembly accessions from the Phase I v1 supplement."""
import argparse
import csv
import hashlib
import re
from pathlib import Path

from openpyxl import load_workbook

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13320880.1/media-4.xlsx"
SHA256 = "b16dbe253165c74f63bccb455938a6bd516f13e9df515d5a7a63c5c7537256e8"
COLUMNS = {
    "Accession # for main haplotype": "main",
    "Accession #s other high-quality haplotypes": "other",
    "Accession #s alternate haplotypes": "alternate",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog="Source: " + SOURCE)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.workbook.read_bytes()).hexdigest() != SHA256:
        parser.error("Workbook differs from v1. Review the revision and its publication date.")
    sheet = load_workbook(args.workbook, read_only=True, data_only=True)["Supplementary Table 1"]
    rows = iter(sheet.values)
    next(rows)
    next(rows)
    header = next(rows)
    records = []
    for number, values in enumerate(rows, start=4):
        row = dict(zip(header, values))
        for column, role in COLUMNS.items():
            for acc in re.findall(r"\bGC[AF]_\d{9}\.\d+\b", str(row[column])):
                records.append([acc, role, row["Scientific Name"], row["Main project"],
                                row["Second project"], row["Initial Publication"], number])
    with args.output.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["Assembly Accession", "Haplotype", "Organism", "MainProject",
                         "SecondProject", "InitialPublicationLead", "TableRow"])
        writer.writerows(sorted(records))
    print(f"{len(records)} accession mentions, {len({r[0] for r in records})} unique builds")


if __name__ == "__main__":
    main()
