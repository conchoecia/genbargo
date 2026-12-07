"""Cross-check producer tables from three consortium papers against the animal inventory."""

import argparse
import csv
import re
import subprocess
from collections import defaultdict
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import requests
from animal_publication_snapshot import table
from openpyxl import load_workbook

FILES = {
    "mammals": ("s41586-020-2876-6", "41586_2020_2876_MOESM1_ESM.pdf"),
    "birds": ("s41586-020-2873-9", "41586_2020_2873_MOESM4_ESM.zip"),
    "original": ("s41586-021-03473-8", "41586_2021_3473_MOESM1_ESM.xlsx"),
    "vertebrates": ("s41586-021-03451-0", "41586_2021_3451_MOESM3_ESM.xlsx"),
}
ACCESSION = re.compile(r"\bGC[AF]_\d{9}\.\d+\b")


def supplement_url(name):
    slug, filename = FILES[name]
    return f"https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2F{slug}/MediaObjects/{filename}"


def supplement(cache, name):
    _, filename = FILES[name]
    path = cache / (("birds" if name == "original" else name) + "-" + filename)
    if not path.exists():
        url = supplement_url(name)
        response = requests.get(url, timeout=120)
        response.raise_for_status()
        path.write_bytes(response.content)
    return path


def collect(snapshot, cache, output):
    cache.mkdir(parents=True, exist_ok=True)
    with (snapshot / "assemblies.tsv").open() as f:
        inventory = {r["accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    evidence = []
    leads = []
    text = subprocess.check_output(["pdftotext", "-layout", supplement(cache, "mammals"), "-"], text=True)
    table_one, boundary, _ = text.partition("Supplementary Table 2.Genomes")
    if not boundary or "Set B: Genomes upgraded" not in table_one:
        raise ValueError("Unexpected Zoonomia supplement layout")
    for line in table_one.splitlines():
        match = re.match(r"^\s*([AB])\s+.*?\b(GC[AF]_\d{9}\.\d+)\b", line)
        if match and match[2] in inventory:
            evidence.append(
                (
                    match[2],
                    "10.1038/" + FILES["mammals"][0],
                    f"Supplementary Table 1, producer set {match[1]}, GenBank accession column: {match[2]}",
                )
            )

    rows = list(
        load_workbook(supplement(cache, "vertebrates"), read_only=True, data_only=True)["ST10 Submitted Acc."].values
    )
    if rows[2][7:10] != ("Accession", "Submission date", "RefSeq"):
        raise ValueError("Unexpected VGP accession columns")
    for row in rows[3:]:
        if not str(row[5]).startswith("VGP"):
            continue
        for cell in [row[7], row[9]]:
            acc = str(cell).strip()
            if ACCESSION.fullmatch(acc) and acc in inventory:
                evidence.append(
                    (
                        acc,
                        "10.1038/" + FILES["vertebrates"][0],
                        f"Supplementary Table 10, submitted assembly {row[4]}, {row[5]}, {acc}",
                    )
                )

    # Require the original and corrected bird tables to agree on identity AND metrics.
    with ZipFile(supplement(cache, "birds")) as z:
        (sheet,) = [n for n in z.namelist() if n.endswith("/Supplementary Table 1_corrected.xlsx")]
        rows = list(load_workbook(BytesIO(z.read(sheet)), read_only=True, data_only=True).active.values)
    orig = list(load_workbook(supplement(cache, "original"), read_only=True, data_only=True).active.values)
    cols = (8, 9, 11, 28, 31)
    original_keys = {tuple(r[i] for i in cols) for r in orig[2:]}
    by_sample = defaultdict(list)
    for acc, row in inventory.items():
        if acc.startswith("GCA_"):
            by_sample[row["biosample"]].append(row)
    for row in rows[2:]:
        if row[8] != "PRJNA545868" or tuple(row[i] for i in cols) not in original_keys:
            continue
        master = re.fullmatch(r"([A-Z]{4,6})\d+", str(row[11]))
        if not master:
            continue
        matches = []
        possible = []
        for entry in by_sample[row[9]]:
            if not re.fullmatch(master[1] + r"\d+", entry["wgs"]):
                continue
            possible.append(entry["accession"])
            metrics = [
                f"{key} {entry[key]}"
                for key, col in (("scaffold_n50", 28), ("total_length", 31))
                if str(row[col]).replace(",", "") == entry[key] and entry[key] not in {"", "0"}
            ]
            if metrics:
                matches.append((entry["accession"], ", ".join(metrics)))
        if len(matches) == 1:
            acc, metric = matches[0]
            evidence.append(
                (
                    acc,
                    "10.1038/" + FILES["birds"][0],
                    f"Supplementary Table 1, PRJNA545868, {row[9]}, WGS {row[11]}, exact {metric}",
                )
            )
        else:
            for acc in possible:
                leads.append(
                    (
                        acc,
                        "10.1038/" + FILES["birds"][0],
                        f"Supplementary Table 1: producer project, {row[9]}, WGS master {row[11]}; assembly statistics do not uniquely establish the version",
                    )
                )
    table(
        output.with_name("supplement_leads.tsv"), ["Assembly Accession", "DOI", "EvidenceLocator"], sorted(set(leads))
    )
    table(output, ["Assembly Accession", "DOI", "EvidenceLocator"], sorted(set(evidence)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot", "cache", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    collect(args.snapshot, args.cache, args.output)
