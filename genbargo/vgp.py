"""Assembly-level evidence from the VGP Phase I preprint and its supplement."""

import csv
from functools import lru_cache

from genbargo import data_path

PHASE1_PAPER = {
    "Publication": "The Vertebrate Genomes Project Phase I: A global reference genome resource",
    "PublicationDate": "2026-06-25",
    "DOI": "10.64898/2026.06.24.732306",
    "PMID": "42395566",
}


def is_phase1_producer_build(row):
    return row["Haplotype"] == "main" and row["MainProject"] == "VGP"


def phase1_evidence(row):
    return f"VGP Phase I v1, Supplementary Table 1 row {row['TableRow']} ({row['Haplotype']})"


@lru_cache(maxsize=1)
def phase1_assemblies():
    """Index exact supplement builds, omitting accessions assigned to multiple species rows."""
    index = {}
    conflicts = set()
    with open(data_path("assembly_specifications/vgp_phase1.tsv")) as source:
        for row in csv.DictReader(source, delimiter="\t"):
            acc = row["Assembly Accession"]
            first = index.get(acc)
            if first and (first["TableRow"], first["Organism"]) != (row["TableRow"], row["Organism"]):
                conflicts.add(acc)
            elif first is None or row["Haplotype"] == "main":
                index[acc] = row
    return {acc: row for acc, row in index.items() if acc not in conflicts}
