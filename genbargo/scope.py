"""The public archive scope for routine assembly embargo review."""

import csv
import gzip
import re
from functools import lru_cache

from genbargo import data_path

EUKARYOTA = 2759
LEVELS = ("Chromosome", "Complete Genome")
LEVEL_FILTER = '("chromosome"[Assembly Level] OR "complete genome"[Assembly Level])'
ENTREZ_SCOPE = f"txid{EUKARYOTA}[Organism:exp] AND {LEVEL_FILTER}"
ACCESSION = re.compile(r"GC[AF]_[0-9]{9}\.[1-9][0-9]*")
NOT_ASSESSED = "Not assessed"


@lru_cache(maxsize=1)
def inventory():
    """Exact GCA/GCF versions observed in the public, dated cohort."""
    path = data_path("assembly_specifications/eukaryote_inventory.tsv.gz")
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return frozenset(row["accession"] for row in csv.DictReader(stream, delimiter="\t"))


IN_SCOPE = "in_scope"
OUTSIDE = "outside_routine_scope"
UNKNOWN = "scope_unverified"
REASONS = {
    OUTSIDE: "Routine review covers eukaryotic Chromosome and Complete Genome assemblies.",
    UNKNOWN: "The exact version's taxonomy and assembly level could not be verified.",
}


def membership(accession, row=None):
    """Explicit exclusion wins. A snapshot miss alone cannot exclude a new version."""
    if not ACCESSION.fullmatch(str(accession)):
        return UNKNOWN
    row = row or {}
    lineage = {item.strip().casefold() for item in str(row.get("Lineage", "")).split(";")}
    lineage.update(str(row.get(k, "")).strip().casefold() for k in ("Domain", "Superkingdom"))
    lineage.add(str(row.get("Organism Taxonomic ID", "")).strip())
    if lineage & {"2", "2157", "10239", "bacteria", "archaea", "viruses"}:
        return OUTSIDE
    level = str(row.get("Assembly Level", "")).strip().casefold()
    if level in {"contig", "scaffold"}:
        return OUTSIDE
    eukaryote_query = str(row.get("Assembly Query Taxon", "")).strip() == str(EUKARYOTA)
    if (lineage & {str(EUKARYOTA), "eukaryota"} or eukaryote_query) and level in {"chromosome", "complete genome"}:
        return IN_SCOPE
    return IN_SCOPE if accession in inventory() else UNKNOWN
