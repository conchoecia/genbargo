"""Compare complete NCBI Datasets sequence reports for two public assembly versions.

Input files are the JSON responses from /datasets/v2/genome/accession/{accession}/sequence_reports.
Use a page size large enough to include every sequence. The comparison uses versioned
GenBank component IDs and checks chromosome assignments even when labels have changed.
"""

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

FIELDS = ("length", "role", "assigned_molecule_location_type", "assembly_unit")


def components(report):
    records = report["reports"]
    if not records or len(records) != int(report["total_count"]) or report.get("next_page_token"):
        raise ValueError("Expected a complete, nonempty sequence report")
    assemblies = {r["assembly_accession"] for r in records}
    if len(assemblies) != 1:
        raise ValueError("Records must belong to one assembly version")
    indexed = {}
    for row in records:
        key = row["genbank_accession"]
        if not re.fullmatch(r"[A-Z]+[0-9]+\.[0-9]+", key) or key in indexed:
            raise ValueError(f"Missing version or duplicate component {key}")
        if any(row.get(f) in (None, "") for f in (*FIELDS, "chr_name")):
            raise ValueError(f"Incomplete component metadata for {key}")
        indexed[key] = row
    return indexed


def compare(left, right):
    old, new = components(left), components(right)
    shared = old.keys() & new.keys()
    renamed, inverse = defaultdict(set), defaultdict(set)
    changed = []
    for key in sorted(shared):
        if any(old[key][f] != new[key][f] for f in FIELDS):
            changed.append(key)
        before, after = old[key]["chr_name"], new[key]["chr_name"]
        renamed[before].add(after)
        inverse[after].add(before)
    return {
        "shared_components": len(shared),
        "removed": sorted(old.keys() - shared),
        "added": sorted(new.keys() - shared),
        "changed_metadata": changed,
        "one_to_one_chromosome_labels": bool(shared)
        and all(len(labels) == 1 for labels in [*renamed.values(), *inverse.values()]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(json.loads(args.old.read_text()), json.loads(args.new.read_text())), indent=2))
