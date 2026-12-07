"""Recover explicit project terms for the assemblies in an NCBI-style TSV."""
import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

FIELDS = ["Assembly Accession", "Study", "DeclaredPolicy", "StudyLastUpdated"]


def declared_policy(description):
    text = re.sub(r"\s+", "", description.lower())
    # Match the producer's direction to a named policy. A collaborator or an
    # unrelated project hyperlink elsewhere in the description is insufficient.
    sanger = ("25-genomes-25-years" in text and "forfurtherinformationandthedatausepolicy" in text)
    dtol = "subjecttothedarwintreeoflifeopendatareleasepolicy" in text
    if sanger != dtol:
        return "Sanger 25" if sanger else "DToL"
    return ""


def get_studies(ids):
    studies = []
    for start in range(0, len(ids), 40):
        params = {"result": "study", "query": " OR ".join(f'study_accession="{x}"' for x in ids[start:start+40]),
                  "fields": "study_accession,study_description,last_updated,first_public", "format": "json", "limit": 0}
        url = "https://www.ebi.ac.uk/ena/portal/api/search?" + urlencode(params)
        with urlopen(url, timeout=90) as response:
            studies.extend(json.load(response))
        time.sleep(0.2)
    return studies


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assemblies", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--datasets", default="datasets", help="NCBI Datasets executable")
    parser.add_argument("--ncbi-jsonl", type=Path, help="Replay saved datasets JSON lines")
    parser.add_argument("--ena-json", type=Path, help="Replay saved ENA Portal study records")
    args = parser.parse_args()
    with args.assemblies.open() as source:
        ids = {r["Assembly Accession"] for r in csv.DictReader(source, delimiter="\t")}
    if not ids or not all(re.fullmatch(r"GC[AF]_\d{9}\.\d+", x) for x in ids):
        parser.error("Expected versioned assembly accessions.")
    with tempfile.TemporaryDirectory() as tmp:
        ncbi = args.ncbi_jsonl
        if ncbi is None:
            idfile = Path(tmp) / "accessions.txt"
            idfile.write_text("\n".join(sorted(ids)) + "\n")
            ncbi = Path(tmp) / "assemblies.jsonl"
            with ncbi.open("w") as output:
                subprocess.run([args.datasets, "summary", "genome", "accession", "--inputfile", str(idfile),
                                "--assembly-version", "all", "--as-json-lines"], stdout=output, check=True)
        projects = {}
        with ncbi.open() as source:
            for line in source:
                record = json.loads(line)
                if record["accession"] in ids:
                    info = record.get("assemblyInfo", record.get("assembly_info", {}))
                    projects[record["accession"]] = info.get("bioprojectAccession", info.get("bioproject_accession", ""))
    study_ids = sorted(set(projects.values()) - {""})
    studies = json.loads(args.ena_json.read_text()) if args.ena_json else get_studies(study_ids)
    by_id = {s["study_accession"]: s for s in studies}
    reviewed = 0
    # Renaming after the complete lookup keeps an interrupted refresh from replacing the table.
    with tempfile.NamedTemporaryFile("w", dir=args.output.parent, delete=False, newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for acc in sorted(ids):
            study_id = projects.get(acc, "")
            study = by_id.get(study_id, {})
            policy = declared_policy(study.get("study_description", ""))
            reviewed += bool(policy)
            writer.writerow([acc, study_id, policy, study.get("last_updated", "")])
    Path(out.name).replace(args.output)
    print(f"{len(ids)} builds, {len(by_id)} study records, {reviewed} explicit declarations", file=sys.stderr)


if __name__ == "__main__":
    main()
