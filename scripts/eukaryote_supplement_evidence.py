"""Reconcile deposited barley and Arabidopsis assemblies with producer workbook rows."""

import hashlib
import json
from collections import defaultdict
from decimal import Decimal

import requests
from animal_publication_snapshot import Archive, table
from openpyxl import load_workbook

SOURCES = {
    "barley": (
        "10.1038/s41586-024-08187-1",
        "39537924",
        "2024-11-13",
        "Structural variation in the pangenome of wild and domesticated barley",
        "41586_2024_8187_MOESM4_ESM.xlsx",
        "ba4c7044ada36ba1171f5741ab56843cfb64aa21573a61671e809c35c303c53c",
        "PRJEB57567",
        "1072417",
    ),
    "arabidopsis": (
        "10.1038/s41588-024-01715-9",
        "38605175",
        "2024-04-11",
        "A pan-genome of 69 Arabidopsis thaliana accessions reveals a conserved genome structure throughout the global species range",
        "41588_2024_1715_MOESM4_ESM.xlsx",
        "579bff63a72192541f9000e54352febfade9228b9a0794050d0adb4ef4ad7a49",
        "PRJNA1033522",
        "1033522",
    ),
}
FIELDS = ("Assembly Accession", "PublicationDate", "DOI", "PMID", "Publication", "Source", "EvidenceLocator")


def collect(work, datasets):
    api = Archive(work / "http")
    out = []
    cache = work / "public_supplements"
    cache.mkdir(exist_ok=True)
    with datasets.open() as f:
        records = {}
        projects = {s[-2] for s in SOURCES.values()}
        for line in f:
            r = json.loads(line)
            if r["assembly_info"].get("bioproject_accession") in projects:
                records[r["accession"]] = r
    for kind, (doi, pmid, day, title, filename, digest, project, uid) in SOURCES.items():
        url = (
            "https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2F"
            + doi.split("/")[1]
            + "/MediaObjects/"
            + filename
        )
        path = cache / (kind + ".xlsx")
        if not path.exists():
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            path.write_bytes(r.content)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Producer supplement changed: " + filename)
        # Include competing assemblies at all levels. An unversioned accession and a sample are insufficient alone.
        related = api.request(
            "elink", {"dbfrom": "bioproject", "db": "assembly", "id": uid, "linkname": "bioproject_assembly"}
        )["linksets"]
        if len(related) != 1 or related[0]["ids"] != [uid] or "error" in related[0]:
            raise ValueError("Invalid project assembly response")
        ids = {
            i
            for group in related[0].get("linksetdbs", [])
            if group["linkname"] == "bioproject_assembly"
            for i in group["links"]
        }
        if not ids:
            raise ValueError("Missing producer project assemblies")
        roots = defaultdict(set)
        by_sample = defaultdict(set)
        for record in api.summaries(ids, "assembly").values():
            acc = (record.get("synonym") or {}).get("genbank")
            if acc:
                roots[acc.split(".")[0]].add(acc)
                by_sample[record.get("biosampleaccn")].add(acc)
        book = load_workbook(path, read_only=True, data_only=True)
        sheet = book["1" if kind == "barley" else "Supplementary Table 4"]
        rows = list(sheet.values)
        if kind == "barley" and tuple(rows[2][16:18]) != ("Assembly accession", "BioSamples ID assembly"):
            raise ValueError("Unexpected barley workbook headers")
        if kind == "arabidopsis" and (rows[2][0], rows[2][4]) != ("Name", "Scaffold N50 (Mb)"):
            raise ValueError("Unexpected Arabidopsis workbook headers")
        for n, row in enumerate(rows[3:], 4):
            matches = []
            for acc, r in records.items():
                a = r["assembly_info"]
                if not acc.startswith("GCA_") or a["bioproject_accession"] != project or a["release_date"] > day:
                    continue
                root = acc.split(".")[0]
                sample = (a.get("biosample") or {}).get("accession")
                if roots[root] != {acc} or by_sample[sample] != {acc} or not acc.endswith(".1"):
                    continue
                if kind == "barley":
                    if (
                        str(row[13]).strip() != project
                        or str(row[16]).strip() not in {root, acc}
                        or str(row[17]).strip() != sample
                    ):
                        continue
                    anchor = f"{root}, assembly BioSample {sample}"
                else:
                    ecotype = r["organism"].get("infraspecific_names", {}).get("ecotype")
                    if not ecotype or ecotype != row[0] or not isinstance(row[4], (int, float)):
                        continue
                    metric = Decimal(str(row[4]))
                    scaffold_n50 = int(r["assembly_stats"]["scaffold_n50"])
                    if Decimal(scaffold_n50).scaleb(-6).quantize(metric) != metric:
                        continue
                    anchor = f"{ecotype}, scaffold N50 {scaffold_n50} bp matches {metric} Mb"
                matches.append((acc, anchor))
            if len(matches) == 1:
                acc, anchor = matches[0]
                loc = f"Supplementary Table {1 if kind == 'barley' else 4}, row {n}, {project}, {anchor}"
                out.append((acc, day, doi, pmid, title, url, loc))
        book.close()
    table(work / "snapshot/crop_supplements.tsv", FIELDS, sorted(out))
    print(f"{len(out)} exact producer builds confirmed from plant supplements", flush=True)
