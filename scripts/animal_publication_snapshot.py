"""Collect the public Metazoa Assembly inventory and publication links from NCBI.

Usage: python scripts/animal_publication_snapshot.py CACHE OUTPUT
Use an empty cache for a fresh snapshot, or reuse it to resume or replay one.
Outputs contain bibliographic metadata only. Assembly UIDs can represent both a
GenBank and a RefSeq accession; archive links are leads for either member.
"""

import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import os
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import get_ident
from xml.etree import ElementTree

import requests

API = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TAXON = "txid33208[Organism:exp]"


def chunks(items, size):
    return [items[i : i + size] for i in range(0, len(items), size)]


def table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".tmp")
    with temp.open("w") as f:
        output = csv.writer(f, delimiter="\t", lineterminator="\n")
        output.writerow(fields)
        output.writerows(rows)
    temp.replace(path)


class Archive:
    def __init__(self, cache):
        self.root = cache
        cache.mkdir(parents=True, exist_ok=True)

    def request(self, service, params, xml=False):
        params = dict(params, retmode="xml" if xml else "json", tool="genbargo")
        key = hashlib.sha256(json.dumps([service, params], sort_keys=True).encode()).hexdigest()
        dest = self.root / (key + ".gz")
        if dest.exists():
            with gzip.open(dest, "rb") as reader:
                data = reader.read()
            return data if xml else json.loads(data)
        for retry in range(6):
            # Coordinate independent workers and subcommands at the public unkeyed rate.
            with (self.root / "pacing").open("a+") as timer:
                fcntl.flock(timer, fcntl.LOCK_EX)
                timer.seek(0)
                last = float(timer.read() or 0)
                time.sleep(max(0, 0.36 - (time.time() - last)))
                timer.seek(0)
                timer.truncate()
                timer.write(str(time.time()))
            try:
                response = requests.get(API + service + ".fcgi", params=params, timeout=(12, 140))
                response.raise_for_status()
                data = response.content
                obj = data if xml else response.json()
                if not xml and ("error" in obj or obj.get("esearchresult", {}).get("error")):
                    raise ValueError("Entrez returned an error in its response")
                break
            except (requests.RequestException, ValueError):
                if retry == 5:
                    raise
                time.sleep(2**retry)
        tmp = dest.with_suffix(f".{os.getpid()}.{get_ident()}.tmp")
        tmp.write_bytes(gzip.compress(data, compresslevel=2, mtime=0))
        tmp.replace(dest)
        return obj

    def frame(self, term, db="assembly"):
        result = self.request("esearch", {"db": db, "term": term, "retmax": 100000})["esearchresult"]
        ids = result["idlist"]
        if len(set(ids)) != int(result["count"]):
            raise ValueError(f"Incomplete ID frame: {term}")
        return set(ids)

    def summaries(self, ids, db):
        def batch(group):
            response = self.request("esummary", {"db": db, "id": ",".join(group)})["result"]
            if set(response["uids"]) != set(group):
                raise ValueError("Missing UID in summary batch")
            return {uid: response[uid] for uid in group}

        docs = {}
        with ThreadPoolExecutor(4) as pool:
            for out in pool.map(batch, chunks(sorted(ids), 160)):
                docs.update(out)
        return docs

    def links(self, ids, db):
        def batch(group):
            result = self.request("elink", {"dbfrom": db, "db": "pubmed", "id": group, "linkname": db + "_pubmed"})
            links = {}
            for row in result["linksets"]:
                (uid,) = row["ids"]
                if "error" in row or uid in links:
                    raise ValueError("Invalid source in ELink response")
                links[uid] = sorted(
                    {pmid for x in row.get("linksetdbs", []) if x["linkname"] == db + "_pubmed" for pmid in x["links"]}
                )
            if set(links) != set(group):
                raise ValueError("Missing per-source ELink response")
            return links

        links = {}
        with ThreadPoolExecutor(6) as pool:
            for group in pool.map(batch, chunks(sorted(ids), 100)):
                links.update(group)
        return links


def retractions(api, start=1700, end=2100):
    term = f"(retracted publication[pt] OR retraction of publication[pt]) AND {start}:{end}[dp]"
    response = api.request("esearch", {"db": "pubmed", "term": term, "retmax": 9999})["esearchresult"]
    if len(set(response["idlist"])) == int(response["count"]):
        return set(response["idlist"])
    if start == end:
        raise ValueError(f"Too many retraction records in {start}")
    mid = (start + end) // 2
    return retractions(api, start, mid) | retractions(api, mid + 1, end)


def collect(cache, out, cohort=TAXON):
    api = Archive(cache)
    ids = api.frame(cohort)
    positive = api.frame(cohort + " AND assembly_pubmed[filter]")
    latest = api.frame(cohort + " AND latest[filter]")
    if not (positive | latest) <= ids:
        raise ValueError("Search frames differ; retry with a consistent snapshot")
    print(f"{len(ids)} Assembly UIDs, {len(positive)} direct-linked, {len(latest)} latest", flush=True)

    # Reduce each metadata batch before retaining the full inventory in memory.
    def reduced(group):
        result = api.request("esummary", {"db": "assembly", "id": ",".join(group)})["result"]
        if set(result["uids"]) != set(group):
            raise ValueError("Incomplete assembly summaries")
        entries = []
        for uid in group:
            d = result[uid]
            alias = d["synonym"]
            projects = d.get("gb_bioprojects") or d.get("rs_bioprojects") or []
            extra_projects = [
                p
                for p in (d.get("rs_bioprojects") or [])
                if p["bioprojectid"] not in {b["bioprojectid"] for b in projects}
            ]
            biosource = d.get("biosource") or {}
            stats = {}
            stats_xml = (d.get("meta") or "").partition("</Stats>")[0].strip()
            if stats_xml.startswith("<Stats>"):
                stats = {
                    n.get("category"): n.text
                    for n in ElementTree.fromstring(stats_xml + "</Stats>").findall("Stat")
                    if n.get("sequence_tag") == "all"
                }
            for acc in sorted(set(filter(None, [d["assemblyaccession"], alias.get("genbank"), alias.get("refseq")]))):
                entries.append(
                    (
                        acc,
                        uid,
                        d.get("speciesname") or d["organism"],
                        d.get("species_taxid") or d.get("taxid"),
                        d.get("assemblyname", ""),
                        alias.get("genbank", ""),
                        alias.get("refseq", ""),
                        alias.get("similarity", ""),
                        d.get("wgs", ""),
                        d.get("biosampleaccn", ""),
                        biosource.get("isolate", ""),
                        d.get("seqreleasedate", "").split(" ")[0].replace("/", "-"),
                        ",".join(str(p["bioprojectid"]) for p in projects),
                        ",".join(p["bioprojectaccn"] for p in projects),
                        int(uid in latest),
                        stats.get("total_length", ""),
                        stats.get("scaffold_n50", ""),
                        ",".join(str(p["bioprojectid"]) for p in extra_projects),
                        ",".join(p["bioprojectaccn"] for p in extra_projects),
                    )
                )
        return entries

    rows = []
    with ThreadPoolExecutor(5) as pool:
        for batch in pool.map(reduced, chunks(sorted(ids), 120)):
            rows.extend(batch)
    rows.sort()
    fields = [
        "accession",
        "uid",
        "species",
        "taxid",
        "assembly_name",
        "genbank",
        "refseq",
        "pair_similarity",
        "wgs",
        "biosample",
        "isolate",
        "record_date",
        "project_uids",
        "projects",
        "latest_uid",
        "total_length",
        "scaffold_n50",
        "refseq_project_uids",
        "refseq_projects",
    ]
    table(out / "assembly_records.tsv", fields, rows)
    groups = defaultdict(list)
    for row in rows:
        groups[row[0]].append(row)

    def unique_rows():
        for acc, candidates in groups.items():
            # Keep every UID and project edge. Prefer a current record only for display.
            chosen = max(candidates, key=lambda r: (r[14], int(r[1])))
            yield (*chosen, ",".join(r[1] for r in candidates))

    table(out / "assemblies.tsv", fields + ["all_uids"], unique_rows())
    print(
        f"{len(groups)} exact accession versions, {sum(len(v) > 1 for v in groups.values())} shared across UIDs",
        flush=True,
    )
    project_ids = {pid for r in rows for pid in r[12].split(",") if pid}
    # Limit assembly calls to the explicit ESearch index of linked UIDs.
    direct = api.links(positive, "assembly")
    project = api.links(project_ids, "bioproject")
    extra_ids = {pid for row in rows for pid in row[17].split(",") if pid}
    project.update(api.links(extra_ids - project_ids, "bioproject"))
    table(
        out / "entrez_links.tsv",
        ["source", "source_uid", "pmid"],
        (
            (source, uid, pmid)
            for source, m in [("assembly", direct), ("bioproject", project)]
            for uid in sorted(m)
            for pmid in m[uid]
        ),
    )
    pmids = {pmid for mapping in (direct, project) for matches in mapping.values() for pmid in matches}
    pubs = api.summaries(pmids, "pubmed")

    def citations():
        for uid, p in sorted(pubs.items()):
            x = {r["idtype"]: r["value"] for r in p.get("articleids", [])}
            yield uid, x.get("pmc", ""), x.get("doi", ""), p.get("title", ""), p.get("pubdate", "")

    table(out / "linked_papers.tsv", ["pmid", "pmcid", "doi", "title", "pubdate"], citations())
    table(out / "retracted_pmids.tsv", ["pmid"], ((p,) for p in sorted(retractions(api))))
    print(f"{len(direct)} Assembly and {len(project)} BioProject UIDs checked, {len(pubs)} unique papers", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    collect(args.cache, args.output)
