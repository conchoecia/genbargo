"""Search scholarly indexes in batches. Verify individual links against record contents."""

import hashlib
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from xml.etree import ElementTree as ET

import requests
from animal_publication_literature import download_articles, records
from animal_publication_snapshot import Archive, chunks, table
from scholarly_assembly_search import EUROPE_PMC


def europe_query(group):
    return " OR ".join(f'("{acc}" OR ACCESSION_ID:"{acc}")' for acc in group)


def collect(work):
    ids = sorted(r["accession"] for r in records(work / "snapshot/assemblies.tsv"))
    wanted = set(ids)
    api = Archive(work / "http")
    cache = work / "epmc"
    cache.mkdir(exist_ok=True)

    def europe(group):
        term = europe_query(group)
        key = hashlib.sha256(term.encode()).hexdigest()
        path = cache / (key + ".json")
        if path.exists():
            return json.loads(path.read_text())
        cursor, hits = "*", {}
        while True:
            for attempt in range(5):
                try:
                    r = requests.get(
                        EUROPE_PMC + "/search",
                        params={
                            "query": term,
                            "format": "json",
                            "pageSize": 1000,
                            "cursorMark": cursor,
                            "resultType": "lite",
                        },
                        timeout=(12, 110),
                    )
                    r.raise_for_status()
                    data = r.json()
                    count = int(data["hitCount"])
                    results = data["resultList"]["result"]
                    break
                except (requests.RequestException, KeyError, ValueError):
                    if attempt == 4:
                        raise
                    time.sleep(2**attempt)
            for row in results:
                hits[(row["source"], row["id"])] = (row.get("pmcid", ""), row["source"], row["id"])
            if len(hits) == count:
                break
            new_cursor = data.get("nextCursorMark")
            if not new_cursor or new_cursor == cursor or not results:
                raise ValueError("Incomplete Europe PMC page")
            cursor = new_cursor
        result = sorted(hits.values())
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(result))
        tmp.replace(path)
        return result

    def secondary(group):
        term = " OR ".join(f'"{acc}"[SI]' for acc in group)
        return api.frame(term, db="pubmed")

    groups = chunks(ids, 35)
    with ThreadPoolExecutor(3) as pool:
        epmc = set().union(*(set(map(tuple, r)) for r in pool.map(europe, groups)))
    print(f"Europe PMC nominated {len(epmc)} publications", flush=True)
    table(work / "snapshot/europe_pmc_candidates.tsv", ["pmcid", "source", "identifier"], sorted(epmc))
    with ThreadPoolExecutor(4) as pool:
        pubmed = set().union(*pool.map(secondary, chunks(ids, 60)))

    def indexed(group):
        xml = api.request("efetch", {"db": "pubmed", "id": ",".join(group)}, xml=True)
        root = ET.fromstring(xml)
        docs = {a.findtext("MedlineCitation/PMID"): a for a in root.findall("PubmedArticle")}
        if set(docs) != set(group):
            raise ValueError("Incomplete PubMed Secondary Source response")
        rows = []
        for pmid, doc in docs.items():
            for bank in doc.findall(".//DataBank"):
                db = bank.findtext("DataBankName", "")
                for el in bank.findall("AccessionNumberList/AccessionNumber"):
                    for acc in re.findall(r"\bGC[AF]_[0-9]{9}\.[1-9][0-9]*\b", el.text or ""):
                        if acc in wanted:
                            rows.append((acc, pmid, db))
        return rows

    with ThreadPoolExecutor(4) as pool:
        links = set().union(*(set(r) for r in pool.map(indexed, chunks(sorted(pubmed), 100))))
    table(work / "snapshot/pubmed_indexed.tsv", ["accession", "pmid", "databank"], sorted(links))
    print(f"PubMed returned {len(pubmed)} papers and {len(links)} exact Secondary Source links", flush=True)


def articles(work):
    candidates = records(work / "snapshot/europe_pmc_candidates.tsv")
    ids = {r["pmcid"].removeprefix("PMC") for r in candidates if re.fullmatch(r"PMC\d+", r["pmcid"])}
    folder = work / "articles"
    download_articles(Archive(work / "http"), ids, folder)
    table(
        work / "snapshot/europe_pmc_articles.tsv",
        ["pmcid", "availability"],
        (("PMC" + p, "retrieved" if (folder / (p + ".xml")).exists() else "unavailable") for p in sorted(ids)),
    )


def unarchived_accessions(work):
    """Recover exact indexed mentions in preprints and other records with no PMC accession."""
    ids = {r["accession"] for r in records(work / "snapshot/assemblies.tsv")}
    chosen = sorted(
        {(r["source"], r["identifier"]) for r in records(work / "snapshot/europe_pmc_candidates.tsv") if not r["pmcid"]}
    )
    cache = work / "epmc_annotations"
    cache.mkdir(exist_ok=True)

    def get(url, params):
        key = hashlib.sha256(json.dumps([url, params], sort_keys=True).encode()).hexdigest()
        path = cache / (key + ".json")
        if not path.exists():
            for attempt in range(5):
                try:
                    response = requests.get(url, params=params, timeout=(12, 100))
                    response.raise_for_status()
                    data = response.json()
                    break
                except (ValueError, requests.RequestException):
                    if attempt == 4:
                        raise
                    time.sleep(2**attempt)
            tmp = path.with_suffix(".part")
            tmp.write_text(json.dumps(data))
            tmp.replace(path)
        return json.loads(path.read_text())

    def batch(group):
        params = {
            "articleIds": ",".join(src + ":" + identifier for src, identifier in group),
            "type": "Accession Numbers",
            "format": "JSON",
        }
        data = get("https://www.ebi.ac.uk/europepmc/annotations_api/annotationsByArticleIds", params)
        if not isinstance(data, list):
            raise ValueError("Invalid Europe PMC annotations response")
        hits = set()
        for doc in data:
            key = (doc["source"], doc["extId"])
            if key not in group:
                raise ValueError("Unexpected Europe PMC identifier in annotations")
            for obs in doc.get("annotations", []):
                if obs.get("exact", "") in ids and obs.get("type") == "Accession Numbers":
                    # Frequency-only annotations have no in-text anchor. The article's
                    # public annotations endpoint still returns the exact accession.
                    locator = obs.get("id") or (
                        "https://www.ebi.ac.uk/europepmc/annotations_api/annotationsByArticleIds"
                        f"?articleIds={key[0]}:{key[1]}&type=Accession%20Numbers&format=JSON"
                    )
                    hits.add((*key, obs["exact"], locator.replace("http://europepmc.org/", "https://europepmc.org/")))
        return hits

    with ThreadPoolExecutor(3) as pool:
        hits = set().union(*pool.map(batch, chunks(chosen, 8)))
    paper_ids = {(src, pid) for src, pid, _, _ in hits}
    metadata = {}
    for group in chunks(sorted(paper_ids), 25):
        term = " OR ".join(f'(SRC:{src} AND EXT_ID:"{pid}")' for src, pid in group)
        result = get(EUROPE_PMC + "/search", {"query": term, "format": "json", "pageSize": 100})
        for r in result["resultList"]["result"]:
            if (r["source"], r["id"]) in group:
                metadata[r["source"], r["id"]] = r
    if metadata.keys() != paper_ids:
        raise ValueError("Missing Europe PMC citation for an indexed exact accession")
    table(
        work / "snapshot/europe_pmc_indexed.tsv",
        ["accession", "source", "id", "locator", "doi", "pmid", "title", "date"],
        (
            (
                acc,
                src,
                pid,
                locator,
                r.get("doi", ""),
                r.get("pmid", ""),
                r.get("title", ""),
                r.get("firstPublicationDate", ""),
            )
            for src, pid, acc, locator in sorted(hits)
            for r in [metadata[src, pid]]
        ),
    )
    print(f"{len(hits)} exact Europe PMC indexed accession observations in publications without PMC IDs", flush=True)


def add_europe_evidence(db, work):
    db.executescript("""
       CREATE TABLE scholarly_batch_members(accession TEXT PRIMARY KEY REFERENCES assemblies, batch_id TEXT NOT NULL);
       CREATE TABLE scholarly_batch_hits(batch_id TEXT, source TEXT, identifier TEXT, pmcid TEXT,
           PRIMARY KEY(batch_id,source,identifier));
    """)
    ids = sorted(r["accession"] for r in records(work / "snapshot/assemblies.tsv"))
    for group in chunks(ids, 35):
        term = europe_query(group)
        key = hashlib.sha256(term.encode()).hexdigest()
        candidates = json.loads((work / "epmc" / (key + ".json")).read_text())
        db.executemany("INSERT INTO scholarly_batch_members VALUES (?,?)", ((acc, key) for acc in group))
        db.executemany(
            "INSERT INTO scholarly_batch_hits VALUES (?,?,?,?)", ((key, src, pid, pmc) for pmc, src, pid in candidates)
        )
    from animal_publication_database import rows

    bodies = {r["pmcid"] for r in rows(work / "verified/article_bodies.tsv.gz")}
    db.executemany(
        "INSERT OR IGNORE INTO article_search VALUES (?,?,?)",
        (
            (r["pmcid"], int(r["pmcid"] in bodies), r["availability"])
            for r in records(work / "snapshot/europe_pmc_articles.tsv")
        ),
    )
    retired = {r["pmid"] for r in records(work / "snapshot/retracted_pmids.tsv")}
    for r in records(work / "snapshot/europe_pmc_indexed.tsv"):
        key = r["doi"].lower() or ("PMID:" + r["pmid"] if r["pmid"] else r["source"] + ":" + r["id"])
        db.execute(
            "INSERT OR IGNORE INTO papers VALUES (?,?,?,?,?,?,?)",
            (key, r["doi"].lower(), r["pmid"], "", r["title"], r["date"], int(r["pmid"] in retired)),
        )
        db.execute(
            "INSERT OR IGNORE INTO assembly_papers VALUES (?,?,?,?,?)",
            (r["accession"], key, "europe_pmc_indexed_accession", r["locator"], ""),
        )
