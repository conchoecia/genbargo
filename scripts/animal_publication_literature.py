"""Discover literature for the animal assembly snapshot and cache available PMC articles."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from animal_publication_snapshot import Archive, chunks, table
from lxml import etree


def records(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def download_articles(api, ids, folder):
    folder.mkdir(parents=True, exist_ok=True)
    missing = sorted(
        x for x in ids if not (folder / (x + ".xml")).exists() and not (folder / (x + ".unavailable")).exists()
    )

    def fetch(group):
        raw = api.request("efetch", {"db": "pmc", "id": ",".join(group)}, xml=True)
        root = etree.fromstring(raw, etree.XMLParser(resolve_entities=False, no_network=True, huge_tree=True))
        if root.tag not in ("pmc-articleset", "article"):
            raise ValueError(f"Unexpected PMC response: {root.tag} {str(raw[:180])}")
        present = set()
        for art in [root] if root.tag == "article" else root.findall("article"):
            meta = art.find("front/article-meta")
            if meta is None:
                continue
            keys = {x.get("pub-id-type"): (x.text or "").removeprefix("PMC") for x in meta.findall("article-id")}
            key = next((keys[k] for k in ("pmcaid", "pmcid", "pmc") if keys.get(k) in group), None)
            if key:
                temp = folder / (key + ".part")
                temp.write_bytes(etree.tostring(art))
                temp.replace(folder / (key + ".xml"))
                present.add(key)
        for key in set(group) - present:
            (folder / (key + ".unavailable")).touch()

    with ThreadPoolExecutor(5) as workers:
        for _ in workers.map(fetch, chunks(missing, 12)):
            pass


def run(cache, snapshot):
    api = Archive(cache)
    folder = cache.parent / "articles"
    genre = '("Wellcome Open Res"[journal] OR "F1000Research"[journal]) AND (genome[Title] OR genomes[Title])'
    notes = api.frame(genre, db="pmc")
    print(f"Fetching {len(notes)} genome-note journal articles", flush=True)
    download_articles(api, notes, folder)
    accessions = [r["accession"] for r in records(snapshot / "assemblies.tsv")]

    def search(group):
        term = " OR ".join('"' + acc + '"[All Fields]' for acc in group)
        result = api.request("esearch", {"db": "pmc", "term": term, "retmax": 9999})["esearchresult"]
        found = set(result["idlist"])
        if int(result["count"]) != len(found):
            if len(group) < 2:
                raise ValueError(f"PMC search limit reached for {group[0]}")
            mid = len(group) // 2
            return search(group[:mid]) | search(group[mid:])
        return found

    ids = set(notes)
    with ThreadPoolExecutor(5) as workers:
        for matches in workers.map(search, chunks(accessions, 60)):
            ids.update(matches)
    print(f"Accession and journal searches nominated {len(ids)} PMC articles", flush=True)
    download_articles(api, ids, folder)
    linked = {p["pmcid"].removeprefix("PMC") for p in records(snapshot / "linked_papers.tsv") if p["pmcid"]}
    download_articles(api, linked - ids, folder)
    table(
        snapshot / "article_search.tsv",
        ["pmcid", "availability"],
        (("PMC" + p, "retrieved" if (folder / (p + ".xml")).exists() else "unavailable") for p in sorted(ids | linked)),
    )
    print(f"{len(ids | linked)} total PMC candidates processed", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    run(args.cache, args.snapshot)
