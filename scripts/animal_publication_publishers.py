"""Look up version-specific Genome Note XML from the two publishing platforms."""

import argparse
import hashlib
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from animal_publication_snapshot import table
from lxml import etree

JOURNALS = {"2398-502X": "wellcomeopenresearch.org", "2046-1402": "f1000research.com"}


def get(url, params=None, article=False):
    for attempt in range(5):
        try:
            r = requests.get(
                url, params=params, timeout=(15, 95), headers={"User-Agent": "genbargo/0.2 (genome-publication-index)"}
            )
            if article and r.status_code in (401, 403, 404, 410):
                return None
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 4:
                raise
            time.sleep(2**attempt)


def catalog(issn, cache):
    dest = cache / (issn + ".json")
    if dest.exists():
        return json.loads(dest.read_text())
    cursor = "*"
    records = {}
    while True:
        raw = get(
            f"https://api.crossref.org/journals/{issn}/works",
            {"query.title": "genome", "rows": 500, "cursor": cursor, "select": "DOI,title,resource"},
        )
        page = json.loads(raw)["message"]
        for r in page["items"]:
            title = (r.get("title") or [""])[0]
            url = r.get("resource", {}).get("primary", {}).get("URL", "")
            if re.fullmatch("https?://" + re.escape(JOURNALS[issn]) + r"/articles/\d+-\d+/v\d+/?", url):
                records[r["DOI"].lower()] = [title, url.rstrip("/") + "/xml"]
        if len(page["items"]) < 500:
            break
        cursor = page["next-cursor"]
    tmp = dest.with_suffix(".part")
    tmp.write_text(json.dumps(records))
    tmp.replace(dest)
    return records


def run(cache, snapshot, seed=None):
    folder = cache / "publisher_articles"
    folder.mkdir(parents=True, exist_ok=True)
    works = {}
    for issn in JOURNALS:
        works.update(catalog(issn, folder))

    def record(item):
        doi, (title, url) = item
        digest = hashlib.sha256(doi.encode()).hexdigest()[:16]
        path = folder / ("F1000_" + digest + ".xml")
        unavailable = path.with_suffix(".unavailable")
        mismatch = path.with_suffix(".different-doi")
        data = None
        if not path.exists() and not unavailable.exists() and not mismatch.exists():
            if seed and (seed / path.name).exists():
                data = (seed / path.name).read_bytes()
            else:
                data = get(url, article=True)
            if data:
                parser = etree.XMLParser(resolve_entities=False, no_network=True, huge_tree=True)
                root = etree.fromstring(data, parser)
                actual = root.findtext("front/article-meta/article-id[@pub-id-type='doi']", "").lower()
                if actual != doi:
                    mismatch.write_text(actual)
                    return doi, title, url, "different_doi"
                tmp = path.with_suffix(".part")
                tmp.write_bytes(data)
                tmp.replace(path)
            else:
                unavailable.touch()
        status = "different_doi" if mismatch.exists() else "unavailable"
        return doi, title, url, "retrieved" if path.exists() else status

    with ThreadPoolExecutor(4) as workers:
        rows = list(workers.map(record, sorted(works.items())))
    table(snapshot / "publisher_catalog.tsv", ["doi", "title", "xml_url", "availability"], rows)
    print(f"{len(rows)} publisher versions, {sum(r[3] == 'retrieved' for r in rows)} retrieved", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--seed", type=Path, help="existing DOI-keyed publisher XML cache")
    args = parser.parse_args()
    run(args.cache, args.snapshot, args.seed)
