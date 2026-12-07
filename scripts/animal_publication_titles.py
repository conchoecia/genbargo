"""Find genome publications naming an animal in the title, retaining taxon-level leads."""

import argparse
import csv
import re
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from animal_publication_literature import download_articles
from animal_publication_snapshot import Archive, chunks, table

GENOME = "(genome[title] OR genomes[title] OR assembly[title] OR assemblies[title])"


def run(cache, snapshot):
    api = Archive(cache)
    names = defaultdict(set)
    with (snapshot / "assemblies.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            name = row["species"].lower()
            # ESearch names must be literal zoological names suitable for exact title matching.
            if re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+(?: [a-z][a-z-]+)?", name):
                names[name].add(row["taxid"])

    def search(group):
        term = "(" + " OR ".join('"' + s + '" [title]' for s in group) + ") AND " + GENOME
        return api.frame(term, db="pubmed")

    with ThreadPoolExecutor(5) as workers:
        pmids = set().union(*workers.map(search, chunks(sorted(names), 45)))
    papers = api.summaries(pmids, "pubmed")
    targets = set()
    links, metadata = set(), []
    for pmid, paper in sorted(papers.items()):
        title = paper["title"]
        tokens = re.findall(r"[a-z]+(?:-[a-z]+)*", title.lower())
        animals = {
            taxon
            for size in (2, 3)
            for i in range(len(tokens) - size + 1)
            for taxon in names.get(" ".join(tokens[i : i + size]), ())
        }
        if not animals:
            continue
        ids = {x["idtype"]: x["value"] for x in paper.get("articleids", [])}
        pmc = ids.get("pmc", "")
        if pmc:
            targets.add(pmc.removeprefix("PMC"))
        metadata.append((pmid, pmc, ids.get("doi", ""), title, paper.get("pubdate", "")))
        links.update((taxon, pmid) for taxon in animals)
    table(snapshot / "species_titles.tsv", ["taxid", "pmid"], sorted(links))
    table(snapshot / "species_papers.tsv", ["pmid", "pmcid", "doi", "title", "pubdate"], metadata)
    print(f"{len(metadata)} species-title papers, {len(targets)} PMC records", flush=True)
    accession_folder = cache.parent / "articles"
    remaining = {
        n
        for n in targets
        if not (accession_folder / (n + ".xml")).exists() and not (accession_folder / (n + ".unavailable")).exists()
    }
    download_articles(api, remaining, cache.parent / "title_articles")
    table(
        snapshot / "title_search.tsv",
        ["pmcid", "availability"],
        (
            (
                "PMC" + n,
                "retrieved"
                if any(
                    (folder / (n + ".xml")).exists() for folder in (accession_folder, cache.parent / "title_articles")
                )
                else "unavailable",
            )
            for n in sorted(targets)
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    run(args.cache, args.snapshot)
