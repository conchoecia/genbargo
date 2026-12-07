"""Classify original-article evidence and exact animal accession mentions in JATS.

Supply the inventory directory, an output directory and one or more article
directories. The reviewed bridge input and original approvals are in the
repository. No sequence data are used. Text mentions alone remain candidates.
"""

import argparse
import csv
import gzip
import io
import re
from collections import defaultdict
from datetime import date
from pathlib import Path

from animal_paper_evidence import ACCESSION as ACC
from animal_paper_evidence import Observation, excerpt, license_and_credit, mention_contexts
from animal_publication_snapshot import table
from lxml import etree

SPEC = Path(__file__).resolve().parents[1] / "assembly_specifications"
LABELS = {
    "genbank assembly accession",
    "genbank accession",
    "assembly accession number",
    "assembly accession",
    "accession of alternate haplotype",
    "alternate haplotype accession",
    "accession of alternative haplotype",
    "accession of alternate haplotypes",
}
PRESENT = re.compile(
    r"\b(?:we (?:here |have )?(?:present|report|assembl\w*|generated|produced|constructed|sequenced)"
    r"|here (?:we |is |we have )|this (?:study|paper) (?:presents|reports)|was assembled)",
    re.I,
)
DEPOSIT = re.compile(r"\b(?:deposit(?:ed|ion)|submit(?:ted|ting)|archived|available (?:in|at|under|from))\b", re.I)
REUSE = re.compile(
    r"\b(?:downloaded|retrieved|obtained from|previously|mapped to|aligned to|comparison|"
    r"another|independent|previous|earlier|recently|currently available|other studies|submitted by|compared|used as|used in this study|for alignment|taken from|reannotat\w*|existing|based on|other species|publicly available genomes)\b",
    re.I,
)
OWNERSHIP = re.compile(
    r"\b(?:our (?:final |genome )?assembly|final (?:genome )?assembly|new (?:[\w.-]+ )?(?:genome )?assembly|"
    r"(?:generated|presented|reported|produced) in this (?:paper|study|article)|we (?:have )?(?:submitted|deposited))\b",
    re.I,
)
SENTENCES = re.compile(r"(?<=[.!?])\s+(?=[A-Z])")
FIELDS = ["Assembly Accession", "PublicationDate", "DOI", "PMID", "Publication", "Source", "EvidenceLocator"]


def read(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def words(element):
    return " ".join("".join(element.itertext()).split()) if element is not None else ""


def publication_date(meta):
    dates = []
    for node in meta.findall("pub-date"):
        if (node.get("pub-type") or node.get("date-type") or "pub") not in {"epub", "ppub", "pub", "epub-ppub"}:
            continue
        try:
            dates.append(date(*(int(node.findtext(k, "")) for k in ("year", "month", "day"))))
        except ValueError:
            continue
    return min(dates).isoformat() if dates else ""


def title_matches(title, species):
    return bool(species and re.search(r"(?<!\w)" + re.escape(species) + r"(?!\w)", title, re.I))


def article_evidence(root, meta, title, found, inventory):
    """Return exact build locators in a producer table or explicit deposition sentence."""
    abs_text = " ".join(words(x) for x in meta.findall("abstract"))
    if not PRESENT.search(abs_text):
        return {}
    unique_taxa = {acc for acc in found if title_matches(title, inventory[acc]["species"])}
    if not unique_taxa:
        return {}
    if not re.search(r"\b(?:genomes?|assembl(?:y|ies))\b", title, re.I):
        return {}
    evidence = defaultdict(list)
    if re.search(r"\b(?:genome sequences? of|genome assembl(?:y|ies)|de novo genome|reference genome)\b", title, re.I):
        for tab in root.xpath("./body//table-wrap"):
            caption = words(tab.find("caption")).lower()
            if not re.search(r"\bgenome (?:assembly |assemblies |sequencing )?(?:data|statistics|metrics)\b", caption):
                continue
            if re.search(r"compar|endosymbiont|previous|other species", caption):
                continue
            for tr in tab.xpath(".//tr"):
                cells = [words(c) for c in tr.xpath("./td|./th")]
                if len(cells) > 1 and cells[0].casefold() in LABELS:
                    for cell in cells[1:]:
                        acc = cell.strip(" .")
                        if acc in unique_taxa:
                            loc = f"{words(tab.find('label')) or 'Genome data table'}, {cells[0]}"
                            evidence[acc].append(Observation("producer_table_row", loc, " ".join(cells), acc))
    for par in root.xpath("./body//p | ./back//sec//p | ./front/article-meta/abstract//p"):
        para = " ".join(" ".join(par.itertext()).split())
        if par.xpath(".//table|ancestor::table-wrap"):
            continue
        if not ACC.search(para) or not DEPOSIT.search(para):
            continue
        # Keep a single exact accession, in the same sentence as its deposition.
        for sent in SENTENCES.split(para):
            accs = set(ACC.findall(sent))
            if len(accs) != 1 or not accs <= unique_taxa or len(sent) > 750:
                continue
            acc = next(iter(accs))
            if REUSE.search(sent) or not DEPOSIT.search(sent):
                continue
            if not re.search(
                r"\b(?:genome assembly|assembled genome|genome assemblies|genome sequence|"
                r"chromosome-level assembly|chromosome-scale assembly|final assembly)\b",
                sent,
                re.I,
            ):
                continue
            if not re.search(r"\b(?:GenBank|NCBI|ENA|DDBJ|accession)\b", sent, re.I):
                continue
            section = par.xpath("ancestor::sec[1]/title")
            section_title = words(section[0]) if section else ""
            in_deposition = re.search(
                r"data (?:availab|access|deposition|records)|availability of data|accession numbers",
                section_title,
                re.I,
            )
            ownership = OWNERSHIP.search(sent)
            if not ownership and (not in_deposition or len(unique_taxa) > 1):
                continue
            loc = (words(section[0]) if section else "Article text") + ", genome deposition statement naming " + acc
            evidence[acc].append(Observation("deposition_statement", loc, sent, acc))
    # Scientific Data often links the deposit using a numbered data reference.
    # Resolve only an explicit producer deposit in Data Availability and only its cited reference.
    for sec in root.xpath("./body//sec | ./back//sec"):
        if not re.fullmatch(r"data (?:availability|records)(?: statement)?", words(sec.find("title")), re.I):
            continue
        for par in sec.xpath("./p"):
            para = words(par)
            if len(para) > 750 or REUSE.search(para) or not DEPOSIT.search(para):
                continue
            if not re.search(
                r"\b(?:our (?:genome |final )?assembly|(?:genome assembly|assembled genome|"
                r"genome sequence) (?:generated |produced |assembled |reported |obtained )?"
                r"(?:in (?:this|the present) study|here))\b",
                para,
                re.I,
            ):
                continue
            if not re.search(r"NCBI|GenBank|ENA|DDBJ", para, re.I):
                continue
            for refid in par.xpath(".//xref[@ref-type='bibr']/@rid"):
                refs = root.xpath(".//ref[@id=$ref]", ref=refid)
                if len(refs) != 1:
                    continue
                targets = set(ACC.findall(etree.tostring(refs[0], encoding="unicode")))
                if len(targets) == 1 and targets <= unique_taxa:
                    acc = next(iter(targets))
                    loc = f"{words(sec.find('title'))}, producer deposition and data reference {refid}"
                    evidence[acc].append(Observation("deposition_reference", loc, para, DEPOSIT.search(para).group()))
    return evidence


PROJECT = re.compile(r"\bPRJ(?:NA|EB|DB)\d+\b")
WGS = re.compile(r"\b([A-Z]{4,6}(?!00)[0-9]{2})(?:0{6,9})?\b")


def deposit_index(inventory):
    by_identifier = defaultdict(set)
    for acc, row in inventory.items():
        if acc.startswith("GCA_"):
            for key in [row["wgs"], *row["projects"].split(",")]:
                if key:
                    by_identifier[key].add(acc)
    return by_identifier


def named_deposits(root, meta, title, inventory, index):
    """Identify one deposited GenBank version by its archive project and an independent build identifier."""
    if not re.search(r"\b(?:genome|genomes|assemblies|assembly)\b", title, re.I) or not PRESENT.search(
        " ".join(words(x) for x in meta.findall("abstract"))
    ):
        return {}
    result = defaultdict(list)
    for sec in root.xpath("./body//sec | ./back//sec"):
        label = words(sec.find("title"))
        if not re.search(r"^data (?:availab|records|access)|^availability of data", label, re.I):
            continue
        for par in sec.xpath("./p"):
            paragraph = " ".join(" ".join(par.itertext()).split())
            for passage in SENTENCES.split(paragraph):
                if (
                    len(passage) > 1500
                    or not DEPOSIT.search(passage)
                    or REUSE.search(passage)
                    or not re.search(
                        r"genome assembl(?:y|ies)|assembled genome|whole.genome shotgun|genome sequence", passage, re.I
                    )
                ):
                    continue
                if not OWNERSHIP.search(passage) and (
                    len(set(PROJECT.findall(paragraph))) > 1
                    or len(set(ACC.findall(paragraph))) > 1
                    or not re.search(r"deposited|submitted|archived", passage, re.I)
                ):
                    continue
                ids = set(PROJECT.findall(passage)) | set(WGS.findall(passage))
                for key in sorted(ids):
                    matches = []
                    for acc in index.get(key, ()):
                        row = inventory[acc]
                        name = row["assembly_name"]
                        named = (
                            len(name) >= 6
                            and re.search(r"[A-Za-z]{2,}", name)
                            and re.search(r"[0-9]", name)
                            and re.search(r"(?<![\w.-])" + re.escape(name) + r"(?![\w.-])", passage)
                        )
                        stat = ""
                        for metric in ("total_length", "scaffold_n50"):
                            number = row[metric]
                            if (
                                number.isdigit()
                                and int(number) >= 10000
                                and re.search(
                                    r"(?<![\d.])(?:" + re.escape(number) + "|" + f"{int(number):,}" + r")(?![\d.])",
                                    passage,
                                )
                            ):
                                stat = f"{metric} {number}"
                                break
                        if named or (key == row["wgs"] and stat):
                            matches.append((acc, f"assembly name {name}" if named else stat))
                    if len(matches) == 1:
                        acc, anchor = matches[0]
                        if title_matches(title, inventory[acc]["species"]):
                            loc = f"{label}, deposited {key}, {anchor}, unique matching GenBank version"
                            result[acc].append(Observation("deposit_identity_match", loc, passage, key))
    return result


def gztable(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z,
        io.TextIOWrapper(z) as f,
    ):
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def verify(snapshot, out, folders, *, exact_only=False, additional_reviews=()):
    inventory = {r["accession"]: r for r in read(snapshot / "assemblies.tsv")}
    known_pmids = {
        r["doi"].lower(): r["pmid"]
        for filename in ("species_papers.tsv", "linked_papers.tsv")
        for r in read(snapshot / filename)
        if r["doi"] and r["pmid"]
    }
    identifiers = {} if exact_only else deposit_index(inventory)
    retired = {r["pmid"] for r in read(snapshot / "retracted_pmids.tsv")}
    reviewed = defaultdict(dict)
    curated = read(SPEC / "animal_reviewed_evidence.tsv") + list(additional_reviews)
    for r in curated + read(snapshot / "supplement_evidence.tsv"):
        reviewed[r["DOI"].lower()][r["Assembly Accession"]] = r["EvidenceLocator"]
    validated = {}
    for row in curated:
        acc, doi = row["Assembly Accession"], row["DOI"].lower()
        if acc in inventory and row["PMID"] not in retired:
            date.fromisoformat(row["PublicationDate"])
            validated[acc, doi] = tuple(row[field] for field in FIELDS)
    mentions = set()
    observations = set()
    artifacts = {}
    bodies = set()
    for folder in folders:
        for path in sorted(folder.glob("*.xml")):
            raw = path.read_bytes()
            root = etree.fromstring(raw, etree.XMLParser(resolve_entities=False, no_network=True, huge_tree=True))
            if root.tag != "article":
                continue
            meta = root.find("front/article-meta")
            if meta is None:
                continue
            ids = {a.get("pub-id-type"): words(a) for a in meta.findall("article-id")}
            doi = ids.get("doi", "").lower().strip()
            pmid = ids.get("pmid", "") or known_pmids.get(doi, "")
            pmc = ids.get("pmcid") or ids.get("pmcaid") or ids.get("pmc", "")
            if pmc and not pmc.startswith("PMC"):
                pmc = "PMC" + pmc
            if (
                pmc
                and root.find("body") is not None
                and root.xpath("./body//p[string-length(normalize-space(.)) > 100]")
            ):
                bodies.add(pmc)
            paper = doi or pmc or ("PMID:" + pmid if pmid else "")
            if not paper:
                continue
            found = {a.decode() for a in set(re.findall(rb"\bGC[AF]_\d{9}\.\d+(?!\d)", raw)) if a.decode() in inventory}
            title = words(meta.find("title-group/article-title"))
            day = publication_date(meta)
            journal = words(root.find("front/journal-meta/journal-title-group/journal-title"))
            source = "https://pmc.ncbi.nlm.nih.gov/articles/" + pmc + "/" if pmc else "https://doi.org/" + doi
            if (
                pmid
                and pmid in retired
                or root.get("article-type") in {"correction", "retraction"}
                or meta.xpath("related-article[contains(@related-article-type,'retract')]")
            ):
                continue
            previous = artifacts.get(paper)
            artifacts[paper] = (
                paper,
                doi,
                pmid or (previous[2] if previous else ""),
                pmc or (previous[3] if previous else ""),
                title,
                day,
            )
            mentions.update((acc, paper) for acc in found)
            license_url, credit = license_and_credit(meta)
            article_url = (
                "https://pmc.ncbi.nlm.nih.gov/articles/" + pmc + "/"
                if pmc
                else "https://doi.org/" + doi
                if doi
                else "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/"
            )

            def record(acc, obs):
                snippet = excerpt(obs.passage, obs.anchor) if license_url else ""
                observations.add((acc, paper, obs.kind, obs.locator, article_url, snippet, license_url, credit))

            if found:
                for acc, obs in mention_contexts(root, found):
                    record(acc, obs)
            if (
                not day
                or not doi.startswith("10.")
                or not journal
                or (
                    root.get("article-type") not in {"research-article", "data-paper", "brief-report", "article"}
                    and not (
                        root.get("article-type") == "other"
                        and journal in {"Wellcome Open Research", "F1000Research"}
                        and any(
                            words(node).casefold() == "genome note"
                            for node in meta.findall("article-categories//subject")
                        )
                    )
                )
                or re.search(r"biorxiv|medrxiv|preprint", journal, re.I)
            ):
                continue
            verified = {}
            for acc, matches in article_evidence(root, meta, title, found, inventory).items():
                for obs in matches:
                    record(acc, obs)
                    if acc not in verified or obs.kind == "producer_table_row":
                        verified[acc] = obs.locator
            for acc, matches in (named_deposits(root, meta, title, inventory, identifiers) if not exact_only else {}).items():
                for obs in matches:
                    record(acc, obs)
                    verified[acc] = obs.locator
            verified.update(reviewed.get(doi, {}))
            for acc, loc in verified.items():
                if acc in inventory:
                    row = (acc, day, doi, pmid, title, source, loc)
                    key = (acc, doi)
                    if key not in validated or row[1] < validated[key][1]:
                        validated[key] = row
    existing = {r["Assembly Accession"]: r for r in read(SPEC / "publication_approvals.tsv")}
    first = {}
    for row in sorted(validated.values(), key=lambda r: (r[1], r[2])):
        acc, day = row[:2]
        if acc not in first and (acc not in existing or day < existing[acc]["PublicationDate"]):
            first[acc] = row
    table(out / "animal_journal_approvals.tsv", FIELDS, (first[a] for a in sorted(first)))
    gztable(out / "producer_evidence.tsv.gz", FIELDS, (validated[key] for key in sorted(validated)))
    gztable(out / "article_bodies.tsv.gz", ["pmcid"], ((pmc,) for pmc in sorted(bodies)))
    gztable(
        out / "article_observations.tsv.gz",
        ["accession", "paper_id", "kind", "locator", "source_url", "excerpt", "license_url", "credit"],
        sorted(observations),
    )
    gztable(out / "article_mentions.tsv.gz", ["accession", "paper_id"], sorted(mentions))
    gztable(
        out / "article_metadata.tsv.gz",
        ["paper_id", "doi", "pmid", "pmcid", "title", "publication_date"],
        (artifacts[k] for k in sorted(artifacts)),
    )
    print(
        f"Article mentions {len(mentions)}, producer pairs {len(validated)}, new or earlier approvals {len(first)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("articles", type=Path, nargs="+")
    args = parser.parse_args()
    verify(args.snapshot, args.output, args.articles)
