"""Materialize exact-build journal approvals from the Chrombase validation snapshot and manual review."""
import argparse
import csv
import re
from collections import Counter
from datetime import date, datetime
from pathlib import Path

from lxml import etree, html

FIELDS = ["Assembly Accession", "PublicationDate", "DOI", "PMID", "Publication", "Source", "EvidenceLocator"]
EXACT = {"ANNOUNCEMENT_TEXT_EXACT_DIRECT", "ANNOUNCEMENT_TEXT_EXACT_IDENTITY"}
ACCESSION = re.compile(r"GC[AF]_\d{9}\.\d+")


def read_table(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def article_metadata(path, doi):
    """Match the article version and read a complete publication date from that article."""
    if path.suffix == ".html":
        tree = html.parse(str(path))
        meta = {m.get("name"): m.get("content", "") for m in tree.xpath("//meta[@name]")}
        if meta.get("citation_doi", "").lower() != doi.lower():
            return None
        journal = meta.get("citation_journal_title", "")
        dates = []
        for pattern in ("%Y %b %d", "%Y/%m/%d", "%Y-%m-%d"):
            try:
                dates.append(datetime.strptime(meta.get("citation_publication_date", ""), pattern).date())
                break
            except ValueError:
                continue
        body = tree.getroot().text_content()
    else:
        tree = etree.parse(str(path), etree.XMLParser(resolve_entities=False, no_network=True))
        root = tree.getroot()
        journal = root.findtext("front/journal-meta/journal-title-group/journal-title", "")
        article = root.find("front/article-meta")
        if article is None or root.get("article-type") in {"retraction", "correction", "preprint"}:
            return None
        if article.findtext("article-id[@pub-id-type='doi']", "").lower() != doi.lower():
            return None
        if article.xpath("related-article[contains(@related-article-type, 'retract')]"):
            return None
        dates = []
        for d in article.findall("pub-date"):
            if (d.get("pub-type") or d.get("date-type") or "pub") not in {"epub", "ppub", "pub", "epub-ppub"}:
                continue
            try:
                dates.append(date(*(int(d.findtext(k, "")) for k in ("year", "month", "day"))))
            except ValueError:
                continue
        body = " ".join(root.itertext())
    if not dates:
        return None
    return min(dates).isoformat(), journal.casefold(), set(re.findall(r"\bGC[AF]_\d{9}\.\d+\b", body))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("validation_dir", type=Path, help="Chrombase validation/schultz_2026")
    parser.add_argument("articles_dir", type=Path, help="Source documents named in papers.tsv")
    parser.add_argument("manual", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    papers = {p["paper_id"]: p for p in read_table(args.validation_dir / "papers.tsv")}
    selections, meta, skipped = {}, {}, Counter()
    for claim in read_table(args.validation_dir / "assembly_claims.tsv"):
        acc = claim["assembly_accession"]
        if not (claim["text_evidence_status"] in EXACT and claim["identifier_type"] == "accession_version"
                and ACCESSION.fullmatch(acc) and claim["identifier_value"] == acc):
            continue
        p = papers[claim["paper_id"]]
        key = (p["source_document_id"], p["primary_doi"])
        if key not in meta:
            doc = args.articles_dir / key[0]
            if not doc.is_file():
                parser.error(f"Missing source article {doc.name}")
            meta[key] = article_metadata(doc, key[1])
        record = meta[key]
        if not record or acc not in record[2]:
            skipped["article version, accession or exact date unverified"] += 1
            continue
        journal = record[1] or p["pub_journal"].casefold()
        if not journal or any(term in journal for term in ("biorxiv", "medrxiv", "preprint")):
            skipped["journal unverified"] += 1
            continue
        selections[acc] = [acc, record[0], p["primary_doi"], p["primary_pmid"], p["primary_title"],
                           p["source_url"], f"{claim['text_evidence_status']} {claim['production_fragment_id']} {claim['identity_fragment_id']}"]
    for row in read_table(args.manual):
        acc = row["Assembly Accession"]
        # Producer preprints are indexed separately at runtime.
        if row.get("PublicationType") == "preprint" or "preprint" in row["Publication"].casefold():
            continue
        if acc not in selections or row["PublicationDate"] <= selections[acc][1]:
            selections[acc] = [acc, row["PublicationDate"], row["DOI"], row["PMID"], row["Publication"],
                               "https://doi.org/" + row["DOI"], row["Source"]]
    with args.output.open("w", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(selections[k] for k in sorted(selections))
    print(f"{len(selections)} exact builds, {len({r[2] for r in selections.values()})} journal articles. Excluded: {dict(skipped)}")


if __name__ == "__main__":
    main()
