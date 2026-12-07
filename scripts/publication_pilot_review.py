"""Build local metadata and short context packets for the preselected discovery sample."""

import re
from collections import defaultdict
from xml.etree import ElementTree as ET

from pilot_publication_links import EUTILS, chunks, read_table, save_table


def flat(node):
    return " ".join(" ".join(node.itertext()).split()) if node is not None else ""


def passages(article, identifiers):
    """Prefer a versioned accession and keep its context short for local review."""
    if article is None:
        return ""
    nodes = (
        article.findall(".//body//p")
        + article.findall(".//body//tr")
        + article.findall(".//back//ref")
    )
    results = []
    for token in dict.fromkeys(identifiers):
        if not token or len(token) < 5:
            continue
        for node in nodes:
            block = flat(node)
            match = re.search(re.escape(token), block, re.IGNORECASE)
            if match:
                text = block[max(0, match.start() - 110) : match.end() + 125]
                if text not in results:
                    results.append(text)
                    break
    return " | ".join(results[:4])


def review_packets(client, output):
    rows = {
        r["accession"]: r
        for r in read_table(output / "assemblies.tsv")
        if r["review_sample"] == "1" and r["group"] != "strong"
    }
    routes = defaultdict(lambda: defaultdict(set))
    for acc, row in rows.items():
        for column, route in [
            ("direct", "assembly_link"),
            ("project_pmids", "project_link"),
        ]:
            for pmid in filter(None, row[column].split("|")):
                routes[acc]["PMID" + pmid].add(route)
    for row in read_table(output / "mentions.tsv"):
        if row["accession"] in rows:
            routes[row["accession"]][row["pmcid"]].add(row["route"] + "_mention")

    metadata = {}
    pmids = sorted(
        {
            key[4:]
            for candidates in routes.values()
            for key in candidates
            if key.startswith("PMID")
        }
    )
    for group in chunks(pmids, 40):
        data = client.get(
            EUTILS + "esummary.fcgi",
            {"db": "pubmed", "retmode": "json", "id": ",".join(group)},
        )
        for uid in data["result"]["uids"]:
            rec = data["result"][uid]
            ids = {e["idtype"]: e["value"] for e in rec.get("articleids", [])}
            metadata["PMID" + uid] = {
                "pmid": uid,
                "pmcid": ids.get("pmc", ""),
                "doi": ids.get("doi", ""),
                "title": rec.get("title", ""),
            }
    pmcs = sorted(
        {
            key
            for candidates in routes.values()
            for key in candidates
            if key.startswith("PMC")
        }
        | {x["pmcid"] for x in metadata.values() if x["pmcid"]}
    )
    for rec in list(metadata.values()):
        if rec["pmcid"]:
            metadata.setdefault(rec["pmcid"], rec)
    articles = {}
    for group in chunks(pmcs, 5):
        raw = client.get(
            EUTILS + "efetch.fcgi",
            {"db": "pmc", "retmode": "xml", "id": ",".join(s[3:] for s in group)},
            xml=True,
        )
        root = ET.fromstring(raw)
        for article in [root] if root.tag == "article" else root.findall("article"):
            head = article.find("./front/article-meta")
            if head is None:
                continue
            ids = {e.get("pub-id-type"): flat(e) for e in head.findall("article-id")}
            pmc = ids.get("pmcaid") or ids.get("pmcid") or ids.get("pmc", "")
            if not pmc:
                continue
            pmc = pmc if pmc.startswith("PMC") else "PMC" + pmc
            articles[pmc] = article
            metadata[pmc] = {
                "pmid": ids.get("pmid", ""),
                "pmcid": pmc,
                "doi": ids.get("doi", ""),
                "title": flat(head.find("./title-group/article-title")),
            }

    packets = []
    for acc, row in rows.items():
        combined = defaultdict(set)
        for key, sources in routes[acc].items():
            combined[metadata.get(key, {}).get("pmcid") or key].update(sources)
        for key, sources in sorted(combined.items()):
            meta = metadata.get(
                key,
                {
                    "pmcid": key if key.startswith("PMC") else "",
                    "pmid": "",
                    "doi": "",
                    "title": "",
                },
            )
            article = articles.get(key)
            tokens = [
                acc,
                row["genbank"],
                row["refseq"],
                acc.split(".")[0],
                row["name"],
                row["wgs"],
                *row["bioproject"].split("|"),
            ]
            packets.append(
                dict(
                    meta,
                    accession=acc,
                    routes="|".join(sorted(sources)),
                    full_text=int(
                        article is not None and article.find("body") is not None
                    ),
                    context=passages(article, tokens),
                )
            )
    save_table(
        output / "review-packets.tsv",
        packets,
        [
            "accession",
            "routes",
            "pmid",
            "pmcid",
            "doi",
            "title",
            "full_text",
            "context",
        ],
    )
