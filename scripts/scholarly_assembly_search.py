"""Find literature candidates and source-located assembly mentions in public scholarly databases."""

import re
from urllib.parse import quote, urlencode
from xml.etree import ElementTree as ET

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
PMC_FETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def literal_accession(accession):
    return re.compile(r"(?<![A-Za-z0-9_])" + re.escape(accession) + r"(?![A-Za-z0-9_]|\.\d)", re.I)


def passage_text(node):
    parts = [node.text or ""]
    for child in node:
        if child.tag not in {"table-wrap", "fig", "sub-article"}:
            value = passage_text(child)
            if child.tag in {"xref", "sup", "label", "element-citation", "pub-id", "mixed-citation", "ext-link"}:
                value = " " + value + " "
            parts.append(value)
        parts.append(child.tail or "")
    return "".join(parts)


def article_mentions(xml, accession, pmcid):
    try:
        root = ET.fromstring(xml)
    except ET.ParseError as exc:
        raise ValueError("Invalid full-text XML") from exc
    article = root if root.tag == "article" else root.find(".//article")
    if article is None:
        raise ValueError("No article in the full-text response")
    ids = article.findall("./front/article-meta/article-id")
    if not any(
        n.get("pub-id-type") in {"pmc", "pmcid"} and (n.text or "").strip().removeprefix("PMC") == pmcid[3:]
        for n in ids
    ):
        raise ValueError("Returned full text did not identify the requested PMCID")
    pattern = literal_accession(accession)
    parents = {child: node for node in article.iter() for child in node}
    found = []
    for node in article.iter():
        if node.tag not in {"p", "tr", "ref"}:
            continue
        ancestors = []
        parent = parents.get(node)
        while parent is not None:
            ancestors.append(parent)
            parent = parents.get(parent)
        if any(n.tag in {"tr", "ref", "sub-article"} for n in ancestors):
            continue
        if node.tag == "tr":
            value = " | ".join(passage_text(cell) for cell in node)
        else:
            value = passage_text(node)
        value = " ".join(value.split())
        match = pattern.search(value)
        if not match:
            continue
        section = next((n for n in ancestors if n.tag == "sec"), None)
        locator = (
            "".join(section.find("title").itertext())
            if section is not None and section.find("title") is not None
            else ""
        )
        table = next((n for n in ancestors if n.tag == "table-wrap"), None)
        if node.tag == "tr" and table is not None:
            number = next(i for i, row in enumerate(table.iter("tr"), 1) if row is node)
            locator = f"{table.findtext('label') or 'Table'}, row {number}"
        elif node.tag == "ref":
            locator = f"References, {node.findtext('label') or node.get('id') or 'reference'}"
        anchor = next((n.get("id") for n in [node, *ancestors] if n.get("id")), "")
        before = list(re.finditer(r"\S+", value[: match.start()]))[-12:]
        after = list(re.finditer(r"\S+", value[match.end() :]))[:10]
        start = before[0].start() if before else match.start()
        end = match.end() + (after[-1].end() if after else 0)
        found.append(
            {
                "locator": locator.strip()
                or ("Abstract" if any(n.tag == "abstract" for n in ancestors) else "Article text"),
                "excerpt": value[start:end],
                "source_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
                + ("#" + quote(anchor) if anchor else ""),
            }
        )
    return {"mention_count": len(found), "first_mentions": found[:8]}


def full_text(client, accession, pmcid):
    try:
        return article_mentions(client.get(f"{EUROPE_PMC}/{pmcid}/fullTextXML", {}, xml=True), accession, pmcid)
    except (ValueError, OSError, RuntimeError):
        xml = client.get(PMC_FETCH, {"db": "pmc", "id": pmcid[3:], "retmode": "xml"}, xml=True)
        return article_mentions(xml, accession, pmcid)


def scholarly_search(client, accession, limit, context_limit, errors):
    """Keep each index's results distinguishable, including zero hits and failed routes."""
    searches = {}
    candidates = {}
    for route, query in (
        ("europe_pmc_text", f'"{accession}"'),
        ("europe_pmc_accession", f'ACCESSION_ID:"{accession}"'),
    ):
        searches[route] = {"query": query, "url": "https://europepmc.org/search?" + urlencode({"query": query})}
        try:
            data = client.get(EUROPE_PMC + "/search", {"query": query, "format": "json", "pageSize": limit})
            if "hitCount" not in data or not isinstance(data.get("resultList", {}).get("result"), list):
                raise ValueError("Incomplete Europe PMC search response")
            rows = data["resultList"]["result"]
            count = int(data["hitCount"])
            if len(rows) != min(count, limit):
                raise ValueError("Incomplete Europe PMC result page")
            searches[route].update(hit_count=count, returned=len(rows), truncated=count > len(rows))
            for row in rows:
                source, identifier = row["source"], row["id"]
                paper = candidates.setdefault(
                    (source, identifier),
                    {
                        "source": source,
                        "id": identifier,
                        "pmid": row.get("pmid"),
                        "pmcid": row.get("pmcid"),
                        "doi": row.get("doi"),
                        "title": row.get("title"),
                        "first_publication_date": row.get("firstPublicationDate"),
                        "open_access": row.get("isOpenAccess") == "Y",
                        "url": f"https://europepmc.org/article/{quote(source, safe='')}/{quote(identifier, safe='')}",
                        "routes": [],
                    },
                )
                paper["routes"].append(route)
        except (KeyError, OSError, ValueError, RuntimeError) as exc:
            errors[route] = str(exc)
    route = "pubmed_secondary_source"
    query = f'"{accession}"[SI]'
    searches[route] = {"query": query, "url": "https://pubmed.ncbi.nlm.nih.gov/?" + urlencode({"term": query})}
    try:
        hits = client.search_ids(query, db="pubmed", retmax=limit)
        ids, count = hits["idlist"], int(hits["count"])
        if len(ids) != min(count, limit):
            raise ValueError("Incomplete PubMed search page")
        searches[route].update(
            hit_count=count,
            returned=len(ids),
            truncated=count > len(ids),
            warnings=hits.get("warninglist", {}),
            index_messages=hits.get("errorlist", {}),
        )
        for pmid in ids:
            paper = candidates.setdefault(
                ("MED", pmid),
                {
                    "source": "MED",
                    "id": pmid,
                    "pmid": pmid,
                    "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                    "routes": [],
                },
            )
            paper["routes"].append(route)
    except (KeyError, OSError, ValueError, RuntimeError) as exc:
        errors[route] = str(exc)

    contexts = {}
    for paper in candidates.values():
        pmcid = paper.get("pmcid") or ""
        if not paper.get("open_access") or not re.fullmatch(r"PMC[0-9]+", pmcid):
            continue
        if pmcid not in contexts and len(contexts) < context_limit:
            try:
                contexts[pmcid] = full_text(client, accession, pmcid)
            except (OSError, ValueError, RuntimeError) as exc:
                errors[f"full_text_{pmcid}"] = str(exc)
                contexts[pmcid] = {"status": "unavailable"}
        if pmcid in contexts:
            paper["full_text"] = contexts[pmcid]
    return {"searches": searches, "candidates": list(candidates.values()), "full_text_limit": context_limit}
