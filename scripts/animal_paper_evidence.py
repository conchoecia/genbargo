"""Retain short, source-located observations about an assembly in article XML."""

import re
from typing import NamedTuple

ACCESSION = re.compile(r"\bGC[AF]_\d{9}\.\d+(?!\d)")
LICENSE = re.compile(
    r"https?://creativecommons\.org/(?:licenses/by/[1-4]\.0|publicdomain/(?:zero|mark)/1\.0)/?(?=$|[\s?#])", re.I
)


class Observation(NamedTuple):
    kind: str
    locator: str
    passage: str
    anchor: str


def license_and_credit(meta):
    """Read the license attached to the article, excluding licenses for referenced material."""
    for element in meta.xpath("./permissions/license/descendant-or-self::*"):
        for value in [element.get("{http://www.w3.org/1999/xlink}href", ""), element.text or ""]:
            match = LICENSE.search(value.strip())
            if match:
                owner = meta.find("permissions/copyright-statement")
                credit = " ".join("".join(owner.itertext()).split()) if owner is not None else ""
                if not credit:
                    authors = meta.xpath("./contrib-group/contrib[@contrib-type='author']")
                    if authors:
                        author = authors[0]
                        credit = author.findtext("name/surname") or "".join(author.itertext()).strip()
                        if len(authors) > 1:
                            credit += " et al."
                return match.group().replace("http://", "https://").rstrip("/") + "/", credit
    return "", ""


def excerpt(passage, anchor, limit=24):
    """Take contiguous words around the matched identifier, preserving punctuation."""
    tokens = passage.split()
    center = next((i for i, w in enumerate(tokens) if anchor in w), None)
    if center is None:
        return ""
    start = max(0, min(center - limit // 2, len(tokens) - limit))
    return " ".join(tokens[start : start + limit])


def mention_contexts(root, found):
    """One representative visible mention of each kind per exact build and paper copy."""
    seen = set()
    for node in root.xpath(
        "./front/article-meta/abstract//p | ./body//p[not(ancestor::table-wrap)] | "
        "./body//table-wrap//tr | ./back//sec//p[not(ancestor::table-wrap)] | ./back//ref-list//ref"
    ):
        if node.xpath(".//table | .//p") and node.tag == "p":
            continue
        passage = " ".join(" ".join(node.itertext()).split())
        for acc in sorted(found.intersection(ACCESSION.findall(passage))):
            if node.tag == "tr":
                kind = "table_mention"
                loc = node.xpath("ancestor::table-wrap[1]/label")
            elif node.tag == "ref":
                kind = "bibliography_mention"
                loc = node.xpath("./label")
            else:
                kind = "text_mention"
                loc = node.xpath("ancestor::sec[1]/title")
            if (acc, kind) in seen:
                continue
            seen.add((acc, kind))
            label = " ".join("".join(loc[0].itertext()).split()) if loc else ""
            if node.tag == "ref":
                label = "Reference " + (label or node.get("id", ""))
            if not label:
                label = (
                    "Abstract"
                    if node.xpath("ancestor::abstract")
                    else "Article " + ("table" if node.tag == "tr" else "text")
                )
            # A citation is a locator into another work. Keep its identifier and location.
            yield acc, Observation(kind, label, passage if node.tag != "ref" else "", acc)
