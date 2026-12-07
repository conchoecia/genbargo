"""Find policy language in public archive metadata. Matches are observations for review."""

import html
import re
from xml.etree import ElementTree as ET

POLICY = re.compile(
    r"embargo|data[ -](?:use|usage|re[- ]?use|release|sharing|access) polic|data[ -]use|"
    r"(?:publication|publishing) (?:rights?|priority|restrictions?|moratorium|policy)|"
    r"first (?:right|publication|presentation|genome.wide analysis)|"
    r"(?:unrestricted|restricted|permitted) (?:use|access)|without restriction|"
    r"no (?:publication |use )?restrictions?|(?:free|freely available) (?:to use|for (?:re)?use)|"
    r"(?:restrictions?|moratorium) (?:was |were |has been |have been )?(?:lifted|ended|removed|expired)|"
    r"pre[ -]?publication|Fort Lauderdale|Toronto (?:statement|agreement)|"
    r"permission (?:to|from)|prior (?:approval|consent)|(?:not|do not) (?:publish|use)|"
    r"released? (?:from|without) (?:an? |the )?(?:restriction|embargo)",
    re.I,
)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def text(node):
    return " ".join(node.itertext()) if node is not None else ""


def observations(fields):
    found = []
    for label, value in fields:
        value = html.unescape(value or "")
        urls = re.findall(r"""https?://[^\s"'<>]+""", value)
        plain = " ".join(re.sub(r"<[^>]+>", " ", value).split())
        sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z])", plain)
        for sentence in sentences:
            match = POLICY.search(sentence)
            if not match and not POLICY.search(label):
                continue
            start = max(0, match.start() - 150) if match else 0
            fragment = sentence[start : start + 650]
            found.append(
                {
                    "field": label,
                    "notice_text": fragment,
                    "truncated": fragment != sentence,
                    "policy_links": sorted(
                        {u.rstrip(".,);") for u in urls if POLICY.search(u) or u in sentence or POLICY.search(label)}
                    ),
                }
            )
    return found


def fetch_records(client, database, uids):
    if not uids:
        return {}
    raw = client.get(EUTILS, {"db": database, "id": ",".join(sorted(uids)), "retmode": "xml"}, xml=True)
    try:
        root = ET.fromstring(raw)
    except ET.ParseError as exc:
        raise ValueError(f"Invalid {database} record response") from exc
    if root.tag != {"bioproject": "RecordSet", "biosample": "BioSampleSet"}[database] or root.findall(".//ERROR"):
        raise ValueError(f"Unexpected {database} record response")
    if database == "bioproject":
        return {r.get("uid"): r for r in root.findall("DocumentSummary")}
    return {r.get("id"): r for r in root.findall("BioSample")}


def project_metadata(client, projects):
    # Follow membership toward parents only. An umbrella's other members are unrelated builds.
    known = dict(projects)
    todo = set(projects)
    visited = set()
    results = []
    while todo:
        batch = sorted(todo)[:30]
        todo.difference_update(batch)
        visited.update(batch)
        reason = ""
        try:
            docs = fetch_records(client, "bioproject", batch)
        except (OSError, ValueError, RuntimeError) as exc:
            docs = {}
            reason = str(exc)
        for uid in batch:
            doc = docs.get(uid)
            item = {
                "bioproject": known[uid],
                "uid": uid,
                "scope": "linked_project" if uid in projects else "umbrella_project",
                "source_url": "https://www.ncbi.nlm.nih.gov/bioproject/" + known[uid] + "/",
            }
            results.append(item)
            if doc is None:
                item["status"] = "record_unavailable"
                if reason:
                    item["reason"] = reason
                continue
            accession = doc.find("./Project/ProjectID/ArchiveID")
            if accession is None or accession.get("accession") != known[uid]:
                item.update(status="record_unavailable", reason="BioProject identity mismatch")
                continue
            descr = doc.find("./Project/ProjectDescr")
            fields = []
            if descr is not None:
                for n in descr:
                    if n.tag in {"Title", "Description", "Name", "ExternalLink"} or POLICY.search(n.tag):
                        fields.append((n.get("label") or n.tag, text(n)))
            parents = {}
            for link in doc.findall("ProjectLinks/Link"):
                ref = link.find("ProjectIDRef")
                members = link.findall("Hierarchical/MemberID")
                if (
                    ref is not None
                    and ref.get("archive") == "NCBI"
                    and ref.get("id") != uid
                    and any(n.get("id") == uid for n in members)
                    and ref.get("id")
                    and ref.get("accession")
                ):
                    parents[ref.get("id")] = ref.get("accession")
            known.update(parents)
            todo.update(set(parents) - visited)
            sub = doc.find("Submission")
            item.update(
                status="checked",
                last_update=sub.get("last_update") if sub is not None else None,
                notices=observations(fields),
                parent_projects=sorted(parents.values()),
            )
    return results


def sample_metadata(client, samples):
    docs = fetch_records(client, "biosample", samples)
    result = []
    for uid, acc in sorted(samples.items()):
        node = docs.get(uid)
        item = {
            "biosample": acc,
            "source_url": "https://www.ncbi.nlm.nih.gov/biosample/" + acc + "/",
            "scope": "biosample",
        }
        result.append(item)
        if node is None:
            item["status"] = "record_unavailable"
            continue
        if node.get("accession") != acc:
            item.update(status="record_unavailable", reason="BioSample identity mismatch")
            continue
        fields = [("Title", text(node.find("Description/Title"))), ("Comment", text(node.find("Description/Comment")))]
        fields.extend((a.get("attribute_name") or "Attribute", text(a)) for a in node.findall("Attributes/Attribute"))
        item.update(status="checked", last_update=node.get("last_update"), notices=observations(fields))
    return result
