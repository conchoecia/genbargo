"""Scan public Assembly, BioProject ancestry and BioSample records once per distinct source."""

import gzip
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
from xml.etree import ElementTree as ET

from animal_publication_snapshot import Archive, chunks
from assembly_policy_metadata import observations, project_metadata, sample_metadata


class PolicyArchive:
    def __init__(self, cache):
        self.archive = Archive(cache)
        self.projects = cache.parent / "project_records"
        self.projects.mkdir(exist_ok=True)

    def get(self, url, params, xml):
        db = params["db"]
        if db != "bioproject":
            return self.archive.request("efetch", {"db": db, "id": params["id"]}, xml=xml)
        ids = params["id"].split(",")
        if not all(uid.isdecimal() for uid in ids):
            raise ValueError("Invalid BioProject UID")
        paths = {uid: self.projects / (uid + ".xml.gz") for uid in ids}
        missing = [uid for uid in ids if not paths[uid].exists()]
        if missing:
            raw = self.archive.request("efetch", {"db": db, "id": ",".join(missing)}, xml=True)
            root = ET.fromstring(raw)
            if root.tag != "RecordSet" or root.findall(".//ERROR"):
                raise ValueError("Invalid BioProject response")
            for doc in root.findall("DocumentSummary"):
                uid = doc.get("uid")
                if uid not in paths:
                    raise ValueError("Unexpected BioProject UID")
                with NamedTemporaryFile(dir=self.projects, delete=False) as tmp:
                    tmp.write(gzip.compress(ET.tostring(doc), mtime=0))
                    temp = Path(tmp.name)
                temp.replace(paths[uid])
        return (
            b"<RecordSet>"
            + b"".join(gzip.decompress(paths[uid].read_bytes()) for uid in ids if paths[uid].exists())
            + b"</RecordSet>"
        )


def collect(work, inventory, datasets):
    client = PolicyArchive(work / "http")
    api = client.archive
    summaries = defaultdict(set)
    linked = defaultdict(set)
    parents = defaultdict(set)
    samples = defaultdict(set)
    known_projects, known_samples = {}, {}
    sources = {}
    for row in inventory:
        if row["assembly_uid"]:
            summaries[row["assembly_uid"]].add(row["accession"])

    def summary_batch(group):
        result = api.request("esummary", {"db": "assembly", "id": ",".join(group)})["result"]
        if set(result["uids"]) != set(group):
            raise ValueError("Missing Assembly metadata")
        return [result[uid] for uid in group]

    with ThreadPoolExecutor(4) as pool:
        for batch in pool.map(summary_batch, chunks(sorted(summaries), 120)):
            for d in batch:
                uid = d["uid"]
                sources["assembly:" + uid] = dict(
                    status="checked", notices=observations([(k, d.get(k)) for k in ("assemblydescription", "comment")])
                )
                for p in (d.get("gb_bioprojects") or []) + (d.get("rs_bioprojects") or []):
                    project = p["bioprojectaccn"]
                    known_projects[project] = str(p["bioprojectid"])
                    for acc in summaries[uid]:
                        linked[acc].add(project)
                sample = d.get("biosampleaccn")
                if sample:
                    if d.get("biosampleid"):
                        known_samples[sample] = str(d["biosampleid"])
                    for acc in summaries[uid]:
                        samples[acc].add(sample)
    with datasets.open() as src:
        for line in src:
            r = json.loads(line)
            a, acc = r["assembly_info"], r["accession"]
            sources["datasets:" + acc] = dict(
                status="checked", notices=observations([(k, str(a[k])) for k in ("description", "notes") if a.get(k)])
            )
            if a.get("bioproject_accession"):
                linked[acc].add(a["bioproject_accession"])
            for ancestry in a.get("bioproject_lineage", []):
                for project in ancestry.get("bioprojects", []):
                    parents[project["accession"]].update(project.get("parent_accessions", []))
            sample = a.get("biosample") or {}
            if sample.get("accession"):
                samples[acc].add(sample["accession"])

    def resolve(db, accessions, known):
        missing = sorted(accessions - known.keys())
        for group in chunks(missing, 60):
            field = "Project Accession" if db == "bioproject" else "Accession"
            term = " OR ".join(f'"{acc}"[{field}]' for acc in group)
            # Resolve the accession only after comparing the returned record's identifier.
            ids = api.frame(term, db=db)
            if db == "biosample":
                from assembly_policy_metadata import fetch_records

                for subset in chunks(sorted(ids), 100):
                    for uid, doc in fetch_records(client, db, subset).items():
                        if doc.get("accession") in group:
                            known[doc.get("accession")] = uid
            else:
                for uid, record in api.summaries(ids, db).items():
                    if record.get("project_acc") in group:
                        known[record["project_acc"]] = uid

    project_set = set().union(*linked.values())
    todo = list(project_set)
    while todo:
        new = parents[todo.pop()] - project_set
        todo.extend(new)
        project_set.update(new)
    sample_set = set().union(*samples.values())
    resolve("bioproject", project_set, known_projects)
    resolve("biosample", sample_set, known_samples)
    print(f"Checking {len(project_set)} BioProjects and {len(sample_set)} BioSamples", flush=True)

    def scan(mapping, func, name, field, group_size):
        def batch(group):
            result = func(client, dict((mapping[acc], acc) for acc in group))
            return result

        with ThreadPoolExecutor(4) as pool:
            for batch_results in pool.map(batch, chunks(sorted(mapping), group_size)):
                for item in batch_results:
                    key = item[field]
                    if item.get("reason") and item["reason"] not in (
                        "BioProject identity mismatch",
                        "BioSample identity mismatch",
                    ):
                        raise ValueError(f"Source lookup failed for {key}: {item['reason']}")
                    if item["status"] == "checked" or (name + ":" + key) not in sources:
                        sources[name + ":" + key] = item
                    if name == "bioproject":
                        parents[key].update(item.get("parent_projects", []))
        for key in project_set if name == "bioproject" else sample_set:
            sources.setdefault(name + ":" + key, dict(status="record_unavailable", notices=[]))

    scan(known_projects, project_metadata, "bioproject", "bioproject", 240)
    scan(known_samples, sample_metadata, "biosample", "biosample", 65)

    edges = set()
    for uid, accessions in summaries.items():
        edges.update((acc, "assembly", "assembly:" + uid) for acc in accessions)
    for row in inventory:
        acc = row["accession"]
        if "datasets:" + acc in sources:
            edges.add((acc, "assembly", "datasets:" + acc))
        seen = set(linked[acc])
        for key in seen:
            edges.add((acc, "linked_project", "bioproject:" + key))
        todo = list(seen)
        while todo:
            for key in parents[todo.pop()] - seen:
                seen.add(key)
                todo.append(key)
                edges.add((acc, "umbrella_project", "bioproject:" + key))
        for key in samples[acc]:
            edges.add((acc, "biosample", "biosample:" + key))
    used_sources = {e[2] for e in edges}
    if used_sources - sources.keys():
        raise ValueError("Policy source checks missing")
    sources = {key: sources[key] for key in used_sources}
    # Full notices stay in the local cache. Export only source identifiers and field locators.
    output = work / "policy_scan.json"
    tmp = output.with_suffix(".tmp")
    tmp.write_text(json.dumps({"sources": sources, "edges": sorted(edges)}, sort_keys=True))
    tmp.replace(output)
    print(f"{len(sources)} sources, {len(edges)} accession/source/scope links", flush=True)
