"""Sample public assembly records and measure retrieval of candidate describing papers.

Run with Python 3.9+ and requests. The cohort is a one-column or wider TSV with
"Assembly Accession". Supply the Chrombase assembly_claims.tsv, Genbargo's
publication_approvals.tsv, and a writable output directory. Reuse that directory
to replay the cached responses. For example:

    python scripts/pilot_publication_links.py --cohort assemblies.tsv \
        --claims assembly_claims.tsv --approvals publication_approvals.tsv \
        --out pilot --review-packets

Pass --sample-manifest to repeat the same accessions against fresh data. Pass
--review-ledger to tally independently checked dispositions. Summary hits are
candidate links. No approval or embargo decision is made by this experiment.
"""

import argparse
import csv
import hashlib
import json
import random
import time
from collections import defaultdict
from pathlib import Path

import requests
from publication_pilot_summary import summarize

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EXACT = {"ANNOUNCEMENT_TEXT_EXACT_DIRECT", "ANNOUNCEMENT_TEXT_EXACT_IDENTITY"}
PROXIES = {"paired_accession", "assembly_name", "accession", "wgs_project"}
TAXA = {"plant": 33090, "fungus": 4751, "bacterium": 2}


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save_table(path, rows, fields):
    with path.open("w") as stream:
        writer = csv.DictWriter(
            stream,
            delimiter="\t",
            fieldnames=fields,
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def sample(rows, n, seed):
    return random.Random(seed).sample(sorted(rows), min(n, len(rows)))


def chunks(items, size):
    for start in range(0, len(items), size):
        yield items[start : start + size]


def api_error(data):
    if isinstance(data, dict):
        return data.get("error") or data.get("ERROR") or data.get("esearchresult", {}).get("error")
    return None


class Client:
    def __init__(self, output):
        self.cache = output / "http"
        self.cache.mkdir(parents=True, exist_ok=True)
        self.log = output / "requests.tsv"
        self.session = requests.Session()

    def get(self, url, params, xml=False):
        key = json.dumps([url, params], sort_keys=True)
        file = self.cache / (hashlib.sha256(key.encode()).hexdigest() + ".json")
        if file.exists():
            cached = json.loads(file.read_text())
            if not api_error(cached):
                return cached
        started = time.monotonic()
        for attempt in range(5):
            time.sleep(0.36 if attempt == 0 else 2**attempt)
            try:
                response = self.session.get(url, params=params, timeout=35)
                response.raise_for_status()
                data = response.text if xml else response.json()
                error = api_error(data)
                if error:
                    raise ValueError(str(error)[:200])
                break
            except (requests.RequestException, ValueError):
                if attempt == 4:
                    raise
        pending = file.with_suffix(".tmp")
        pending.write_text(json.dumps(data))
        pending.replace(file)
        with self.log.open("a") as log:
            print(
                url.split("/")[-1],
                round(time.monotonic() - started, 3),
                attempt + 1,
                file.stem,
                sep="\t",
                file=log,
            )
        return data

    def entrez(self, service, **params):
        return self.get(
            EUTILS + service + ".fcgi",
            {"db": "assembly", "retmode": "json", "tool": "genbargo_publication_pilot", **params},
        )

    def search_ids(self, query, **params):
        result = self.entrez("esearch", term=query, **params)["esearchresult"]
        if result.get("errorlist", {}).get("fieldsnotfound"):
            raise ValueError(result["errorlist"])
        return result

    def summaries(self, ids):
        all_docs = {}
        for group in chunks(sorted(set(ids)), 40):
            result = self.entrez("esummary", id=",".join(group), report="full")[
                "result"
            ]
            all_docs.update((uid, result[uid]) for uid in result["uids"])
        return all_docs


def cohort_design(cohort, claims, approvals, seed):
    groups = defaultdict(list)
    for acc in sorted(cohort):
        claim = claims.get(acc, {})
        if acc in approvals:
            groups["journal_control"].append(acc)
        elif (
            claim.get("text_evidence_status") in EXACT
            and claim.get("identifier_type") in PROXIES
        ):
            groups["strong"].append(acc)
        elif not claim:
            groups["no_lead"].append(acc)
    chosen = {
        "strong": groups["strong"],
        "no_lead": sample(groups["no_lead"], 100, seed + "no_lead"),
        "journal_control": sample(
            groups["journal_control"], 12, seed + "journal_control"
        ),
    }
    review = set(sample(chosen["no_lead"], 18, seed + "review_no_lead"))
    for typ in sorted(PROXIES):
        eligible = [a for a in chosen["strong"] if claims[a]["identifier_type"] == typ]
        review.update(sample(eligible, 5, seed + "review_" + typ))
    return {
        acc: {"accession": acc, "group": group, "review_sample": int(acc in review)}
        for group, accessions in chosen.items()
        for acc in accessions
    }


def accession_index(client, accessions):
    index = {}
    for group in chunks(sorted(accessions), 30):
        term = " OR ".join(f'"{acc}"[Assembly Accession]' for acc in group)
        result = client.search_ids(term, retmax=150)
        if int(result["count"]) > len(result["idlist"]):
            raise ValueError("Truncated assembly ID results")
        for uid, doc in client.summaries(result["idlist"]).items():
            aliases = doc.get("synonym", {})
            for acc in {
                doc.get("assemblyaccession"),
                aliases.get("genbank"),
                aliases.get("refseq"),
            } & set(group):
                if acc in index and index[acc][0] != uid:
                    raise ValueError(f"Multiple Entrez records for {acc}")
                index[acc] = (uid, doc)
    return index


def external_design(client, cohort, seed):
    rows, index, frames = {}, {}, {}
    for group, taxon in TAXA.items():
        term = f"txid{taxon}[Organism:exp] AND latest[filter]"
        n = int(client.search_ids(term, retmax=0)["count"])
        frames[group] = n
        rng = random.Random(seed + group)
        offsets = rng.sample(range(n), min(n, 100))
        selected = []
        for batch in chunks(offsets, 20):
            uids = []
            for offset in batch:
                result = client.search_ids(term, retstart=offset, retmax=1)
                uids.extend(result["idlist"])
            docs = client.summaries(uids)
            for uid in uids:
                doc = docs[uid]
                aliases = doc.get("synonym", {})
                acc = aliases.get("genbank") or doc["assemblyaccession"]
                if {
                    acc,
                    aliases.get("refseq"),
                    doc["assemblyaccession"],
                } & cohort or acc in rows:
                    continue
                selected.append(acc)
                rows[acc] = {"accession": acc, "group": group, "review_sample": 0}
                index[acc] = (uid, doc)
                if len(selected) == 20:
                    break
            if len(selected) == 20:
                break
        if len(selected) != 20:
            raise ValueError(f"Insufficient external sample for {group}")
        for acc in sample(selected, 8, seed + "review_" + group):
            rows[acc]["review_sample"] = 1
    return rows, index, frames


def retrieve_links(client, database, uids):
    links = {}
    for group in chunks(sorted(set(uids)), 40):
        result = client.get(
            EUTILS + "elink.fcgi",
            {
                "dbfrom": database,
                "db": "pubmed",
                "id": group,
                "retmode": "json",
                "tool": "genbargo_publication_pilot",
            },
        )
        for row in result["linksets"]:
            (uid,) = row["ids"]
            if "error" in row:
                raise ValueError(row["error"])
            links[uid] = sorted(
                {
                    pmid
                    for edge in row.get("linksetdbs", [])
                    if edge["linkname"] == database + "_pubmed"
                    for pmid in edge["links"]
                }
            )
        if not set(group) <= links.keys():
            raise ValueError("Missing per-assembly ELink responses")
    return links


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("cohort", "claims", "approvals", "out"):
        parser.add_argument("--" + flag, required=True, type=Path)
    parser.add_argument(
        "--sample-manifest",
        type=Path,
        help="Replay a frozen TSV with accession, group and review_sample columns",
    )
    parser.add_argument(
        "--review-ledger",
        type=Path,
        help="Optional TSV of reviewed outcomes keyed by accession",
    )
    parser.add_argument("--seed", default="genbargo-2026-12-07")
    parser.add_argument(
        "--review-packets",
        action="store_true",
        help="Fetch article metadata and contexts for the selected discovery sample",
    )
    args = parser.parse_args()
    client = Client(args.out)
    cohort = {r["Assembly Accession"] for r in read_table(args.cohort)}
    claims = {r["assembly_accession"]: r for r in read_table(args.claims)}
    approvals = {r["Assembly Accession"]: r for r in read_table(args.approvals)}
    if args.sample_manifest:
        manifest = read_table(args.sample_manifest)
        rows = {
            r["accession"]: {
                "accession": r["accession"],
                "group": r["group"],
                "review_sample": int(r["review_sample"]),
            }
            for r in manifest
        }
        if len(rows) != len(manifest):
            raise ValueError("Duplicate accessions in manifest")
        index = accession_index(client, rows)
        frames = {}
    else:
        rows = cohort_design(cohort, claims, approvals, args.seed)
        index = accession_index(client, rows)
        external, ext_index, frames = external_design(client, cohort, args.seed)
        rows.update(external)
        index.update(ext_index)
    links = retrieve_links(client, "assembly", [uid for uid, _ in index.values()])
    projects = {acc: doc.get("gb_bioprojects") or [] for acc, (_, doc) in index.items()}
    project_links = retrieve_links(
        client,
        "bioproject",
        [str(p["bioprojectid"]) for group in projects.values() for p in group],
    )
    for acc, row in rows.items():
        uid, doc = index.get(acc, ("", {}))
        claim = claims.get(acc, {})
        pair = doc.get("synonym", {})
        project_rows = projects.get(acc, [])
        linked_pmids = {
            p
            for project in project_rows
            for p in project_links[str(project["bioprojectid"])]
        }
        row.update(
            bioproject="|".join(p["bioprojectaccn"] for p in project_rows),
            project_pmids="|".join(sorted(linked_pmids)),
            uid=uid,
            organism=doc.get("speciesname", "") or claim.get("organism_name", ""),
            name=doc.get("assemblyname", ""),
            genbank=pair.get("genbank", ""),
            refseq=pair.get("refseq", ""),
            similarity=pair.get("similarity", ""),
            wgs=doc.get("wgs", ""),
            released=doc.get("seqreleasedate", ""),
            proxy=claim.get("identifier_type", ""),
            value=claim.get("identifier_value", ""),
            old_doi=claim.get("primary_doi", ""),
            old_pmid=claim.get("primary_pmid", ""),
            journal_pmid=approvals.get(acc, {}).get("PMID", ""),
            direct="|".join(links.get(uid, [])),
        )
    fields = list(next(iter(rows.values())))
    save_table(args.out / "assemblies.tsv", rows.values(), fields)
    print(
        "Sample",
        {
            g: sum(r["group"] == g for r in rows.values())
            for g in sorted({r["group"] for r in rows.values()})
        },
        "external frames",
        frames,
        flush=True,
    )
    # Search exact accession mentions on the discovery arms, retaining the first five leads per build.
    mentions = []
    for acc, row in rows.items():
        if row["group"] in {"strong", "journal_control"}:
            continue
        queries = {"accession": '"' + acc + '"'}
        if row["review_sample"] and row["bioproject"]:
            queries["project"] = " OR ".join(
                '"' + p + '"' for p in row["bioproject"].split("|")
            )
        for route, query in queries.items():
            found = client.get(
                EUTILS + "esearch.fcgi",
                {
                    "db": "pmc",
                    "term": query,
                    "retmode": "json",
                    "retmax": 5,
                    "tool": "genbargo_publication_pilot",
                },
            )["esearchresult"]
            row[route + "_mention_count"] = int(found["count"])
            for pmc in found["idlist"]:
                mentions.append(
                    {"accession": acc, "route": route, "pmcid": "PMC" + pmc}
                )
    save_table(
        args.out / "assemblies.tsv",
        rows.values(),
        fields + ["accession_mention_count", "project_mention_count"],
    )
    save_table(args.out / "mentions.tsv", mentions, ["accession", "route", "pmcid"])
    summary = summarize(
        rows.values(), read_table(args.review_ledger) if args.review_ledger else None
    )
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2))
    (args.out / "frames.json").write_text(json.dumps(frames, indent=2))
    if args.review_packets:
        from publication_pilot_review import review_packets

        review_packets(client, args.out)
    print(
        f"{len(rows)} builds, {len(index)} exact or explicitly paired UID matches, {len(mentions)} mention rows."
    )


if __name__ == "__main__":
    main()
