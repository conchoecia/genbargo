"""Find public literature candidates for one exact GenBank or RefSeq assembly version."""

import argparse
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

from assembly_policy_metadata import observations, project_metadata, sample_metadata
from scholarly_assembly_search import scholarly_search


def version(value):
    if not re.fullmatch(r"GC[AF]_[0-9]{9}\.[1-9][0-9]*", value):
        raise argparse.ArgumentTypeError("expected a versioned accession such as GCA_036417725.1")
    return value


def add_scholarly_options(parser):
    parser.add_argument(
        "--paper-limit",
        type=int,
        choices=range(1, 1001),
        metavar="1..1000",
        default=100,
        help="maximum candidates per scholarly index query (default: 100)",
    )
    parser.add_argument(
        "--context-limit",
        type=int,
        choices=range(0, 101),
        metavar="0..100",
        default=3,
        help="maximum open articles to examine per build (default: 3)",
    )


def exact_records(client, accession):
    search_term = f'"{accession}"[Assembly Accession]'
    hits = client.search_ids(search_term, retmax=100)
    if int(hits["count"]) != len(hits["idlist"]):
        raise ValueError("Incomplete Assembly search")
    summaries = client.summaries(hits["idlist"])
    if set(summaries) != set(hits["idlist"]):
        raise ValueError("Incomplete Assembly summaries")
    return {
        uid: record for uid, record in summaries.items()
        if accession in (record.get("assemblyaccession"), (record.get("synonym") or {}).get("genbank"),
                         (record.get("synonym") or {}).get("refseq"))
    }


def search(client, accession, paper_limit=100, context_limit=3):
    from pilot_publication_links import retrieve_links

    records = {}
    projects = {}
    samples = {}
    for uid, record in exact_records(client, accession).items():
        synonyms = record.get("synonym") or {}
        project_ids = set()
        for field in ("gb_bioprojects", "rs_bioprojects"):
            for project in record.get(field) or []:
                project_uid = str(project["bioprojectid"])
                projects[project_uid] = project["bioprojectaccn"]
                project_ids.add(project_uid)
        sample_id = record.get("biosampleid")
        if sample_id and record.get("biosampleaccn"):
            samples[str(sample_id)] = record["biosampleaccn"]
        records[uid] = {
            "source_url": "https://www.ncbi.nlm.nih.gov/datasets/genome/" + accession + "/",
            "last_update": record.get("lastupdatedate"),
            "genbank_release": record.get("asmreleasedate_genbank"),
            "refseq_release": record.get("asmreleasedate_refseq"),
            "notices": observations([(k, record.get(k, "")) for k in ("assemblydescription", "comment")]),
            "assembly_uid": uid,
            "genbank": synonyms.get("genbank"),
            "refseq": synonyms.get("refseq"),
            "assembly_name": record.get("assemblyname"),
            "species": record.get("speciesname") or record.get("organism"),
            "biosample": record.get("biosampleaccn"),
            "wgs": record.get("wgs"),
            "project_uids": sorted(project_ids),
        }

    errors = {}

    def checked(route, fetch):
        try:
            return fetch()
        except (OSError, ValueError, RuntimeError) as exc:
            errors[route] = str(exc)
            return None

    if not records:
        errors["assembly_identity"] = "No matching exact public assembly version was returned"

    assembly_links = checked("assembly_to_pubmed", lambda: retrieve_links(client, "assembly", records))
    for uid, record in records.items():
        record["linked_pmids"] = assembly_links[uid] if assembly_links is not None else None
    project_links = checked("bioproject_to_pubmed", lambda: retrieve_links(client, "bioproject", projects))
    term = f'"{accession}"[All Fields]'
    pmc = checked("pmc_accession_search", lambda: client.search_ids(term, db="pmc", retmax=20))
    project_records = checked("bioproject_metadata", lambda: project_metadata(client, projects))
    sample_records = checked("biosample_metadata", lambda: sample_metadata(client, samples))
    for route, result in (("bioproject_metadata", project_records), ("biosample_metadata", sample_records)):
        if result and any(row["status"] == "record_unavailable" for row in result):
            errors[route] = "One or more linked records were unavailable"

    literature = scholarly_search(client, accession, paper_limit, context_limit, errors) if records else None
    return {
        "scholarly_literature": literature,
        "accession": accession,
        "matching_assembly_records": [records[uid] for uid in sorted(records)],
        "linked_bioprojects": [
            {
                "project_uid": uid,
                "bioproject": projects[uid],
                "linked_pmids": project_links[uid] if project_links is not None else None,
            }
            for uid in sorted(projects)
        ],
        "bioproject_policy_records": project_records,
        "biosample_policy_records": sample_records,
        "pmc_search": {
            "query": term,
            "url": "https://pmc.ncbi.nlm.nih.gov/search/?" + urlencode({"term": term}),
            "hit_count": int(pmc["count"]),
            "first_pmcids": ["PMC" + uid for uid in pmc["idlist"]],
            "search_warnings": pmc.get("warninglist", {}),
        }
        if pmc is not None
        else None,
        "search_errors": errors,
    }


def main():
    from pilot_publication_links import Client

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_accession", type=version)
    parser.add_argument("--cache", type=Path, help="reuse a local cache to replay the same search")
    add_scholarly_options(parser)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        result = search(Client(args.cache or Path(tmp)), args.public_accession, args.paper_limit, args.context_limit)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return int(bool(result["search_errors"]))


if __name__ == "__main__":
    raise SystemExit(main())
