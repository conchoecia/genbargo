#!/usr/bin/env python
"""
Link genome assemblies to the publications that released them.

Under the VGP data-use policy an assembly is "released from this embargo when
[it is] expressly published". This module finds those publications so the
embargo annotator can lift the embargo on published assemblies.

Curated journal articles, producer preprints and manual records identify exact
assembly versions. The Entrez cache also holds automatic BioProject/PubMed
leads for bibliographic review.

The public entry point used by the embargo pipeline is ``merge_publications``.
The automatic lookup helpers only import Biopython when actually querying, so
this module can be imported (and the manual/cache paths used) in a minimal
environment without Biopython installed.
"""

import csv
import os
import re
import time
from datetime import date
from functools import lru_cache

import pandas as pd

from genbargo import data_path, scope, vgp

# Columns used for both the manual and cache tables.
PUB_COLUMNS = [
    "Assembly Accession",
    "PMID",
    "DOI",
    "Publication",
    "PublicationDate",
    "Source",
    "LastChecked",
]

_EMBARGOED_STATES = ["Embargoed", "Embargo Ambiguous"]


# --------------------------------------------------------------------------- #
# Table I/O
# --------------------------------------------------------------------------- #
def _empty_pub_frame() -> pd.DataFrame:
    return pd.DataFrame(columns=PUB_COLUMNS)


@lru_cache(maxsize=1)
def journal_approvals():
    """Index the shipped journal publications once, preserving accession and version."""
    filenames = ("publication_approvals.tsv", "initiative_journal_approvals.tsv", "animal_journal_approvals.tsv", "eukaryote_journal_approvals.tsv")
    return read_journal_approvals([data_path("assembly_specifications/" + name) for name in filenames])


def read_journal_approvals(paths):
    approvals = {}
    for filename in paths:
        seen = set()
        with open(filename) as source:
            for row in csv.DictReader(source, delimiter="\t"):
                acc = row["Assembly Accession"]
                if not re.fullmatch(r"GC[AF]_\d{9}\.\d+", acc) or acc in seen or not row["DOI"]:
                    raise ValueError(f"Invalid journal approval for {acc!r} in {filename}")
                seen.add(acc)
                date.fromisoformat(row["PublicationDate"])
                if acc in approvals and approvals[acc]["PublicationDate"] <= row["PublicationDate"]:
                    continue
                row["ReviewedSource"] = row["Source"] + " " + row["EvidenceLocator"]
                row["Source"] = "journal approval"
                approvals[acc] = row
    return approvals


@lru_cache(maxsize=1)
def preprint_approvals():
    """Index the earliest verified producer preprint for each exact assembly."""
    approvals = {
        acc: {**vgp.PHASE1_PAPER, "Assembly Accession": acc, "Source": "producer preprint",
              "ReviewedSource": vgp.phase1_evidence(row)}
        for acc, row in vgp.phase1_assemblies().items() if vgp.is_phase1_producer_build(row)
    }
    from itertools import chain

    from genbargo.initiatives import followup_preprints, hprc_preprints

    for row in chain(hprc_preprints(), followup_preprints()):
        acc = row["Assembly Accession"]
        if acc not in approvals or row["PublicationDate"] < approvals[acc]["PublicationDate"]:
            approvals[acc] = dict(row, ReviewedSource=row["Source"] + " " + row["EvidenceLocator"], Source="producer preprint")
    with open(data_path("assembly_specifications/publications_manual.tsv")) as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row["PublicationType"] == "preprint":
                acc = row["Assembly Accession"]
                date.fromisoformat(row["PublicationDate"])
                if acc not in approvals or row["PublicationDate"] < approvals[acc]["PublicationDate"]:
                    approvals[acc] = dict(row, ReviewedSource=row["Source"], Source="producer preprint")
    return approvals


def load_pub_table(path) -> pd.DataFrame:
    """Load a manual or cache publication table, or return an empty frame."""
    if path is None or not os.path.exists(path):
        return _empty_pub_frame()
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    for col in PUB_COLUMNS:
        if col not in df.columns:
            df[col] = ""
    return df[PUB_COLUMNS]


def save_pub_table(df, path):
    """Write a publication table to ``path`` (creating parent dirs)."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    df[PUB_COLUMNS].to_csv(path, sep="\t", index=False)


# --------------------------------------------------------------------------- #
# Automatic lookup via NCBI Entrez
# --------------------------------------------------------------------------- #
def _entrez(email, api_key):
    """Configure and return the Bio.Entrez module (imported lazily)."""
    from Bio import Entrez  # noqa: PLC0415  (optional dependency)

    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key
    return Entrez


def fetch_pmids_for_accession(accession, email, api_key, max_retries=5, delay=1):
    """Return the list of PubMed IDs linked to an assembly accession."""
    Entrez = _entrez(email, api_key)
    for attempt in range(max_retries):
        try:
            with Entrez.esearch(db="assembly", term=f'"{accession}"[Assembly Accession]') as handle:
                record = Entrez.read(handle)
            ids = record.get("IdList", [])
            if not ids:
                return []
            pmids = []
            for assembly_id in ids:
                with Entrez.esummary(
                    db="assembly", id=assembly_id, report="full"
                ) as handle:
                    summary = Entrez.read(handle, validate=False)
                docs = summary["DocumentSummarySet"]["DocumentSummary"]
                for doc in docs:
                    if str(doc.get("AssemblyAccession", "")) != accession:
                        continue
                    pmids.extend([str(p) for p in doc.get("PubMedIds", [])])
            return sorted(set(pmids))
        except Exception as e:  # noqa: BLE001 - retry on any transient error
            if attempt < max_retries - 1:
                time.sleep(delay)
            else:
                print("  ! Entrez lookup failed for {}: {}".format(accession, e))
                return []
    return []


def fetch_pubmed_details(pmids, email, api_key, max_retries=5, delay=1):
    """Return (doi, title, date) for the first PubMed record with a DOI."""
    if not pmids:
        return "", "", ""
    Entrez = _entrez(email, api_key)
    for attempt in range(max_retries):
        try:
            with Entrez.esummary(db="pubmed", id=",".join(pmids)) as handle:
                records = Entrez.read(handle, validate=False)
            best = None
            for rec in records:
                doi = ""
                article_ids = rec.get("ArticleIds", {})
                if isinstance(article_ids, dict):
                    doi = str(article_ids.get("doi", ""))
                else:
                    for aid in article_ids:
                        if aid.get("IdType") == "doi":
                            doi = str(aid.get("Value", ""))
                title = str(rec.get("Title", ""))
                date = str(rec.get("PubDate", "") or rec.get("EPubDate", ""))
                if doi:
                    return doi, title, date
                if best is None:
                    best = ("", title, date)
            return best if best else ("", "", "")
        except Exception as e:  # noqa: BLE001
            if attempt < max_retries - 1:
                time.sleep(delay)
            else:
                print("  ! PubMed lookup failed for {}: {}".format(pmids, e))
                return "", "", ""
    return "", "", ""


def query_accession(accession, email, api_key, today_string):
    """Look up one accession and return a PUB_COLUMNS-shaped dict (row)."""
    pmids = fetch_pmids_for_accession(accession, email, api_key)
    doi, title, date = fetch_pubmed_details(pmids, email, api_key)
    return {
        "Assembly Accession": accession,
        "PMID": ";".join(pmids),
        "DOI": doi,
        "Publication": title,
        "PublicationDate": date,
        "Source": "api",
        "LastChecked": today_string,
    }


# --------------------------------------------------------------------------- #
# Building the combined lookup
# --------------------------------------------------------------------------- #
def _has_publication(row) -> bool:
    return bool(str(row.get("PMID", "")).strip()) or bool(
        str(row.get("DOI", "")).strip()
    )


def build_lookup(candidate_accessions, manual_df, cache_df, email, api_key,
                 query_api=False, today_string=None, delay=0.34):
    """Return ({accession: pub_row}, updated_cache_df).

    Prefer a dated local journal record, then a dated local producer preprint.
    Explicit manual records override these in the returned lookup. The cache
    export retains the type of the bundled record for use by standalone tools.
    """
    candidate_accessions = tuple(dict.fromkeys(candidate_accessions))
    evaluation = pd.Timestamp(today_string) if today_string else pd.Timestamp.today()
    today_string = evaluation.strftime("%Y-%m-%d")
    journals, preprints = journal_approvals(), preprint_approvals()
    cache_map = {}
    to_resolve = dict.fromkeys(candidate_accessions)
    for row in cache_df.to_dict("records"):
        acc = row["Assembly Accession"]
        if row.get("Source") in {"journal approval", "producer preprint"}:
            # Refresh previous local results from the current tables, including withdrawals.
            to_resolve[acc] = None
        else:
            cache_map[acc] = row
    for acc in to_resolve:
        for row in (journals.get(acc), preprints.get(acc)):
            if row and row["PublicationDate"] <= today_string:
                cache_map[acc] = row
                break
    lookup = cache_map.copy()
    if manual_df["Assembly Accession"].str.strip().duplicated().any():
        raise ValueError("Duplicate assembly accession in curated publication table")
    # Manual overrides.
    for _, row in manual_df.iterrows():
        acc = str(row["Assembly Accession"]).strip()
        if acc:
            entry = dict(row)
            entry.setdefault("Source", "manual")
            entry["ReviewedSource"] = entry.get("Source") or "manual"
            entry["Source"] = "manual"
            lookup[acc] = entry

    if query_api:
        def needs_lookup(acc):
            if acc not in lookup:
                return True
            row = lookup[acc]
            if row.get("Source") == "manual" or _has_publication(row):
                return False
            checked = pd.to_datetime(row.get("LastChecked"), errors="coerce")
            return pd.isna(checked) or evaluation - checked >= pd.Timedelta(days=30)

        to_query = [acc for acc in candidate_accessions if needs_lookup(acc)]
        if to_query and not email:
            raise ValueError("An email address is required to query NCBI for unresolved assemblies.")
        print("  Checking {} new or previously negative accession(s).".format(len(to_query)))
        for i, acc in enumerate(to_query, 1):
            entry = query_accession(acc, email, api_key, today_string)
            lookup[acc] = entry
            cache_map[acc] = entry
            if i % 25 == 0:
                print("    ...{}/{}".format(i, len(to_query)))
            time.sleep(delay)

    updated_cache = (
        pd.DataFrame(list(cache_map.values()), columns=PUB_COLUMNS)
        if cache_map else _empty_pub_frame()
    )
    return lookup, updated_cache


# --------------------------------------------------------------------------- #
def attach_citation_claims(df, path):
    """Join the published Chrombase literature audit for bibliographic review only."""
    fields = {"primary_doi": "LiteratureLeadDOI", "primary_pmid": "LiteratureLeadPMID",
              "text_evidence_status": "LiteratureLeadEvidence"}
    claims = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                         usecols=["assembly_accession", *fields])
    claims = claims.set_index("assembly_accession", verify_integrity=True)
    for source, target in fields.items():
        df[target] = df["Assembly Accession"].map(claims[source]).fillna("")
    return df


# Merge into the embargo dataframe (fills the step-5 TODO in the pipeline)
# --------------------------------------------------------------------------- #
def merge_publications(df, manual_path=None, cache_path=None, email=None,
                       api_key=None, query_api=False, today=None, approvals=None):
    """Apply dated, exact-build producer evidence to publication priority.

    For every currently-embargoed row with a known publication, set
    ``Embargo`` to "Not Embargoed", fill the ``EmbargoLift*`` columns, set the
    lift date to the publication date and recompute ``EmbargoDaysUntil``.
    When ``query_api`` is True the cache is refreshed and written back to
    ``cache_path``.
    """
    today = (pd.Timestamp.today() if today is None else pd.Timestamp(today)).normalize()
    today_string = today.strftime("%Y-%m-%d")

    manual_df = load_pub_table(manual_path)
    cache_df = load_pub_table(cache_path)

    # A producer paper can resolve first-publication priority for these policies.
    # The standalone pubs command can retrieve candidates for any assembly.
    phase_presented = df["AssemblyPublicationRole"].eq("consortium_primary") & df["EmbargoPolicy"].str.startswith("VGP,")
    candidates = df.loc[~phase_presented & df["Embargo"].isin(_EMBARGOED_STATES) & (
        df["EmbargoPolicy"].str.startswith("VGP,") | df["EmbargoPolicy"].eq("Sanger 25 Genomes")
    ), "Assembly Accession"]
    candidate_accessions = sorted(set(candidates.astype(str)))

    lookup, updated_cache = build_lookup(
        candidate_accessions, manual_df, cache_df, email, api_key,
        query_api=query_api, today_string=today_string,
    )

    if query_api and cache_path is not None:
        save_pub_table(updated_cache, cache_path)

    reviewed = set(manual_df["Assembly Accession"].str.strip())
    approvals = journal_approvals() if approvals is None else approvals
    for column in ("JournalPublicationDOI", "JournalPublicationDate", "JournalPublicationEvidence"):
        df[column] = ""
    eligible = {"start_date_missing", "initial_deposit_missing", "first_publication", "overlapping_first_publication",
                "legacy_release_unverified", "policy_clock", "missing_annotation_date", "annotation_window_unverified"}
    for index, row in df.iterrows():
        if row["Embargo"] == scope.NOT_ASSESSED:
            continue
        acc = str(row["Assembly Accession"])
        approval = approvals.get(acc)
        if approval and approval["PublicationDate"] <= today_string:
            df.at[index, "JournalPublicationDOI"] = approval["DOI"]
            df.at[index, "JournalPublicationDate"] = approval["PublicationDate"]
            df.at[index, "JournalPublicationEvidence"] = approval["ReviewedSource"]
        else:
            approval = None
        if row.get("EmbargoBasis") == "unavailable_release_date":
            continue
        paper = lookup.get(acc) if acc in reviewed else None
        if paper:
            date = pd.to_datetime(paper["PublicationDate"], format="%Y-%m-%d", errors="coerce")
            if not _has_publication(paper) or pd.isna(date) or date > today:
                paper = None
        if approval and (paper is None or approval["PublicationDate"] < paper["PublicationDate"]):
            paper = approval
        phase_primary = (row.get("AssemblyPublicationRole") == "consortium_primary"
                         and str(row["EmbargoPolicy"]).startswith("VGP,"))
        if phase_primary and (paper is None or row["AssemblyPublicationDate"] < paper["PublicationDate"]):
            paper = dict(vgp.PHASE1_PAPER, Source=row["AssemblyPublicationEvidence"])
        if paper is None:
            continue
        date = pd.Timestamp(paper["PublicationDate"])
        deposited = pd.to_datetime(row.get("Assembly Release Date"), errors="coerce")
        if date > today or pd.isna(deposited) or date < deposited:
            continue
        df.at[index, "AssemblyPublicationDOI"] = paper["DOI"]
        df.at[index, "AssemblyPublicationDate"] = paper["PublicationDate"]
        if paper.get("Source") in {"manual", "journal approval"}:
            df.at[index, "AssemblyPublicationEvidence"] = paper.get("ReviewedSource") or "Reviewed exact assembly publication"
            df.at[index, "AssemblyPublicationRole"] = "producer"
        known_priority = row.get("EmbargoBasis") in eligible and (
            str(row["EmbargoPolicy"]).startswith("VGP,") or row["EmbargoPolicy"] == "Sanger 25 Genomes")
        published_first = approval is not None and row.get("EmbargoBasis") == "no_matching_policy"
        if not (known_priority or published_first):
            continue
        if published_first:
            df.at[index, "EmbargoPolicy"] = "Documented producer first presentation"
            df.at[index, "EmbargoPolicyLink"] = approval["ReviewedSource"].split()[0]
        scheduled = pd.to_datetime(row["EmbargoLiftDate"], errors="coerce")
        if row.get("EmbargoBasis") == "policy_clock" and pd.notna(scheduled) and scheduled <= date:
            continue
        df.at[index, "Embargo"] = "Not Embargoed"
        df.at[index, "EmbargoLiftPublication"] = paper["Publication"]
        df.at[index, "EmbargoLiftPublicationPMID"] = paper["PMID"]
        df.at[index, "EmbargoLiftPublicationDOI"] = paper["DOI"]
        df.at[index, "EmbargoLiftDate"] = paper["PublicationDate"]
        df.at[index, "EmbargoDaysUntil"] = (date - today.normalize()).days
        df.at[index, "EmbargoBasis"] = "documented_publication"
        df.at[index, "EmbargoReason"] = (f"Producer publication documents first presentation by {date.date()}. "
                                          "An earlier producer release may exist.")
    return df
