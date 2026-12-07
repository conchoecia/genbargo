"""Apply dated public review evidence to exact versions in a routine filter run."""

import csv
import gzip
import hashlib
from functools import lru_cache

import pandas as pd

from genbargo import data_path


def notice_digest(value):
    return hashlib.sha256(" ".join(str(value).split()).encode()).hexdigest()


@lru_cache(maxsize=1)
def snapshot():
    path = data_path("assembly_specifications/eukaryote_annotations.tsv.gz")
    with gzip.open(path, "rt", encoding="utf8", newline="") as stream:
        return {r["accession"]: r for r in csv.DictReader(stream, delimiter="\t")}


def apply_snapshot(df, today):
    day = today.strftime("%Y-%m-%d")
    records = snapshot()
    for col in ("ArchivePolicySource", "ArchivePublicationStatus", "ArchiveEvaluationDate"):
        df[col] = ""
    for i, r in df.iterrows():
        obs = records.get(r["Assembly Accession"])
        if not obs or day < obs["evaluated_on"] or r["Embargo"] == "Not assessed":
            continue
        df.at[i, "ArchivePolicySource"] = obs["source"]
        df.at[i, "ArchivePublicationStatus"] = obs["publication_status"]
        df.at[i, "ArchiveEvaluationDate"] = obs["evaluated_on"]
        if r["EmbargoBasis"] in {"unavailable_release_date", "conflicting_records"}:
            continue
        if obs["basis"] in {"archive_notice_review", "policy_source_unavailable", "case_specific_policy"}:
            if r["Embargo"] not in ("Not Embargoed", "Embargo Ambiguous"):
                continue
            # A later exact producer paper warrants a new assessment of an older notice.
            # A paper cannot settle an unknown record-specific use condition by itself.
            if r["EmbargoBasis"] not in {
                "no_matching_policy",
                "affiliate_terms",
                "open_deposition",
                "documented_publication",
                "policy_clock",
            }:
                continue
            df.at[i, "Embargo"] = "Embargo Ambiguous"
            df.at[i, "EmbargoDaysUntil"] = pd.NA
            for col in (
                "EmbargoLiftDate",
                "EmbargoLiftPublication",
                "EmbargoLiftPublicationPMID",
                "EmbargoLiftPublicationDOI",
            ):
                df.at[i, col] = ""
        elif obs["basis"] == "genbank_notice_window" and r["EmbargoBasis"] in {
            "no_matching_policy",
            "affiliate_terms",
            "record_notice",
            "start_date_missing",
            "first_publication",
            "policy_clock",
        }:
            if r["EmbargoBasis"] == "record_notice" and notice_digest(
                r.get("Assembly BioSample Description Comment", "")
            ) != obs.get("resolved_comment_digest"):
                continue
            if day >= obs["lift_date"]:
                continue
            df.at[i, "Embargo"] = "Embargoed"
            df.at[i, "EmbargoLiftDate"] = obs["lift_date"]
            df.at[i, "EmbargoDaysUntil"] = (pd.Timestamp(obs["lift_date"]) - today).days
        elif obs["basis"] == "explicit_release" and r["EmbargoBasis"] in {
            "no_matching_policy",
            "affiliate_terms",
            "record_notice",
            "first_publication",
            "legacy_release_unverified",
        }:
            if r["EmbargoBasis"] == "record_notice" and notice_digest(
                r.get("Assembly BioSample Description Comment", "")
            ) != obs.get("resolved_comment_digest"):
                continue
            df.at[i, "Embargo"] = "Not Embargoed"
            df.at[i, "EmbargoLiftDate"] = obs["lift_date"]
            df.at[i, "EmbargoDaysUntil"] = (pd.Timestamp(obs["lift_date"]) - today).days
            df.at[i, "EmbargoLiftPublicationDOI"] = obs["doi"]
            df.at[i, "EmbargoLiftPublicationPMID"] = obs["pmid"]
        elif obs["basis"] == "open_deposition" and r["EmbargoBasis"] in {
            "no_matching_policy",
            "affiliate_terms",
            "open_deposition",
            "documented_publication",
        }:
            if r["EmbargoBasis"] in {"open_deposition", "documented_publication"} and (
                not obs["locator"].startswith(("Direct BioProject", "Immediate parent BioProject"))
                or pd.notna(r.get("DeclaredPolicy"))
                and r.get("DeclaredPolicy") != ""
            ):
                continue
            df.at[i, "Embargo"] = "Not Embargoed"
            df.at[i, "EmbargoLiftDate"] = obs["lift_date"]
            df.at[i, "EmbargoDaysUntil"] = (pd.Timestamp(obs["lift_date"]) - today).days
            for col in ("EmbargoLiftPublication", "EmbargoLiftPublicationPMID", "EmbargoLiftPublicationDOI"):
                df.at[i, col] = ""
        else:
            continue
        for col, field in (
            ("EmbargoPolicy", "policy"),
            ("EmbargoPolicyLink", "source"),
            ("EmbargoReason", "locator"),
            ("EmbargoBasis", "basis"),
        ):
            df.at[i, col] = obs[field]
    return df
