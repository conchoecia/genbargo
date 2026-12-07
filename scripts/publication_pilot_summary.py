"""Summarize the sampling arms and optional accession-by-accession pilot adjudications."""

from collections import Counter


def summarize(rows, decisions=None):
    verdicts = {r["accession"]: r for r in decisions or []}
    if decisions is not None and len(verdicts) != len(decisions):
        raise ValueError("Duplicate accession in review ledger")
    out = {}
    seen = set()
    for row in rows:
        group = row["group"]
        counts = out.setdefault(group, Counter())
        counts["builds"] += 1
        counts["uid_resolved"] += bool(row["uid"])
        counts["with_direct_link"] += bool(row["direct"])
        counts["with_project_link"] += bool(row["project_pmids"])
        if row.get("accession_mention_count") not in (None, ""):
            counts["mention_queries"] += 1
            counts["with_accession_mention"] += int(row["accession_mention_count"]) > 0
        counts["with_any_index_or_accession_mention"] += bool(
            row["direct"]
            or row["project_pmids"]
            or int(row.get("accession_mention_count") or 0)
        )
        if int(row["review_sample"]):
            counts["selected_for_review"] += 1
            acc = row["accession"]
            seen.add(acc)
            if decisions is not None:
                entry = verdicts.get(acc, {})
                if (
                    not entry.get("disposition")
                    or entry["disposition"] == "screened_only"
                ):
                    raise ValueError(f"Missing review disposition for {acc}")
                counts["confirmed"] += entry["disposition"].startswith("confirmed_")
    if decisions is not None and any(
        r["disposition"] != "screened_only" and acc not in seen
        for acc, r in verdicts.items()
    ):
        raise ValueError("Review ledger contains decisions outside the review sample")
    return out
