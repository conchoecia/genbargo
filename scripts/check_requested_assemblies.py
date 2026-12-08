"""Reuse dated Genbargo decisions, then find policy and paper evidence for requested unresolved builds."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
from contextlib import ExitStack, closing
from datetime import date, datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from find_assembly_papers import add_scholarly_options, exact_records, search, version

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genbargo import annotations, scope  # noqa: E402

BUNDLED_INDEX = Path(__file__).resolve().parents[1] / "data/eukaryote_annotations.sqlite.gz"

SCHEMA = """CREATE TABLE IF NOT EXISTS genbargo_decisions (
    accession TEXT, evaluated_on TEXT, status TEXT, basis TEXT, policy TEXT, source TEXT,
    lift_date TEXT, doi TEXT, pmid TEXT, report_sha256 TEXT, origin TEXT, locator TEXT, PRIMARY KEY (accession,evaluated_on,origin)
)"""
POLICY_CHECKS = """CREATE TABLE IF NOT EXISTS genbargo_policy_checks (
    accession TEXT, digest TEXT, first_checked_utc TEXT, last_checked_utc TEXT, evidence TEXT,
    PRIMARY KEY (accession,digest)
)"""
COLUMNS = [
    "Embargo",
    "EmbargoBasis",
    "EmbargoPolicy",
    "EmbargoPolicyLink",
    "EmbargoLiftDate",
    "EmbargoLiftPublicationDOI",
    "EmbargoLiftPublicationPMID",
]


def import_report(db, path, day):
    by_acc = {}
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    with path.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not set(["Assembly Accession", *COLUMNS]) <= set(rows.fieldnames or []):
            raise ValueError(
                "A full dated Genbargo decisions report with EmbargoBasis and publication fields is required"
            )
        for r in rows:
            acc = version(r["Assembly Accession"].strip())
            values = tuple(r[k].strip() for k in COLUMNS)
            reason = (r.get("EmbargoReason") or "").strip()
            if acc in by_acc and by_acc[acc][0] != values:
                values, reason = ("Embargo Ambiguous", "conflicting_records", "", "", "", "", ""), ""
            by_acc[acc] = values, reason
    with db:
        db.executemany(
            """INSERT OR REPLACE INTO genbargo_decisions VALUES (?,?,?,?,?,?,?,?,?,?,'report',?)""",
            ((acc, day.isoformat(), *values, digest.hexdigest(), reason) for acc, (values, reason) in by_acc.items()),
        )
    return len(by_acc)


def previous(db, acc, day):
    row = db.execute(
        "SELECT * FROM genbargo_decisions WHERE accession=? AND evaluated_on<=? ORDER BY evaluated_on DESC, (origin='review') DESC LIMIT 1",
        (acc, day.isoformat()),
    ).fetchone()
    return dict(row) if row else None


def clear(row):
    if (
        not row
        or row["status"] != "Not Embargoed"
        or not row["policy"]
        or not row["source"].startswith(("https://", "http://"))
    ):
        return False
    try:
        lift = date.fromisoformat(row["lift_date"])
        if lift > date.fromisoformat(row["evaluated_on"]):
            return False
    except ValueError:
        return False
    if row["basis"] == "documented_publication":
        return bool(re.fullmatch(r"10\.\d{4,9}/\S+", row["doi"], re.I) or re.fullmatch(r"[1-9][0-9]*", row["pmid"]))
    if row["basis"] == "initiative_release":
        return bool(row["locator"]) and row["origin"] in {"review", "public_snapshot", "report"}
    if row["basis"] == "explicit_release":
        return row["origin"] in {"review", "public_snapshot"} and bool(row["locator"])
    return row["basis"] in {"policy_clock", "open_deposition"}


def record_review(db, args):
    """Record a scoped determination made by the reviewer after examining the underlying records."""
    if not args.source.startswith(("http://", "https://")) or not args.locator.strip() or not args.policy.strip():
        raise ValueError("Provide a public source URL, the applicable policy, and a nonempty evidence locator")
    status, basis = {
        "released": ("Not Embargoed", "explicit_release"),
        "held": ("Embargoed", "record_notice"),
        "unresolved": ("Embargo Ambiguous", "unresolved"),
    }[args.outcome]
    if args.outcome == "released" and (not args.lifted_on or args.lifted_on > args.evaluated_on):
        raise ValueError("An explicit release needs an effective date on or before the evaluation")
    if args.lifted_on and args.outcome != "released":
        raise ValueError("Use a lift date only for a verified release")
    with db:
        db.execute(
            """INSERT OR REPLACE INTO genbargo_decisions VALUES (?,?,?,?,?,?,?,'','','','review',?)""",
            (
                args.accession,
                args.evaluated_on.isoformat(),
                status,
                basis,
                args.policy,
                args.source,
                args.lifted_on.isoformat() if args.lifted_on else "",
                args.locator,
            ),
        )


def store_policy_check(db, acc, packet):
    # The packet contains public field matches with scope and URL, not complete archive records.
    fields = ("assembly_uid", "source_url", "last_update", "notices")
    evidence = {
        "assemblies": [{k: r[k] for k in fields} for r in packet["matching_assembly_records"]],
        "bioprojects": packet["bioproject_policy_records"],
        "biosamples": packet["biosample_policy_records"],
        "errors": {
            k: v
            for k, v in packet["search_errors"].items()
            if k in ("assembly_identity", "bioproject_metadata", "biosample_metadata")
        },
    }
    data = json.dumps(evidence, sort_keys=True)
    digest = hashlib.sha256(data.encode()).hexdigest()
    stamp = datetime.now(timezone.utc).isoformat()
    with db:
        db.execute(
            """INSERT INTO genbargo_policy_checks VALUES (?,?,?,?,?) ON CONFLICT(accession,digest)
                      DO UPDATE SET last_checked_utc=excluded.last_checked_utc""",
            (acc, digest, stamp, stamp, data),
        )


def read_targets(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        first = next((row for row in rows if any(cell.strip() for cell in row)), [])
        if not first:
            return {}
        if "Assembly Accession" in first:
            column = first.index("Assembly Accession")
            accessions = {}
        else:
            if len(first) != 1:
                raise ValueError("Use a single accession column or a TSV with an Assembly Accession header")
            column = 0
            acc = version(first[0].strip())
            accessions = {acc: scope.membership(acc)}
        for row in rows:
            if row and any(cell.strip() for cell in row):
                if len(row) <= column:
                    raise ValueError("Requested build row is missing the accession column")
                acc = version(row[column].strip())
                status = scope.membership(acc, dict(zip(first, row)) if "Assembly Accession" in first else None)
                prior = accessions.get(acc, scope.UNKNOWN)
                if status != scope.UNKNOWN and prior not in (scope.UNKNOWN, status):
                    raise ValueError(f"Conflicting scope metadata for {acc}")
                accessions[acc] = prior if status == scope.UNKNOWN else status
        return accessions


def open_index(path, tmp, stack):
    if path.suffix == ".gz":
        target = tmp / "index.sqlite"
        with gzip.open(path, "rb") as src, target.open("wb") as out:
            shutil.copyfileobj(src, out)
        path = target
    return stack.enter_context(closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)))


def live_membership(client, acc):
    records = exact_records(client, acc)
    if not records:
        return scope.UNKNOWN
    if all(record.get("assemblystatus") in {"Contig", "Scaffold"} for record in records.values()):
        return scope.OUTSIDE
    pending = {uid for uid, rec in records.items() if rec.get("assemblystatus") not in {"Contig", "Scaffold"}}
    uid_terms = " OR ".join(f"{int(uid)}[UID]" for uid in sorted(pending))

    def matching(cohort):
        result = client.search_ids(f"({uid_terms}) AND ({cohort})", retmax=len(pending))
        found = set(result["idlist"])
        if int(result["count"]) != len(found) or not found <= pending:
            raise ValueError("Incomplete or inconsistent scope query")
        if any(result.get("errorlist", {}).values()):
            raise ValueError("NCBI could not interpret the scope query")
        return found

    if matching(scope.ENTREZ_SCOPE):
        return scope.IN_SCOPE
    excluded = matching("txid2[Organism:exp] OR txid2157[Organism:exp] OR txid10239[Organism:exp]")
    return scope.OUTSIDE if excluded == pending else scope.UNKNOWN


def snapshot_decision(index, acc, day):
    row = index.execute(
        """SELECT accession,evaluated_on,status,basis,policy,source,lift_date,doi,pmid,locator,
           publication_status,policy_sources_checked,policy_sources_unavailable,notice_sources
           FROM routine_annotations WHERE accession=? AND evaluated_on<=?""", (acc, day.isoformat())
    ).fetchone()
    return dict(row, origin="public_snapshot") if row else None


def choose_decision(local, public):
    if not local:
        return public
    if not public or local["evaluated_on"] > public["evaluated_on"]:
        return local
    if local["evaluated_on"] == public["evaluated_on"]:
        if local["origin"] == "review" or not clear(local):
            return local
        return local if clear(public) else public
    # Keep an explicit private hold until a reviewer resolves it.
    if local["origin"] == "review" and not clear(local):
        return local
    return public


def run(db, accessions, args, target_scope=None):
    failed = False
    with TemporaryDirectory() as work, ExitStack() as stack:
        tmp = Path(work)
        client = None
        index = None
        has_annotations = False

        def evidence_db():
            nonlocal index, has_annotations
            if index is None:
                index = open_index(args.evidence_index, tmp, stack)
                index.row_factory = sqlite3.Row
                has_annotations = index.execute(
                    "SELECT 1 FROM sqlite_master WHERE type='table' AND name='routine_annotations'"
                ).fetchone() is not None
            return index

        def http_client():
            nonlocal client
            if client is None:
                from pilot_publication_links import Client

                client = Client(args.cache or tmp / "http_cache")
            return client

        for acc in dict.fromkeys(accessions):
            membership = (target_scope or {}).get(acc) or scope.membership(acc)
            packet = {
                "accession": acc,
                "intended_use": "third-party genome-wide publication using the assembly",
                "as_of": args.as_of.isoformat(),
            }
            if membership == scope.UNKNOWN and not args.offline:
                try:
                    membership = live_membership(http_client(), acc)
                except (OSError, ValueError, RuntimeError, KeyError) as exc:
                    packet["error"] = str(exc)
                    failed = True
            packet["scope"] = membership
            if membership != scope.IN_SCOPE:
                packet.update(action="not_assessed", reason=scope.REASONS[membership])
                print(json.dumps(packet, ensure_ascii=False), flush=True)
                continue
            public = None
            if args.evidence_index == BUNDLED_INDEX:
                row = annotations.snapshot().get(acc)
                if row and row["evaluated_on"] <= args.as_of.isoformat():
                    public = dict(row, origin="public_snapshot")
                    public.pop("resolved_comment_digest", None)
                    for field in ("policy_sources_checked", "policy_sources_unavailable", "notice_sources"):
                        public[field] = int(public[field])
            elif args.evidence_index:
                evidence_db()
                if has_annotations:
                    public = snapshot_decision(index, acc, args.as_of)
            decision = choose_decision(previous(db, acc, args.as_of), public)
            packet["last_evaluation"] = decision
            if clear(decision) and not args.recheck:
                packet["action"] = "reused_clearance"
            else:
                if args.evidence_index:
                    packet["known_producer_papers"] = [
                        dict(zip(("doi", "pmid", "relationship", "date", "locator"), r))
                        for r in evidence_db().execute(
                            """SELECT DISTINCT p.doi,p.pmid,a.relationship,a.approval_date,a.locator
                        FROM assembly_papers a JOIN papers p USING(paper_id) WHERE a.accession=?
                        AND a.relationship IN ('producer_journal','producer_preprint') AND p.retracted=0
                        AND a.approval_date<=? ORDER BY a.approval_date,a.paper_id,a.locator""",
                            (acc, args.as_of.isoformat()),
                        )
                    ]
                packet["action"] = "needs_search"
                if not args.offline:
                    try:
                        packet["public_evidence"] = search(http_client(), acc, args.paper_limit, args.context_limit)
                        store_policy_check(db, acc, packet["public_evidence"])
                        if packet["public_evidence"]["search_errors"]:
                            packet["action"] = "partial_search"
                            failed = True
                        else:
                            packet["action"] = "needs_review"
                    except (OSError, ValueError, RuntimeError) as exc:
                        packet.update(action="search_failed", error=str(exc))
                        failed = True
            print(json.dumps(packet, ensure_ascii=False), flush=True)
    return int(failed)


def default_registry():
    state = os.environ.get("XDG_STATE_HOME")
    return (Path(state) if state else Path.home() / ".local" / "state") / "genbargo" / "decisions.sqlite"


def open_registry(path):
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_RDWR, 0o600)
    except FileExistsError:
        pass
    else:
        os.close(fd)
    return sqlite3.connect(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "--registry",
        type=Path,
        default=default_registry(),
        help="private local decisions database (default: user state directory)",
    )
    tasks = parser.add_subparsers(dest="task", required=True)
    load = tasks.add_parser(
        "import-report", parents=[common], help="store the evaluated decisions from a full Genbargo report"
    )
    load.add_argument("report", type=Path)
    load.add_argument(
        "--evaluated-on", type=date.fromisoformat, required=True, help="as-of date used to generate this report"
    )
    review = tasks.add_parser(
        "record-review",
        parents=[common],
        help="record a reviewed public release, hold, or unresolved policy for one build",
    )
    review.add_argument("accession", type=version)
    review.add_argument("outcome", choices=("released", "held", "unresolved"))
    review.add_argument("--evaluated-on", type=date.fromisoformat, required=True)
    review.add_argument("--lifted-on", type=date.fromisoformat, help="effective date of a verified explicit release")
    review.add_argument("--policy", required=True)
    review.add_argument("--source", required=True, help="public source URL")
    review.add_argument("--locator", required=True, help="field or section and how it applies to this build and use")
    check = tasks.add_parser("check", parents=[common], help="check requested exact builds only")
    check.add_argument("accessions", type=version, nargs="*")
    check.add_argument("--targets", type=Path, help="local accession list or assembly TSV")
    check.add_argument("--as-of", type=date.fromisoformat, default=date.today())
    bundled_index = Path(__file__).resolve().parents[1] / "data" / "animal_publications.sqlite.gz"
    current_index = BUNDLED_INDEX
    if current_index.is_file():
        bundled_index = current_index
    check.add_argument(
        "--evidence-index",
        type=Path,
        default=bundled_index if bundled_index.is_file() else None,
        help="local evidence database (.sqlite or .sqlite.gz); defaults to the bundled eukaryote index when available",
    )
    check.add_argument(
        "--offline", action="store_true", help="return known decisions and unresolved builds without querying NCBI"
    )
    check.add_argument("--recheck", action="store_true", help="include previously cleared builds in the search")
    check.add_argument("--cache", type=Path, help="local HTTP cache for resuming or replaying the same search")
    add_scholarly_options(check)
    args = parser.parse_args()
    if args.task == "check":
        target_scope = read_targets(args.targets) if args.targets else {}
        accessions = args.accessions + list(target_scope)
        if not accessions:
            parser.error("Supply at least one versioned accession or a nonempty --targets file")
    with closing(open_registry(args.registry)) as db:
        db.row_factory = sqlite3.Row
        db.execute(SCHEMA)
        db.execute(POLICY_CHECKS)
        if args.task == "import-report":
            print(f"Imported {import_report(db, args.report, args.evaluated_on)} exact-version decisions.")
            return 0
        if args.task == "record-review":
            record_review(db, args)
            return 0
        return run(db, accessions, args, target_scope)


if __name__ == "__main__":
    sys.exit(main())
