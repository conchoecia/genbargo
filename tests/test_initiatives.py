import csv
from pathlib import Path

import pandas as pd
import pytest

from genbargo import annotations, initiatives, publications

ACC = "GCA_058972175.1"
ROOT = Path(__file__).resolve().parents[1]


def fact(policy, event, day, **extra):
    return dict(
        policy=policy,
        event=event,
        date=day,
        source="https://example.org/release",
        locator="Producer table row 2",
        **extra,
    )


def record(acc=ACC, **fields):
    return {
        "Assembly Accession": acc,
        "Assembly Release Date": "2020-01-01",
        "Embargo": initiatives.REVIEW,
        "EmbargoBasis": "no_matching_policy",
        "EmbargoPolicy": "Unknown",
        **fields,
    }


@pytest.mark.parametrize(
    "policy,event,day,threshold",
    [
        (initiatives.EARLY, "data_freeze", "2024-08-31", "2026-02-28"),
        (initiatives.HPRC, "data_freeze", "2024-02-29", "2025-03-01"),
        ("GBB", "confirmed_planned_end", "2027-12-21", "2030-12-21"),
    ],
)
def test_policy_clocks_use_the_documented_event(policy, event, day, threshold):
    facts = [fact(policy, event, day)]
    earlier = (pd.Timestamp(threshold) - pd.Timedelta(days=1)).date().isoformat()
    assert initiatives.evaluate(policy, facts, "2014-04-15", earlier).status == initiatives.REVIEW
    assert initiatives.evaluate(policy, facts, "2014-04-15", threshold).lift == threshold
    assert initiatives.evaluate(policy, [], "2014-04-15", threshold).status == initiatives.REVIEW


def test_portal_access_and_partner_data():
    gap = fact(initiatives.GAP, "portal_deposit", "2020-12-31")
    after = initiatives.evaluate(initiatives.GAP, [gap], "2021-01-01", "2022-01-01")
    assert after.status == initiatives.REVIEW and "2021-12-31" in after.reason
    open_vgp = record(EmbargoBasis="policy_clock", Embargo=initiatives.OPEN, EmbargoPolicy="VGP, 2024")
    partner = fact(initiatives.DUCK, "partner_deposit", "2021-01-01")
    assert initiatives.decide(open_vgp, {initiatives.KAKAPO, "B10K", initiatives.DUCK}, [partner], "2022-01-01") is None
    assert "Partner deposit" in initiatives.decide(record(), {initiatives.DUCK}, [partner], "2022-01-01").reason


@pytest.mark.parametrize(
    "policy,event",
    [
        ("GBB", "member_article"),
        ("Squalomix", "first_presentation"),
        ("i5k", "producer_publication"),
        (initiatives.DUCK, "comprehensive_journal"),
        (initiatives.REMOVAL, "verified_removal"),
        (initiatives.CONTROLLED, "associated_study"),
        (initiatives.OMG, "producer_publication"),
        ("Kentucky vertebrate assemblies", "express_assembly_publication"),
        ("Maize genome projects", "first_global_analysis"),
        ("Water buffalo genome projects", "first_global_analysis"),
        (initiatives.CCGP, "completed_reference"),
        (initiatives.CBP, "public_release"),
    ],
)
def test_qualified_evidence_clears_only_its_policy(policy, event):
    facts = [fact(policy, event, "2024-01-02")]
    assert initiatives.evaluate(policy, [], "2023-10-01", "2026-06-01").status == initiatives.REVIEW
    assert initiatives.evaluate(policy, facts, "2023-10-01", "2026-06-01").lift == "2024-01-02"
    assert initiatives.evaluate(policy, facts, "2024-02-12", "2026-06-01").lift == "2024-02-12"
    assert initiatives.evaluate(policy, facts, "2023-10-01", "2024-01-01").status == initiatives.REVIEW
    assert initiatives.decide(record(), {policy, initiatives.EARLY}, facts, "2026-06-01").status == initiatives.REVIEW


def test_archive_notices_name_their_policy_and_its_release():
    assert initiatives.notice_policy(initiatives.CONTROLLED_NOTICE) == initiatives.CONTROLLED
    held = initiatives.decide(record(), {initiatives.CONTROLLED}, [], "2026-12-07")
    assert (held.status, held.basis, held.policy) == (initiatives.REVIEW, "initiative_review", initiatives.CONTROLLED)
    # The pilot caps its reservation at two years after data generation, which precedes public release.
    pilot = record(EmbargoBasis="affiliate_terms", **{"Assembly Release Date": "2023-12-13"})
    waiting = initiatives.decide(pilot, {initiatives.ERGA_PILOT}, [], "2025-12-12")
    assert waiting.status == initiatives.REVIEW and "2025-12-13" in waiting.reason
    cleared = initiatives.decide(pilot, {initiatives.ERGA_PILOT}, [], "2025-12-13")
    assert (cleared.status, cleared.basis, cleared.lift) == (initiatives.OPEN, "initiative_release", "2025-12-13")
    competing = fact(initiatives.ERGA_PILOT, "archive_release", "2021-12-13")
    assert initiatives.decide(pilot, {initiatives.ERGA_PILOT}, [competing], "2025-01-01").status == initiatives.REVIEW
    paper = dict(JournalPublicationDOI="10.1234/paper", JournalPublicationDate="2025-03-01")
    early = initiatives.decide(dict(pilot, **paper), {initiatives.ERGA_PILOT}, [], "2025-04-01")
    assert (early.status, early.lift, early.doi) == (initiatives.OPEN, "2025-03-01", "10.1234/paper")
    # The institutional policy names no embargo. Only a producer paper or the project's own terms settle a build.
    for policy in (initiatives.SANGER, initiatives.AUSARG, initiatives.GAP):
        pending = initiatives.decide(record(), {policy}, [], "2026-12-07")
        assert (pending.status, pending.policy) == (initiatives.REVIEW, policy)
        published = initiatives.decide(record(**paper), {policy}, [], "2026-12-07")
        assert (published.status, published.lift) == (initiatives.OPEN, "2025-03-01")
    historical = initiatives.decide(record(**paper), {initiatives.SANGER}, [], "2025-01-31")
    assert historical.status == initiatives.REVIEW and historical.reason.startswith("Verify the policy version")
    # An open deposit elsewhere in the lineage does not discharge the producers' publication request.
    open_row = record(Embargo=initiatives.OPEN, EmbargoBasis="open_deposition", EmbargoPolicy="Darwin Tree of Life")
    assert initiatives.decide(open_row, {initiatives.GAP}, [], "2026-12-07").status == initiatives.REVIEW


def test_reservation_publication_overlap_and_unknown_source():
    policy = "GBB"
    hold = fact(policy, "active_reservation", "2024-11-01")
    article = fact(policy, "member_article", "2025-01-01")
    generic = record(
        EmbargoBasis="documented_publication",
        Embargo=initiatives.OPEN,
        EmbargoPolicy="Documented producer first presentation",
        JournalPublicationDOI="10.1234/paper",
        JournalPublicationDate="2024-12-01",
    )
    assert initiatives.decide(generic, {policy}, [], "2026-01-01").status == initiatives.REVIEW
    assert initiatives.decide(generic, {policy}, [hold], hold["date"]).status == initiatives.HELD
    assert initiatives.decide(generic, {policy}, [hold], "2026-01-01").status == initiatives.REVIEW
    assert initiatives.decide(generic, {policy}, [hold, article], "2026-01-01").status == initiatives.OPEN
    assert (
        initiatives.decide(generic, {policy}, [article], "2026-01-01", archive_block=True).status == initiatives.REVIEW
    )
    clash = dict(hold, date=article["date"])
    assert initiatives.decide(generic, {policy}, [article, clash], "2026-01-01").status == initiatives.REVIEW
    early = fact(initiatives.EARLY, "flagship", "2025-03-02")
    freeze = fact(initiatives.EARLY, "data_freeze", "2024-03-02")
    assert initiatives.evaluate(initiatives.EARLY, [freeze, early], "2024-01-01", "2026-01-01").lift == "2025-03-02"


def test_exact_bat_condition_and_new_independent_notice():
    row = record(EmbargoBasis="record_notice", **{"Assembly BioSample Description Comment": initiatives.NAMED_NOTICE})
    facts = initiatives.curated()[ACC]
    assert initiatives.decide(row, set(), facts, "2026-09-22").status == initiatives.HELD
    released = initiatives.decide(row, set(), facts, "2026-09-23")
    assert (released.status, released.pmid) == (initiatives.OPEN, "42778608")
    row["Assembly BioSample Description Comment"] += " Other work needs prior permission."
    assert initiatives.decide(row, set(), facts, "2026-12-07") is None
    row["EmbargoBasis"] = "conflicting_records"
    assert initiatives.decide(row, {initiatives.BAT}, facts, "2026-12-07") is None
    unmatched = initiatives.decide(record(), {initiatives.BAT}, [], "2026-12-07")
    assert unmatched.status == initiatives.REVIEW


def test_published_index_and_command_evaluate_the_same_specific_builds():
    snapshot = annotations.snapshot()
    bats = [
        r
        for r in initiatives.read_rows(ROOT / "assembly_specifications/initiative_journal_approvals.tsv")
        if r["Policy"] == initiatives.BAT
    ]
    for r in bats:
        a = r["Assembly Accession"]
        assert snapshot[a]["status"] == initiatives.OPEN and snapshot[a]["lift_date"] == "2026-09-23"
        assert r["PMID"] == snapshot[a]["pmid"] == publications.journal_approvals()[a]["PMID"]
    assert len(bats) == 6
    for r in initiatives.hprc_preprints():
        a = r["Assembly Accession"]
        assert publications.preprint_approvals()[a]["DOI"] == r["DOI"]
        assert snapshot[a]["publication_status"] == "preprint_only"
        assert snapshot[a]["status"] == initiatives.OPEN
    # Test both the durable named paper release and the observation that a removal notice was still present.
    removal = next(a for a, o in snapshot.items() if o["removal_present"] == "1")
    df = pd.DataFrame([record(ACC), record(removal)])
    checked = initiatives.apply_frame(df, pd.Timestamp("2026-12-07"), snapshot)
    assert list(checked["Embargo"]) == [initiatives.OPEN, initiatives.HELD]
    later = initiatives.apply_frame(pd.DataFrame([record(removal)]), pd.Timestamp("2026-12-08"), snapshot)
    assert later.loc[0, "Embargo"] == initiatives.REVIEW


def test_local_events_are_validated_and_version_specific(tmp_path):
    p = tmp_path / "events.tsv"
    rows = [fact(initiatives.DUCK, "comprehensive_journal", "2024-05-06", accession=ACC)]
    with p.open("w") as out:
        w = csv.DictWriter(out, fieldnames=rows[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    evidence = initiatives.read_evidence(p)
    z = pd.DataFrame([record(ACC), record(ACC[:-1] + "2")])
    result = initiatives.apply_frame(z, pd.Timestamp("2026-05-17"), {}, evidence)
    assert list(result["Embargo"]) == [initiatives.OPEN, initiatives.REVIEW]
    p.write_text(p.read_text().replace("comprehensive_journal", "annotation_date"))
    with pytest.raises(ValueError, match="invalid policy event"):
        initiatives.read_evidence(p)
    p.write_text("accession\n")
    with pytest.raises(ValueError, match="missing"):
        initiatives.read_evidence(p)


def test_filter_and_import_a_dated_initiative_clearance(tmp_path):
    import sqlite3

    # The checker is in the scripts directory on the test path.
    import sys
    from datetime import date

    from genbargo import cli

    sys.path.insert(0, str(ROOT / "scripts"))
    import check_requested_assemblies as checker

    input_path = tmp_path / "assemblies.tsv"
    pd.DataFrame(
        [
            {
                "Assembly Accession": ACC,
                "Assembly Release Date": "2026-07-06",
                "Assembly BioSample Description Comment": initiatives.NAMED_NOTICE,
            }
        ]
    ).to_csv(input_path, sep="\t", index=False)
    out = tmp_path / "results"
    args = ["filter", "-t", str(input_path), "-d", str(out), "--no-dashboard", "--as-of", "2026-09-23"]
    cli.main(args)
    report = next(out.glob("*_all_*.tsv"))
    with sqlite3.connect(":memory:") as db:
        db.row_factory = sqlite3.Row
        db.execute(checker.SCHEMA)
        day = date(2026, 9, 23)
        assert checker.import_report(db, report, day) == 1
        saved = checker.previous(db, ACC, day)
        assert checker.clear(saved) and saved["pmid"] == "42778608" and "ST_4.1 row" in saved["locator"]


def test_gbb_and_squalomix_release_and_open_evidence():
    from collections import Counter

    snapshot = annotations.snapshot()
    results = Counter()
    for acc, entry in snapshot.items():
        if entry["initiative_policies"] in {"GBB", "Squalomix"}:
            results[entry["initiative_policies"], entry["status"]] += 1
    assert results == {
        ("GBB", initiatives.OPEN): 6,
        ("GBB", initiatives.REVIEW): 14,
        ("Squalomix", initiatives.OPEN): 16,
        ("Squalomix", initiatives.REVIEW): 5,
    }
    journal = publications.journal_approvals()
    for stem in ("046562875", "046562885"):
        published = f"GCA_{stem}.2"
        assert journal[published]["DOI"] == "10.1038/s41597-026-08876-8"
        for acc in (published, f"GCA_{stem}.1", f"GCF_{stem}.1"):
            assert snapshot[acc]["lift_date"] == "2026-12-04"
            assert (
                initiatives.decide(record(acc), {"GBB"}, initiatives.curated()[acc], "2026-12-03").status
                == initiatives.REVIEW
            )
            if acc != published:
                assert acc not in journal
                assert any(
                    r["published_accession"] == published
                    for r in initiatives.producer_followup()
                    if r["accession"] == acc
                )
    for acc in ("GCA_040207305.1", "GCA_040207315.1"):
        assert acc not in journal and "phased" in snapshot[acc]["locator"]
    assert "3,696" in snapshot["GCA_057930315.1"]["locator"]
    assert journal["GCF_033807715.1"]["DOI"] == "10.1093/dnares/dsae004"
    assert publications.preprint_approvals()["GCA_021869965.2"]["PublicationDate"] == "2025-09-10"
    killifish = "GCF_043380555.1"
    assert snapshot[killifish]["publication_status"] == "preprint_only"
    approval = initiatives.curated()[killifish]
    assert initiatives.evaluate("Squalomix", approval, "2024-01-01", "2026-10-15").status == initiatives.REVIEW
    assert initiatives.evaluate("Squalomix", approval, "2024-01-01", "2026-10-16").lift == "2026-10-16"
    assert initiatives.evaluate("Squalomix", approval, "2026-11-12", "2026-12-07").lift == "2026-11-12"
