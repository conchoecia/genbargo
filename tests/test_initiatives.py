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
    bats = initiatives.read_rows(ROOT / "assembly_specifications/initiative_journal_approvals.tsv")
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
