"""
Tests for the embargo-date logic.

The annotator's notion of "today" is pinned via ``embargo.set_now`` so these
tests are deterministic regardless of when they run.
"""

import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.realpath(__file__))))

from genbargo import embargo, publications  # noqa: E402


def make_df(rows):
    """Build a minimal input dataframe from a list of row dicts."""
    base = {
        "Assembly Accession": "GCA_000000000.1",
        "Assembly Submitter": "Vertebrate Genomes Project",
        "Assembly Release Date": pd.Timestamp("2020-01-01"),
        "Annotation Release Date": pd.NaT,
        "Assembly BioSample Description Comment": "",
        "Lineage": ";2759;7742;",
        "Assembly Level": "Chromosome",
    }
    records = []
    for r in rows:
        rec = dict(base)
        rec.update(r)
        records.append(rec)
    return pd.DataFrame(records)


@pytest.fixture(autouse=True)
def _reset_now():
    yield
    embargo.set_now(None)


def annotate(df, today, conservative=False):
    embargo.set_now(today)
    return embargo.annotate_embargo_status(df.reset_index(drop=True),
                                           conservative=conservative)


def test_vgp_pre2024_unannotated_still_embargoed():
    df = make_df([{"Assembly Release Date": pd.Timestamp("2020-01-01")}])
    out = annotate(df, today="2021-01-01")
    assert out.loc[0, "Embargo"] == "Embargoed"
    assert out.loc[0, "EmbargoLiftDate"] == ""


def test_legacy_two_year_target_is_not_an_observed_release():
    out = annotate(make_df([{}]), today="2025-01-01")
    assert out.loc[0, "EmbargoBasis"] == "legacy_release_unverified"
    assert out.loc[0, "Embargo"] == "Embargo Ambiguous"


@pytest.mark.parametrize("start,basis", [
    ("2024-04-30", "legacy_release_unverified"),
    ("2024-05-01", "policy_clock"),
    (None, "start_date_missing"),
    ("2024-08-01", "invalid_dates"),
])
def test_policy_cutover_uses_start_not_deposit(start, basis):
    out = annotate(make_df([{"Genome Project Start Date": start, "Assembly Release Date": "2024-06-01"}]), "2026-06-01")
    assert out.loc[0, "EmbargoBasis"] == basis
    if basis == "policy_clock":
        assert out.loc[0, "EmbargoLiftDate"] == "2025-06-01"
        assert out.loc[0, "Embargo"] == "Not Embargoed"


def test_vgp_annotation_anniversary_and_as_of():
    row = {"Genome Project Start Date": "2024-05-01", "Assembly Release Date": "2024-06-01",
           "Annotation Release Date": "2025-06-01"}
    for day, status in [("2026-05-31", "Embargoed"), ("2026-06-01", "Not Embargoed")]:
        out = annotate(make_df([row]), day)
        assert out.loc[0, "EmbargoLiftDate"] == "2026-06-01"
        assert out.loc[0, "Embargo"] == status
    assert annotate(make_df([row]), "2024-12-01").loc[0, "EmbargoLiftDate"] == "2025-06-01"


def test_sanger_submitter_and_umbrella_require_project_evidence():
    base = {"Assembly Submitter": "Wellcome Sanger Institute", "Assembly Release Date": "2023-01-01"}
    df = make_df([base, dict(base, **{"Assembly BioProject Lineage Accession": "PRJEB40665,PRJNA489243"}),
                  dict(base, **{"Assembly Accession": "GCA_963576595.1"}),
                  dict(base, **{"Assembly BioProject Lineage Accession": "PRJEB406650"})])
    out = annotate(df, "2026-12-06")
    assert list(out.Embargo) == ["Embargo Ambiguous", "Not Embargoed", "Not Embargoed", "Embargo Ambiguous"]
    assert "ebi.ac.uk" in out.loc[2, "PolicyMembershipEvidence"]


def test_dna_zoo_citation_and_draft_provenance():
    base = {"Assembly Submitter": "DNA Zoo", "Assembly Release Date": "2022-01-01"}
    records = [base, dict(base, **{"DNA Zoo Draft Status": "published draft",
                                   "DNA Zoo Draft Release Date": "2023-02-01",
                                   "DNA Zoo Draft Evidence": "https://example.org/draft"})]
    for day, status in [("2023-01-01", "Embargo Ambiguous"), ("2023-02-01", "Not Embargoed")]:
        out = annotate(make_df(records), day)
        assert out.loc[0, "EmbargoBasis"] == "draft_terms_unverified"
        assert out.loc[0, "EmbargoLiftPublicationDOI"] == ""
        assert "aal3327" in out.loc[0, "CitationGuidance"]
        assert out.loc[1, "Embargo"] == status


def test_later_publication_preserves_time_based_release(tmp_path):
    df = make_df([{
        "Assembly Accession": "GCA_123456789.1",
        "Genome Project Start Date": "2024-05-10",
        "Annotation Release Date": "2024-07-01",
        "Assembly Release Date": pd.Timestamp("2024-06-01"),
    }])
    out = annotate(df, today="2026-06-01")
    assert out.loc[0, "Embargo"] == "Not Embargoed"

    manual = tmp_path / "manual.tsv"
    pd.DataFrame([{
        "Assembly Accession": "GCA_123456789.1",
        "PMID": "12345678",
        "DOI": "10.1101/2026.01.01.000000",
        "Publication": "A big VGP paper (2026)",
        "PublicationDate": "2026-01-01",
        "Source": "manual",
        "LastChecked": "2026-01-01",
    }])[publications.PUB_COLUMNS].to_csv(manual, sep="\t", index=False)

    merged = publications.merge_publications(
        out, manual_path=str(manual), cache_path=None,
        query_api=False, today=pd.Timestamp("2026-06-01"),
    )
    assert merged.loc[0, "Embargo"] == "Not Embargoed"
    assert merged.loc[0, "EmbargoLiftPublicationPMID"] == ""
    assert merged.loc[0, "EmbargoLiftDate"] == "2025-07-01"


@pytest.mark.parametrize("day, published", [
    ("2026-06-24", False), ("2026-06-25", True), ("2026-06-26", True),
    ("2026-07-30", True), ("2026-07-31", True),
])
def test_reviewed_darwins_frog_retains_earliest_release(day, published):
    df = make_df([{
        "Assembly Accession": "GCF_050947455.1",
        "Genome Project Start Date": "2025-01-01",
        "Assembly Release Date": pd.Timestamp("2025-06-17"),
        "Annotation Release Date": pd.Timestamp("2025-07-30"),
    }])
    row = publications.merge_publications(
        annotate(df, day, conservative=True), embargo.DEFAULT_MANUAL_PUBS, today=day,
    ).iloc[0]
    deadline = "2026-06-25" if published else "2026-07-30"
    assert row["EmbargoLiftDate"] == deadline
    assert row["EmbargoDaysUntil"] == (pd.Timestamp(deadline) - pd.Timestamp(day)).days
    assert row["Embargo"] == ("Not Embargoed" if published else "Embargoed")
    assert row["EmbargoLiftPublicationPMID"] == ("42395566" if published else "")
    assert row["EmbargoLiftPublicationDOI"] == ("10.64898/2026.06.24.732306" if published else "")


@pytest.mark.parametrize("day, deposit, comment, expected", [
    ("2026-07-31", "2026-06-26", "", "Embargoed"),
    ("2026-06-26", "2025-06-17", "Additional submitter embargo applies.", "Embargo Ambiguous"),
    ("2026-07-31", "2025-06-17", "Additional submitter embargo applies.", "Embargo Ambiguous"),
])
def test_reviewed_publication_respects_deposit_and_submitter_hold(day, deposit, comment, expected):
    df = make_df([{
        "Assembly Accession": "GCF_050947455.1",
        "Genome Project Start Date": "2025-01-01",
        "Assembly Release Date": pd.Timestamp(deposit),
        "Annotation Release Date": pd.Timestamp(deposit) + pd.Timedelta(days=43),
        "Assembly BioSample Description Comment": comment,
    }])
    original = annotate(df, day, conservative=True)
    result = publications.merge_publications(original.copy(), embargo.DEFAULT_MANUAL_PUBS, today=day)
    assert result.loc[0, "Embargo"] == expected
    for column in ("EmbargoBasis", "EmbargoLiftDate", "EmbargoDaysUntil", "EmbargoLiftPublicationDOI"):
        pd.testing.assert_series_equal(original[column], result[column])


def test_conservative_upper_bound_for_missing_2024_annotation():
    df = make_df([{"Assembly Release Date": "2024-06-01", "Genome Project Start Date": "2024-05-01"}])
    out = annotate(df, "2025-06-01", conservative=True)
    assert out.loc[0, "EmbargoLiftDate"] == ""
    assert out.loc[0, "EmbargoBasis"] == "annotation_window_unverified"
    assert "2026-06-01" in out.loc[0, "EmbargoReason"]


def test_historical_snapshot_requires_dated_reviewed_policy_evidence(tmp_path):
    df = annotate(make_df([{"Assembly Release Date": pd.Timestamp("2020-01-01")}]), today="2021-01-01")
    acc = df.loc[0, "Assembly Accession"]
    table = tmp_path / "publications.tsv"
    evidence = {"Assembly Accession": acc, "PublicationDate": "2022-01-01",
                "PMID": "1", "Source": "manual"}
    pd.DataFrame([evidence]).to_csv(table, sep="\t", index=False)
    for manual, cache, day in [(table, None, "2021-01-01"), (None, table, "2023-01-01")]:
        result = publications.merge_publications(df.copy(), manual, cache, today=pd.Timestamp(day))
        assert result.loc[0, "Embargo"] == "Embargoed"
    unknown = df.assign(EmbargoPolicy="Unknown")
    result = publications.merge_publications(unknown, table, today=pd.Timestamp("2023-01-01"))
    assert result.loc[0, "Embargo"] == "Embargoed"


def test_refresh_revisits_stale_negative_results(monkeypatch):
    rows = pd.DataFrame([
        {"Assembly Accession": acc, "LastChecked": date, "PMID": pmid}
        for acc, date, pmid in [("stale.1", "2025-01-01", ""), ("recent.1", "2025-02-01", ""),
                                ("known.1", "2025-01-01", "123")]
    ])
    visited = []
    def query(acc, email, key, day):
        visited.append(acc)
        return {"Assembly Accession": acc, "PMID": "456", "LastChecked": day}
    monkeypatch.setattr(publications, "query_accession", query)
    _, updated = publications.build_lookup(rows["Assembly Accession"], publications._empty_pub_frame(),
                                           rows, "example@example.org", None, query_api=True,
                                           today_string="2025-02-02", delay=0)
    assert visited == ["stale.1"]
    assert updated.set_index("Assembly Accession").at["stale.1","PMID"] == "456"


def test_phase1_listing_does_not_publish_an_unrelated_build():
    rows = [{"Assembly Accession": a, "Assembly Submitter": "Genome centre", "Assembly Release Date": "2023-08-01"}
            for a in ["GCA_028571685.1", "GCF_000001405.40", "GCA_965654445.1", "GCA_028571685.2"]]
    for day, status in [("2026-06-24", "Embargo Ambiguous"), ("2026-06-25", "Not Embargoed")]:
        df = annotate(make_df(rows), day)
        out = publications.merge_publications(df, today=pd.Timestamp(day))
        assert out.loc[0, "Embargo"] == status
        assert (out.loc[1:, "Embargo"] == "Embargo Ambiguous").all()
        if day == "2026-06-25":
            assert out.loc[1, "AssemblyPublicationRole"] == "resource_listing"
            assert out.loc[2, "AssemblyPublicationDOI"] == ""


def test_record_notice_and_missing_date_survive_paper_lookup():
    rows = [{"Assembly Accession": "GCA_902652985.1", "Assembly BioSample Description Comment": "Review EMBARGO notice"},
            {"Assembly Accession": "GCA_003957555.2", "Assembly Release Date": None}]
    df = annotate(make_df(rows), "2026-12-06")
    out = publications.merge_publications(df, embargo.DEFAULT_MANUAL_PUBS, today=pd.Timestamp("2026-12-06"))
    assert list(out.EmbargoBasis) == ["record_notice", "unavailable_release_date"]
    assert (out.Embargo == "Embargo Ambiguous").all()


def test_chrombase_leads_preserve_embargo_and_build_version(tmp_path):
    df = annotate(make_df([{"Assembly Accession": "GCA_900496995.4"}, {"Assembly Accession": "GCA_900496995.3"}]),
                  "2020-02-01")
    path = tmp_path / "claims.tsv"
    path.write_text("assembly_accession\tprimary_doi\tprimary_pmid\ttext_evidence_status\n"
                    "GCA_900496995.4\t10.1093/jhered/esag022\t\tDOWNSTREAM_USE_TEXT\n")
    out = publications.attach_citation_claims(df, path)
    assert list(out.LiteratureLeadEvidence) == ["DOWNSTREAM_USE_TEXT", ""]
    assert not (out.Embargo == "Not Embargoed").any()


def test_asg_project_has_its_own_open_policy():
    df = make_df([{"Assembly Submitter": "SC", "Assembly BioProject Lineage Accession": "PRJEB43743,PRJNA533106"}])
    out = annotate(df, "2025-09-06")
    assert out.loc[0, "EmbargoPolicy"] == "Aquatic Symbiosis Genomics"
    assert out.loc[0, "Embargo"] == "Not Embargoed"


def test_conflicting_rows_stay_out_of_cli_clearance(tmp_path):
    from genbargo import cli

    base = {"Assembly Accession": "GCA_999999999.1", "Assembly Release Date": "2024-01-01",
            "Lineage": ";2759;", "Assembly Level": "Chromosome"}
    path = tmp_path / "input.tsv"
    pd.DataFrame([dict(base, **{"Assembly BioProject Lineage Accession": "PRJEB40665"}), base]).to_csv(path, sep="\t", index=False)
    cli.main(["filter", "-t", str(path), "--as-of", "2026-08-10", "-d", str(tmp_path), "--no-dashboard"])
    assert pd.read_csv(tmp_path / "spreadsheet_genomes_notembargoed_20260810.tsv", sep="\t").empty
    held = pd.read_csv(tmp_path / "spreadsheet_genomes_all_20260810.tsv", sep="\t")
    assert set(held.EmbargoBasis) == {"conflicting_records"}


def test_all_journal_approvals_bypass_entrez(monkeypatch):
    approvals = publications.journal_approvals()
    assert len(approvals) > 1600
    assert "GCF_002910315.2" not in approvals  # Producer article was retracted.
    monkeypatch.setattr(publications, "query_accession", lambda *a: pytest.fail("unexpected network lookup"))
    lookup, export = publications.build_lookup(approvals, publications._empty_pub_frame(),
                                               publications._empty_pub_frame(), None, None, query_api=True)
    assert set(export["Assembly Accession"]) == set(approvals)
    assert lookup["GCA_000978405.1"]["DOI"] == "10.1186/s12864-015-1606-1"


def test_approval_is_exact_and_removed_entries_do_not_persist(monkeypatch):
    valid, other = "GCA_000978405.1", "GCA_000978405.2"
    withdrawn = pd.DataFrame([{"Assembly Accession": other, "DOI": "obsolete", "Source": "journal approval"}])
    visited = []
    def fetch(acc, *args):
        visited.append(acc)
        return {"Assembly Accession": acc, "DOI": "", "Source": "api"}
    monkeypatch.setattr(publications, "query_accession", fetch)
    hits, _ = publications.build_lookup([valid, other], publications._empty_pub_frame(), withdrawn,
                                        "contact@example.org", None, query_api=True, delay=0)
    assert visited == [other]
    assert hits[other]["Source"] == "api" and hits[valid]["Source"] == "journal approval"


def test_journal_publication_date_and_separate_notice():
    acc = "GCA_000978405.1"
    published = pd.Timestamp(publications.journal_approvals()[acc]["PublicationDate"])
    base = {"Assembly Accession": acc, "Assembly Release Date": "2014-01-01", "Assembly Submitter": "Other"}
    for day, expected in [(published-pd.Timedelta(days=1), "Embargo Ambiguous"), (published, "Not Embargoed")]:
        df = annotate(make_df([base, dict(base, **{"Assembly BioSample Description Comment": "Embargo notice"})]), day)
        out = publications.merge_publications(df, today=day)
        assert out.loc[0, "Embargo"] == expected
        assert out.loc[1, "EmbargoBasis"] == "record_notice"
        assert bool(out.loc[1, "JournalPublicationDOI"]) == (day == published)


def test_vgp_preprints_resolve_offline_in_both_publication_commands(tmp_path, monkeypatch):
    import build_publication_database
    from genbargo import cli

    rhie = {"GCF_003957555.1", "GCF_003957565.1", "GCF_008822105.2", "GCF_004115215.1"}
    phase = "GCA_028571685.1"
    both = "GCA_003957555.2"
    source = tmp_path / "assemblies.tsv"
    pd.DataFrame({"Assembly Accession": sorted(rhie | {phase, both})}).to_csv(source, sep="\t", index=False)
    monkeypatch.setattr(publications, "query_accession", lambda *a: pytest.fail("unexpected Entrez lookup"))
    # Pin the commands' evaluation date so the fixture is independent of the system clock.
    class AsOf(pd.Timestamp):
        @classmethod
        def today(cls):
            return pd.Timestamp("2026-12-07")
    monkeypatch.setattr(pd, "Timestamp", AsOf)
    for runner in ("pubs", "legacy"):
        output = tmp_path / f"{runner}.tsv"
        args = ["-t", str(source), "-o", str(output)]
        if runner == "pubs":
            cli.main(["pubs", *args])
        else:
            monkeypatch.setattr(sys, "argv", ["build_publication_database.py", *args])
            build_publication_database.main()
        rows = publications.load_pub_table(output).set_index("Assembly Accession")
        assert set(rows.index) == rhie | {phase, both}
        journal_pairs = {"GCF_003957555.1", "GCF_008822105.2"}  # Named in the 2021 paper's submitted-build table.
        preprint_only = rhie - journal_pairs
        assert set(rows.loc[sorted(journal_pairs), "DOI"]) == {"10.1038/s41586-021-03451-0"}
        assert set(rows.loc[sorted(journal_pairs), "PublicationDate"]) == {"2021-04-28"}
        assert set(rows.loc[sorted(preprint_only), "DOI"]) == {"10.1101/2020.05.22.110833"}
        assert set(rows.loc[sorted(preprint_only), "PublicationDate"]) == {"2020-05-23"}
        assert rows.at[phase, "DOI"] == "10.64898/2026.06.24.732306"
        assert set(rows.loc[sorted(preprint_only | {phase}), "Source"]) == {"producer preprint"}
        assert rows.at[both, "Source"] == "journal approval"


def test_preprint_dates_exact_versions_and_comparator_columns():
    empty = publications._empty_pub_frame()
    phase = "GCA_028571685.1"
    rhie = "GCF_004115215.1"
    excluded = ["GCA_028571685.2", "GCA_028571665.1", "GCF_000699085.1",
                "GCF_000151805.1", "GCF_000002275.2", "GCF_000001405.40"]
    accessions = [phase, rhie, *excluded]
    stale = pd.DataFrame([{"Assembly Accession": acc, "DOI": "obsolete", "Source": "producer preprint"}
                          for acc in accessions])
    for day, expected in [("2020-05-22", set()), ("2020-05-23", {rhie}),
                          ("2026-06-24", {rhie}), ("2026-06-25", {rhie, phase})]:
        hits, export = publications.build_lookup(accessions, empty, stale, None, None, today_string=day)
        assert set(hits) == set(export["Assembly Accession"]) == expected
        assert all(row["DOI"] != "obsolete" for row in hits.values())


def test_zebra_finch_first_presentation_on_preprint_date():
    acc = "GCF_008822105.2"
    rows = make_df([{"Assembly Accession": acc, "Assembly Release Date": "2020-02-01"}])
    for day in ("2020-05-22", "2020-05-23"):
        output = publications.merge_publications(annotate(rows, day), embargo.DEFAULT_MANUAL_PUBS,
                                                 today=pd.Timestamp(day))
        if day == "2020-05-23":
            assert output.loc[0, "Embargo"] == "Not Embargoed"
            assert output.loc[0, "EmbargoLiftDate"] == day
            assert output.loc[0, "EmbargoLiftPublicationDOI"] == "10.1101/2020.05.22.110833"
            assert output.loc[0, "JournalPublicationDOI"] == ""
        else:
            assert output.loc[0, "EmbargoBasis"] != "documented_publication"
