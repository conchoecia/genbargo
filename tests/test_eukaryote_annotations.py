import gzip
import json
import sqlite3
import sys
from datetime import date
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from genbargo import annotations, initiatives

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_requested_assemblies as checker  # noqa: E402
from assembly_policy_metadata import observations  # noqa: E402
from eukaryote_annotation_database import SCHEMA, add_policy, policy_cue  # noqa: E402

ACC = "GCA_949782835.1"
DAY = "2026-12-07"


def public_row():
    return (
        ACC,
        DAY,
        "Not Embargoed",
        "open_deposition",
        "Example policy",
        "https://example.org/policy",
        "2024-02-06",
        "",
        "",
        "Linked BioProject identifies the policy.",
        "journal",
        3,
        0,
        1,
    )


def test_bundled_clearance_lookup_is_dated_and_obeys_private_holds(tmp_path, monkeypatch, capsys):
    plain = tmp_path / "small.sqlite"
    with sqlite3.connect(plain) as db:
        db.execute("CREATE TABLE assemblies(accession TEXT PRIMARY KEY)")
        db.executescript(SCHEMA)
        db.execute("INSERT INTO routine_annotations VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", public_row())
    zipped = tmp_path / "small.sqlite.gz"
    zipped.write_bytes(gzip.compress(plain.read_bytes()))

    def reject(*args):
        pytest.fail("Reusable public decision triggered a remote literature search")

    monkeypatch.setattr(checker, "search", reject)
    with sqlite3.connect(":memory:") as local:
        local.row_factory = sqlite3.Row
        local.execute(checker.SCHEMA)
        args = SimpleNamespace(evidence_index=zipped, offline=False, as_of=date.fromisoformat(DAY), recheck=False)
        assert checker.run(local, [ACC], args) == 0
        packet = json.loads(capsys.readouterr().out)
        assert packet["action"] == "reused_clearance" and packet["last_evaluation"]["origin"] == "public_snapshot"
    with sqlite3.connect(plain) as db:
        db.row_factory = sqlite3.Row
        assert checker.snapshot_decision(db, ACC, date(2026, 12, 6)) is None
        public = checker.snapshot_decision(db, ACC, date.fromisoformat(DAY))
        hold = dict(public, origin="review", status="Embargoed", evaluated_on="2026-10-01")
        assert checker.choose_decision(hold, public) is hold
        assert checker.choose_decision(dict(hold, origin="report"), public) is public
        unresolved = dict(public, status="Embargo Ambiguous", basis="archive_notice_review")
        assert checker.choose_decision(dict(public, origin="report"), unresolved) is unresolved


def test_public_excerpts_preserve_locator_when_passage_has_a_local_path():
    from animal_publication_database import screen_excerpts

    with sqlite3.connect(":memory:") as db:
        db.execute("CREATE TABLE paper_observations(excerpt TEXT, locator TEXT)")
        local_path = "/" + "/".join(("home", "example", "notes"))
        db.executemany(
            "INSERT INTO paper_observations VALUES (?,?)", [(local_path, "Methods"), ("Assembly identifier", "Table 2")]
        )
        screen_excerpts(db)
        assert db.execute("SELECT excerpt,locator FROM paper_observations ORDER BY rowid").fetchall() == [
            (None, "Methods"),
            ("Assembly identifier", "Table 2"),
        ]


def test_source_scope_and_cues_remain_distinct():
    declared = "The data under this project are made available subject to the AEGIS Open Data Release Policy."
    assert policy_cue({"notice_text": declared}) == "aegis_open_deposition"
    assert policy_cue({"notice_text": declared + " Additional permission is required."}) != "aegis_open_deposition"
    assert policy_cue({"notice_text": declared, "truncated": True}) != "aegis_open_deposition"
    window = (
        "Use of this data is limited under a 1-year embargo starting from the date of release on GenBank "
        "(https://vertebrategenomesproject.org/data-use-policies)."
    )
    assert policy_cue({"notice_text": window}) == "one_year_from_genbank"
    assert policy_cue({"notice_text": window + " Extensions may be granted."}) != "one_year_from_genbank"
    page = "https://www.sanger.ac.uk/about/who-we-are/research-policies/open-access-science/"
    wording = {
        "These data (including raw data and assemblies) are released for reuse for any purpose upon deposition "
        "in ENA, and we encourage reuse.": "open_reuse_on_deposition",
        f"More information on Sanger’s data release policy can be found here {page}.": "sanger_release_information",
        "The data under this project are made available subject to the Wellcome Sanger Institute Data Sharing "
        f"policy (see {page} ).": "sanger_policy_reference",
        "Please see the ERGA Pilot Project Data Sharing and Management Policy "
        "(https://doi.org/10.5281/ZENODO.8091290) prior to publication using this data.": "erga_pilot_policy",
        initiatives.CONTROLLED_NOTICE: "bat1k_controlled_use",
    }
    for text, cue in wording.items():
        assert observations([("Description", text)])[0]["notice_text"] == text
        assert policy_cue({"notice_text": text}) == cue
        assert policy_cue({"notice_text": text, "truncated": True}) != cue
        assert policy_cue({"notice_text": text + " Contact the producers before publishing."}) != cue
    psyche = "Please note that while these data are released openly for reuse, you are encouraged to approach us."
    assert not observations([("Description", psyche)])
    with sqlite3.connect(":memory:") as db:
        db.execute("CREATE TABLE assemblies(accession TEXT PRIMARY KEY)")
        db.executescript(SCHEMA)
        scan = {
            "sources": {
                "bioproject:PRJNA1": {
                    "status": "checked",
                    "notices": [{"field": "Description", "notice_text": declared}],
                },
                "biosample:SAMN1": {"status": "record_unavailable", "notices": []},
            },
            "edges": [(ACC, "umbrella_project", "bioproject:PRJNA1"), (ACC, "biosample", "biosample:SAMN1")],
        }
        add_policy(db, scan)
        assert db.execute("SELECT scope,cue FROM policy_evidence WHERE field='Description'").fetchall() == [
            ("umbrella_project", "aegis_open_deposition")
        ]
        assert db.execute("SELECT check_status,cue FROM policy_evidence WHERE scope='biosample'").fetchone() == (
            "record_unavailable",
            None,
        )


def test_archive_flags_do_not_backdate_or_clear_new_holds(monkeypatch):
    obs = dict(
        accession=ACC,
        evaluated_on=DAY,
        status="Embargo Ambiguous",
        basis="archive_notice_review",
        policy="Unknown",
        source="https://example.org/project",
        locator="Review direct project",
        publication_status="journal",
        lift_date="",
    )
    monkeypatch.setattr(annotations, "snapshot", lambda: {ACC: obs})
    original = pd.DataFrame(
        [
            {
                "Assembly Accession": ACC,
                "Embargo": "Not Embargoed",
                "EmbargoBasis": "documented_publication",
                "EmbargoPolicy": "Known policy",
                "EmbargoLiftDate": "2024-05-06",
            }
        ]
    )
    assert annotations.apply_snapshot(original.copy(), pd.Timestamp("2025-01-01")).loc[0, "Embargo"] == "Not Embargoed"
    out = annotations.apply_snapshot(original.copy(), pd.Timestamp(DAY))
    assert out.loc[0, "EmbargoBasis"] == "archive_notice_review" and out.loc[0, "EmbargoLiftDate"] == ""
    obs.update(status="Not Embargoed", basis="open_deposition", lift_date="2024-05-06")
    original.loc[0, ["Embargo", "EmbargoBasis"]] = ["Embargo Ambiguous", "record_notice"]
    assert annotations.apply_snapshot(original, pd.Timestamp(DAY)).loc[0, "EmbargoBasis"] == "record_notice"


def test_public_files_reconcile_every_exact_version(tmp_path):
    import shutil

    from evidence_snapshots import snapshot

    from genbargo import publications, scope

    target = tmp_path / "annotations.sqlite"
    archive = snapshot("eukaryote")
    if archive is None:
        pytest.skip("Full evidence integration test requires: python scripts/evidence_snapshots.py fetch eukaryote")
    with gzip.open(archive, "rb") as src, target.open("wb") as dest:
        shutil.copyfileobj(src, dest)
    with sqlite3.connect(target) as db:
        db.row_factory = sqlite3.Row
        assert not db.execute("PRAGMA foreign_key_check").fetchone()
        rows = {r["accession"]: r for r in db.execute("SELECT * FROM routine_annotations")}
        assert set(rows) == scope.inventory() == annotations.snapshot().keys()
        assert len(rows) == db.execute("SELECT count(*) FROM scholarly_batch_members").fetchone()[0]
        for acc, row in rows.items():
            assert (
                row["basis"]
                and row["locator"]
                and row["policy_sources_checked"] + row["policy_sources_unavailable"] > 0
            )
            assert (row["status"], row["basis"]) == (
                annotations.snapshot()[acc]["status"],
                annotations.snapshot()[acc]["basis"],
            )
            if row["status"] == "Not Embargoed":
                assert checker.clear(dict(row, origin="public_snapshot")), acc
        lynx = "GCA_007474595.2"
        assert rows[lynx]["basis"] == "explicit_release" and rows[lynx]["lift_date"] == "2021-04-29"
        ancestry = {
            r[0]
            for r in db.execute(
                "SELECT source_id FROM assembly_sources WHERE accession=? AND scope='umbrella_project'", (lynx,)
            )
        }
        assert "bioproject:PRJNA533106" in ancestry and "bioproject:PRJEB40665" not in ancestry
        assert rows["GCA_054644295.1"]["basis"] == "genbank_notice_window"
        assert rows["GCA_054644295.1"]["lift_date"] == "2027-01-22"
        declared = {
            "GCA_964417045.1": ("Not Embargoed", "open_deposition", "Anopheles Reference Genomes", "2024-12-05"),
            "GCA_977926845.1": ("Not Embargoed", "open_deposition", "Depositor open-reuse declaration", "2025-12-12"),
            "GCA_963853865.1": ("Not Embargoed", "initiative_release", initiatives.ERGA_PILOT, "2025-12-13"),
            "GCA_990001253.1": ("Embargo Ambiguous", "initiative_review", initiatives.ERGA_PILOT, ""),
            "GCA_988373915.1": ("Embargo Ambiguous", "initiative_review", initiatives.CONTROLLED, ""),
            "GCA_965194785.1": ("Not Embargoed", "open_deposition", "Darwin Tree of Life", "2025-03-10"),
        }
        for acc, expected in declared.items():
            assert tuple(rows[acc][k] for k in ("status", "basis", "policy", "lift_date")) == expected, acc
        referenced = db.execute(
            "SELECT status,count(*) FROM routine_annotations WHERE policy=? GROUP BY status", (initiatives.SANGER,)
        )
        assert [tuple(r) for r in referenced] == [("Embargo Ambiguous", 76), ("Not Embargoed", 1)]
        butterfly = "GCA_917862395.1"
        assert rows[butterfly]["basis"] == "open_deposition"
        parent = db.execute(
            "SELECT taxid FROM species_assembly_declarations WHERE accession=? AND source_id='bioproject:PRJEB46452'",
            (butterfly,),
        ).fetchone()
        assert (
            parent
            and parent[0] == db.execute("SELECT taxid FROM assemblies WHERE accession=?", (butterfly,)).fetchone()[0]
        )
        doi = "10.1038/s41586-024-08187-1"
        assert publications.journal_approvals()[ACC]["DOI"] == doi
        evidence = {
            r[0]
            for r in db.execute(
                "SELECT evidence_type FROM publication_evidence WHERE accession=? AND paper_id=?", (ACC, doi)
            )
        }
        assert {"archive_build_match", "producer_supplement_row", "producer_journal"} <= evidence
        assert (
            db.execute(
                "SELECT count(*) FROM assembly_papers JOIN papers USING(paper_id) WHERE relationship LIKE 'producer_%' AND retracted<>0"
            ).fetchone()[0]
            == 0
        )


def test_changed_complete_project_description_requires_new_review(tmp_path):
    from eukaryote_annotation_database import reviewed_description

    key = "bioproject:PRJNA1180971"
    item = {"uid": "1180971"}
    assert reviewed_description(key, item, tmp_path) is None
    updated = b"""<DocumentSummary><Project><ProjectID><ArchiveID accession="PRJNA1180971"/></ProjectID>
        <ProjectDescr><Description>New analyses require prior consent.</Description></ProjectDescr>
        </Project></DocumentSummary>"""
    (tmp_path / "1180971.xml.gz").write_bytes(gzip.compress(updated))
    assert reviewed_description(key, item, tmp_path) is None


def test_sequence_report_comparison_detects_changed_components_and_incomplete_inputs():
    from compare_assembly_components import compare

    def report(names):
        rows = [
            dict(
                assembly_accession="GCA_000000001.1",
                genbank_accession=acc,
                length=100,
                role="assembled-molecule",
                assembly_unit="Primary Assembly",
                chr_name=chrom,
                assigned_molecule_location_type="Chromosome",
            )
            for acc, chrom in names
        ]
        return {"reports": rows, "total_count": len(rows)}

    a = report([("AA1.1", "A"), ("AA2.1", "B")])
    b = report([("AA1.1", "1"), ("AA2.1", "2")])
    assert compare(a, b) == dict(
        shared_components=2, added=[], removed=[], changed_metadata=[], one_to_one_chromosome_labels=True
    )
    b["reports"][1].update(length=101, chr_name="1")
    result = compare(a, b)
    assert result["changed_metadata"] == ["AA2.1"] and not result["one_to_one_chromosome_labels"]
    b["reports"][1].update(genbank_accession="AA2.2")
    assert compare(a, b)["removed"] == ["AA2.1"] and compare(a, b)["added"] == ["AA2.2"]
    with pytest.raises(ValueError, match="complete"):
        compare(a, dict(b, total_count=3))
