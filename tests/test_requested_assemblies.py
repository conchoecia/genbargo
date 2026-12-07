import csv
import json
import sqlite3
import sys
from datetime import date
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_requested_assemblies as queue  # noqa: E402
from assembly_policy_metadata import project_metadata, sample_metadata  # noqa: E402

BUILD = "GCA_007474595.2"
EARLY = date(2025, 1, 1)
LATER = date(2025, 1, 2)


def test_local_first_reuse_and_later_hold(tmp_path, monkeypatch, capsys):
    db = sqlite3.connect(":memory:")
    db.row_factory = sqlite3.Row
    db.execute(queue.SCHEMA)
    report = tmp_path / "dated.tsv"
    with report.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["Assembly Accession", *queue.COLUMNS])
        writer.writerow(
            [
                BUILD,
                "Not Embargoed",
                "policy_clock",
                "Example terms",
                "https://example.org/policy",
                "2024-12-01",
                "",
                "",
            ]
        )
    queue.import_report(db, report, EARLY)
    monkeypatch.setattr(queue, "search", lambda *_: pytest.fail("A cleared version was queried online"))
    args = SimpleNamespace(as_of=EARLY, recheck=False, offline=False, evidence_index=None)
    assert queue.run(db, [BUILD, BUILD], args) == 0
    assert json.loads(capsys.readouterr().out)["action"] == "reused_clearance"
    assert queue.previous(db, BUILD, date(2024, 1, 1)) is None
    assert queue.previous(db, BUILD[:-1] + "3", LATER) is None
    review = SimpleNamespace(
        accession=BUILD,
        policy="Example terms",
        source="https://example.org/notice",
        locator="Description",
        outcome="held",
        evaluated_on=LATER,
        lifted_on=None,
    )
    queue.record_review(db, review)
    queue.import_report(db, report, LATER)
    assert not queue.clear(queue.previous(db, BUILD, LATER))
    assert queue.clear(queue.previous(db, BUILD, EARLY))
    review.outcome = "released"
    with pytest.raises(ValueError):
        queue.record_review(db, review)
    review.lifted_on = LATER
    queue.record_review(db, review)
    assert queue.clear(queue.previous(db, BUILD, LATER))


def test_notice_scope_parent_direction_and_missing_sample():
    class Client:
        def get(self, url, params, xml):
            key = params["id"]
            if params["db"] == "biosample":
                return "<BioSampleSet/>"
            if key == "11":
                return """<RecordSet><DocumentSummary uid="11"><Project><ProjectID><ArchiveID accession="PRJNA11"/></ProjectID>
                    <ProjectDescr><Description>Assembly released from embargo in 2021.</Description></ProjectDescr></Project>
                    <ProjectLinks><Link><ProjectIDRef archive="EBI" id="11" accession="PRJNA11"/>
                    <Hierarchical type="TopAdmin"><MemberID id="12" accession="PRJNA12"/></Hierarchical></Link></ProjectLinks></DocumentSummary></RecordSet>"""
            assert key == "12"  # do not follow a sibling listed under the umbrella
            return """<RecordSet><DocumentSummary uid="12"><Project><ProjectID><ArchiveID accession="PRJNA12"/></ProjectID>
                <ProjectDescr><Description>Publication rights are reserved for project members.</Description></ProjectDescr></Project>
                <ProjectLinks><Link><ProjectIDRef archive="NCBI" id="13" accession="PRJNA13"/>
                <Hierarchical type="TopAdmin"><MemberID id="12" accession="PRJNA12"/></Hierarchical></Link></ProjectLinks></DocumentSummary></RecordSet>"""

    rows = project_metadata(Client(), {"11": "PRJNA11"})
    assert [r["scope"] for r in rows] == ["linked_project", "umbrella_project"]
    assert rows[0]["parent_projects"] == ["PRJNA12"]
    assert all(r["notices"] for r in rows)
    assert sample_metadata(Client(), {"123": "SAMN123"})[0]["status"] == "record_unavailable"


def test_store_distinct_scoped_observations_without_changing_decision():
    db = sqlite3.connect(":memory:")
    db.execute(queue.POLICY_CHECKS)
    db.execute(queue.SCHEMA)
    notice = {
        "scope": "biosample",
        "source_url": "https://example.org/sample",
        "status": "checked",
        "notices": [{"field": "Comment", "notice_text": "Raw data are under embargo."}],
    }
    packet = {
        "matching_assembly_records": [],
        "bioproject_policy_records": [],
        "biosample_policy_records": [notice],
        "search_errors": {},
    }
    queue.store_policy_check(db, BUILD, packet)
    queue.store_policy_check(db, BUILD, packet)
    notice["notices"] = []
    queue.store_policy_check(db, BUILD, packet)
    snapshots = [json.loads(r[0]) for r in db.execute("SELECT evidence FROM genbargo_policy_checks")]
    assert len(snapshots) == 2
    assert any(s["biosamples"][0]["notices"] for s in snapshots)
    assert db.execute("SELECT count(*) FROM genbargo_decisions").fetchone()[0] == 0


def test_release_wording_and_policy_link():
    from assembly_policy_metadata import observations

    matches = observations(
        [
            ("Reuse", "No restrictions on use. See terms at https://example.org/terms"),
            ("Publication policy", "https://example.org/terms"),
        ]
    )
    assert matches[0]["notice_text"] == "No restrictions on use."
    assert matches[-1]["policy_links"] == ["https://example.org/terms"]
