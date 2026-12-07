import csv
import gzip
import json
import sys
from datetime import date
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from genbargo import cli, publications, scope, scrape

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_requested_assemblies as queue  # noqa: E402
from refresh_eukaryote_inventory import collect  # noqa: E402

NEW = "GCA_999999999.99"
KNOWN = "GCA_007474595.2"


@pytest.mark.parametrize("lineage", [";1;2;123;", ";1;2157;", ";10239;", "Bacteria", "Archaea", "Viruses"])
def test_non_eukaryotes_override_the_snapshot(lineage):
    assert scope.membership(KNOWN, {"Lineage": lineage, "Assembly Level": "Complete Genome"}) == scope.OUTSIDE


@pytest.mark.parametrize("level", ["Chromosome", "Complete Genome"])
def test_new_exact_versions_can_qualify_from_metadata(level):
    for evidence in ({"Lineage": ";1;2759;33090;"}, {"Assembly Query Taxon": "2759"}, {"Domain": "Eukaryota"}):
        assert scope.membership(NEW, {**evidence, "Assembly Level": level}) == scope.IN_SCOPE
    assert scope.membership(NEW, {"Assembly Level": level}) == scope.UNKNOWN
    assert scope.membership(NEW.split(".")[0], {"Lineage": ";2759;", "Assembly Level": level}) == scope.UNKNOWN


def test_request_skips_previous_clearance_index_and_public_search(tmp_path, monkeypatch, capsys):
    def forbidden(*args, **kwargs):
        pytest.fail("An excluded or unverified version reached clearance or literature review")

    for operation in ("previous", "search", "open_index", "live_membership"):
        monkeypatch.setattr(queue, operation, forbidden)
    path = tmp_path / "mixed.tsv"
    path.write_text(f"Assembly Accession\tLineage\tAssembly Level\n{KNOWN}\t;2;\tComplete Genome\n")
    args = SimpleNamespace(as_of=date(2026, 1, 1), offline=False, evidence_index=tmp_path / "absent.gz")
    assert queue.run(None, [KNOWN], args, queue.read_targets(path)) == 0
    assert json.loads(capsys.readouterr().out)["scope"] == scope.OUTSIDE
    args.offline = True
    assert queue.run(None, [NEW], args) == 0
    assert json.loads(capsys.readouterr().out)["scope"] == scope.UNKNOWN


def test_live_scope_confirms_exact_records_and_detects_partial_responses(monkeypatch):
    client = SimpleNamespace()
    monkeypatch.setattr(queue, "exact_records", lambda *_: {"123": {"assemblystatus": "Complete Genome"}})

    def result(term, retmax):
        assert "123[UID]" in term and scope.ENTREZ_SCOPE in term and retmax == 1
        return {"count": 1, "idlist": ["123"]}

    client.search_ids = result
    assert queue.live_membership(client, NEW) == scope.IN_SCOPE
    client.search_ids = lambda *a, **k: {"count": 0, "idlist": []}
    assert queue.live_membership(client, NEW) == scope.UNKNOWN
    client.search_ids = lambda term, **k: (
        {"count": 1, "idlist": ["123"]} if "txid10239" in term else {"count": 0, "idlist": []}
    )
    assert queue.live_membership(client, NEW) == scope.OUTSIDE
    client.search_ids = lambda *a, **k: {"count": 1, "idlist": []}
    with pytest.raises(ValueError):
        queue.live_membership(client, NEW)
    monkeypatch.setattr(queue, "exact_records", lambda *_: {})
    assert queue.live_membership(client, NEW) == scope.UNKNOWN


def test_filter_exports_separate_exclusions_from_clearance_and_review(tmp_path, monkeypatch):
    monkeypatch.setattr(publications, "query_accession", lambda *args: pytest.fail("Excluded build reached PubMed"))
    monkeypatch.setattr(publications, "save_pub_table", lambda *args: None)
    rows = [
        (KNOWN, ";10239;", "Complete Genome"),
        (NEW, ";2759;7742;", "Scaffold"),
        ("GCA_999999998.99", ";2759;", "Contig"),
        ("GCA_999999997.99", ";2759;", "Chromosome"),
    ]
    columns = ["Assembly Accession", "Lineage", "Assembly Level"]
    df = pd.DataFrame(rows, columns=columns)
    df["Assembly Release Date"] = "2020-01-02"
    df["Assembly BioProject Lineage Accession"] = "PRJEB40665"
    tsv = tmp_path / "input.tsv"
    df.to_csv(tsv, sep="\t", index=False)
    dash = tmp_path / "dashboard"
    cli.main(
        [
            "filter",
            "-t",
            str(tsv),
            "--query-publications",
            "--as-of",
            "2026-01-01",
            "--dashboard-dir",
            str(dash),
            "-d",
            str(tmp_path),
        ]
    )
    out = pd.read_csv(dash / "all.tsv", sep="\t").set_index("Assembly Accession")
    assert out.loc[KNOWN, "Embargo"] == scope.NOT_ASSESSED
    assert set(out.loc[[r[0] for r in rows[:3]], "EmbargoBasis"]) == {scope.OUTSIDE}
    for path in tmp_path.glob("*_notembargoed_*.tsv"):
        assert pd.read_csv(path, sep="\t")["Assembly Accession"].tolist() == [rows[-1][0]]
    for path in [*tmp_path.glob("*_embargoed_*.tsv"), dash / "review.tsv", dash / "embargoed.tsv"]:
        assert pd.read_csv(path, sep="\t").empty
    assert "| Not assessed under routine scope | 3 |" in (dash / "README.md").read_text()


def test_inventory_reconciles_public_sources_and_preserves_prior_file_on_error(tmp_path):
    uid, refseq = "12", KNOWN.replace("GCA", "GCF")
    summary = {
        "assemblyaccession": KNOWN,
        "synonym": {"genbank": KNOWN, "refseq": refseq},
        "assemblystatus": "Chromosome",
        "organism": "Example",
        "taxid": "2759",
    }

    def frame(term):
        assert term == scope.ENTREZ_SCOPE
        return {uid}

    archive = SimpleNamespace(frame=frame, request=lambda *_: {"result": {"uids": [uid], uid: summary}})
    ds = tmp_path / "dataset.jsonl"
    ds.write_text(
        "".join(
            json.dumps(
                {
                    "accession": a,
                    "organism": {"tax_id": 2759, "organism_name": "Example"},
                    "assembly_info": {"assembly_level": "Complete Genome"},
                }
            )
            + "\n"
            for a in [KNOWN, NEW]
        )
    )
    out = tmp_path / "inventory.tsv.gz"
    collect(archive, ds, out, date(2026, 1, 1))
    with gzip.open(out, "rt") as stream:
        rows = {r["accession"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert set(rows) == {KNOWN, refseq, NEW}
    assert rows[KNOWN]["datasets_assembly_level"] == "Complete Genome"
    assert rows[KNOWN]["entrez_assembly_level"] == "Chromosome"
    assert rows[NEW]["assembly_uid"] == "" and rows[refseq]["datasets_assembly_level"] == ""
    saved = out.read_bytes()
    archive.request = lambda *_: {"result": {"uids": []}}
    with pytest.raises(ValueError, match="Incomplete"):
        collect(archive, ds, out, date(2026, 1, 2))
    assert out.read_bytes() == saved


def test_default_scrape_selects_both_levels_and_includes_previous_versions(tmp_path, monkeypatch):
    assert cli.DEFAULT_CONFIG["taxon"] == 2759
    assert cli.DEFAULT_CONFIG["query_publications"] is False
    captured = []
    monkeypatch.setattr(scrape.subprocess, "run", lambda args, **kwargs: captured.extend(args))
    scrape.download_summary_json(2759, tmp_path / "out", sys.executable)
    assert captured[captured.index("--assembly-level") + 1] == "chromosome,complete"
    assert captured[captured.index("--assembly-version") + 1] == "all"
