import csv
import json
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_assembly_snapshots import changes, load  # noqa: E402
from locate_assembly_in_supplement import locate  # noqa: E402
from review_staged_export import review  # noqa: E402
from scholarly_assembly_search import article_mentions, scholarly_search  # noqa: E402

ACC = "GCA_036417725.1"
ARTICLE = f"""<article><front><article-meta><article-id pub-id-type="pmc">99</article-id></article-meta></front>
<body><sec id="results"><title>Data Records</title><p>We deposited <italic>{ACC}</italic><sup><xref>11</xref></sup>.
<table-wrap id="t1"><label>Table 3</label><table><tr><td>Alternate</td><td>{ACC}</td></tr>
<tr><td>Main</td><td>{ACC}1</td></tr></table></table-wrap></p></sec></body></article>"""


def test_preserve_exact_version_and_real_xml_locations():
    result = article_mentions(ARTICLE, ACC, "PMC99")
    assert result["mention_count"] == 2
    p, row = result["first_mentions"]
    assert p["locator"] == "Data Records" and "deposited" in p["excerpt"] and "Alternate" not in p["excerpt"]
    assert row["locator"] == "Table 3, row 1" and row["source_url"].endswith("#t1")
    with pytest.raises(ValueError, match="PMCID"):
        article_mentions(ARTICLE, ACC, "PMC100")


def test_distinct_search_routes_truncation_and_independent_failures():
    class Client:
        def get(self, url, params, xml=False):
            if xml:
                return ARTICLE
            if params["query"].startswith("ACCESSION_ID"):
                raise OSError("unavailable")
            return {
                "hitCount": 7,
                "resultList": {
                    "result": [{"source": "MED", "id": "55", "pmid": "55", "pmcid": "PMC99", "isOpenAccess": "Y"}]
                },
            }

        def search_ids(self, query, **kwargs):
            assert query == f'"{ACC}"[SI]' and kwargs["db"] == "pubmed"
            return {"count": "1", "idlist": ["55"]}

    errors = {}
    result = scholarly_search(Client(), ACC, 1, 1, errors)
    assert result["searches"]["europe_pmc_text"]["truncated"]
    assert "hit_count" not in result["searches"]["europe_pmc_accession"]
    assert set(errors) == {"europe_pmc_accession"}
    assert len(result["candidates"]) == 1
    candidate = result["candidates"][0]
    assert candidate["routes"] == ["europe_pmc_text", "pubmed_secondary_source"]
    assert candidate["full_text"]["mention_count"] == 2


def test_distinguish_misses_preprints_and_unread_articles():
    class Client:
        def get(self, url, params, xml=False):
            assert not xml
            rows = (
                []
                if params["query"].startswith("ACCESSION_ID")
                else [{"source": "PPR", "id": "PPR123", "title": "Preprint", "isOpenAccess": "N"}]
            )
            return {"hitCount": len(rows), "resultList": {"result": rows}}

        def search_ids(self, query, **kwargs):
            return {"count": "0", "idlist": [], "errorlist": {"phrasesnotfound": [ACC]}}

    errors = {}
    result = scholarly_search(Client(), ACC, 5, 0, errors)
    assert not errors and result["searches"]["europe_pmc_accession"]["hit_count"] == 0
    assert result["searches"]["pubmed_secondary_source"]["index_messages"]
    assert result["candidates"][0]["source"] == "PPR" and "full_text" not in result["candidates"][0]


def test_snapshot_updates_never_transfer_clearance_or_pair_gca_gcf(tmp_path):
    old, new = tmp_path / "before.tsv", tmp_path / "after.tsv"
    a2 = ACC[:-1] + "2"
    refseq = ACC.replace("GCA", "GCF")

    def summary(path, rows):
        with path.open("w") as stream:
            stream.write("# Notes\n# assembly_accession\tversion_status\tbioproject\tseq_rel_date\n")
            for acc, status in rows:
                stream.write(f"{acc}\t{status}\tPRJNA1\t2020/01/01\n")

    summary(old, [(ACC, "latest"), (refseq, "latest")])
    summary(new, [(ACC, "replaced"), (a2, "latest")])
    db = sqlite3.connect(":memory:")
    load(db, [old], "before")
    load(db, [new], "after")
    events = {e["accession"]: e for e in changes(db)}
    assert events[ACC]["higher_version_in_snapshot"] == a2
    assert events[ACC]["changed_fields"]["version_status"] == ["latest", "replaced"]
    assert events[a2]["previous_version_in_snapshot"] == ACC
    assert events[refseq]["event"] == "absent_from_snapshot" and "higher_version_in_snapshot" not in events[refseq]
    summary(new, [(ACC, "latest"), (ACC, "suppressed")])
    with pytest.raises(ValueError, match="Conflicting"):
        load(sqlite3.connect(":memory:"), [new], "after")


def test_supplement_returns_cell_locator_without_other_row_content(tmp_path):
    path = tmp_path / "table.csv"
    with path.open("w", newline="") as stream:
        csv.writer(stream).writerows(
            [["Assembly", "Note"], [ACC + "1", "reference"], [f"alternate ({ACC})", "private scratch note"]]
        )
    result = locate(path, ACC)
    assert result["matches"] == [{"sheet": "", "row": 3, "column": 1}]
    assert len(result["sha256"]) == 64 and "scratch" not in json.dumps(result)


def test_export_review_uses_staged_content_and_keeps_matches_private(tmp_path):
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    p = tmp_path / "sample.tsv"
    p.write_text("review_marker_17\n" + ACC + "\n")
    subprocess.run(["git", "-C", str(tmp_path), "add", "sample.tsv"], check=True)
    p.write_text("changed after staging")
    (tmp_path / "untracked.tsv").write_text("review_marker_17")
    result = review(tmp_path, ["review_marker_17"])
    assert result["staged_files"] == 1
    assert result["findings"] == [
        {"path": "sample.tsv", "review": ["matched_private_term", "review_accession_selection"]}
    ]
    assert "review_marker_17" not in json.dumps(result)


def test_workbook_searches_nonactive_sheet_and_preserves_build_suffix(tmp_path):
    from openpyxl import Workbook

    path = tmp_path / "sheets.xlsx"
    book = Workbook()
    book.active.append([ACC + "1"])
    sheet = book.create_sheet("Alternate")
    sheet.append(["Build", "GenBank"])
    sheet.append(["alternate", ACC])
    book.save(path)
    assert locate(path, ACC)["matches"] == [{"sheet": "Alternate", "row": 2, "column": 2}]


def test_transient_entrez_errors_in_old_cache_are_retried(tmp_path, monkeypatch):
    import hashlib

    import pilot_publication_links as pilot

    url, params = "https://example.org/links", {"id": "12"}
    client = pilot.Client(tmp_path)
    key = hashlib.sha256(json.dumps([url, params], sort_keys=True).encode()).hexdigest()
    path = client.cache / (key + ".json")
    error = {"ERROR": "link service unavailable", "linksets": []}
    path.write_text(json.dumps(error))
    responses = iter([error, {"linksets": [{"ids": ["12"]}]}])

    class Reply:
        def raise_for_status(self):
            pass

        def json(self):
            return next(responses)

    monkeypatch.setattr(pilot.time, "sleep", lambda _: None)
    monkeypatch.setattr(client.session, "get", lambda *a, **kw: Reply())
    assert client.get(url, params)["linksets"] == [{"ids": ["12"]}]
    assert "ERROR" not in json.loads(path.read_text())
    assert client.get(url, params)["linksets"]


def test_no_europe_pmc_query_for_unverified_version():
    from find_assembly_papers import search

    class Client:
        def search_ids(self, query, **params):
            return {"count": "0", "idlist": []}

        def summaries(self, ids):
            return {}

        def get(self, *args, **kwargs):
            pytest.fail("Unverified accession sent to an external literature index")

    result = search(Client(), ACC)
    assert result["scholarly_literature"] is None and "assembly_identity" in result["search_errors"]
