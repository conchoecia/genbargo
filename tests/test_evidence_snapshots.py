import gzip
import hashlib
import io
import json
import sqlite3
import sys
from datetime import date
from pathlib import Path
from types import SimpleNamespace

import pytest

from genbargo import annotations, scope

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_requested_assemblies as checker  # noqa: E402
import evidence_snapshots as assets  # noqa: E402


def test_fresh_clone_uses_compact_and_an_empty_cache(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    monkeypatch.setattr(assets, "urlopen", lambda *a, **kw: pytest.fail("Unexpected network request"))
    monkeypatch.setattr(checker, "open_index", lambda *a: pytest.fail("Unexpected SQLite evidence lookup"))
    records = annotations.snapshot()
    assert records.keys() == scope.inventory()
    assert assets.sha256(assets.COMPACT) == assets.entry("eukaryote")["compact_sha256"]
    open_acc = next(acc for acc, row in records.items() if row["status"] == "Not Embargoed")
    pending = next(acc for acc, row in records.items() if row["status"] == "Embargo Ambiguous")
    today = date.fromisoformat(records[open_acc]["evaluated_on"])
    args = SimpleNamespace(as_of=today, recheck=False, offline=True, evidence_index=None)
    with sqlite3.connect(":memory:") as db:
        db.row_factory = sqlite3.Row
        db.execute(checker.SCHEMA)
        assert checker.run(db, [open_acc, pending], args) == 0
    cleared, unresolved = map(json.loads, capsys.readouterr().out.splitlines())
    assert cleared["action"] == "reused_clearance"
    assert cleared["last_evaluation"]["source"] == records[open_acc]["source"]
    assert unresolved["last_evaluation"]["status"] == records[pending]["status"]
    assert unresolved["action"] == "needs_search" and unresolved["evidence_index_status"] == "not_cached"
    assert not any(tmp_path.iterdir())


def test_fetch_verifies_and_reuses_pinned_bytes(tmp_path, monkeypatch):
    archive = gzip.compress(b"example evidence")
    digest = hashlib.sha256(archive).hexdigest()
    manifest = {"tag": "evidence-2026-12-07", "sha256": digest, "bytes": len(archive)}
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    monkeypatch.setattr(assets, "entry", lambda kind: manifest)
    path = assets.cache_path("animal", manifest)
    assert assets.snapshot("animal") is None

    def respond(url, timeout):
        assert url.endswith("/evidence-2026-12-07/animal_publications.sqlite.gz")
        return io.BytesIO(archive)

    monkeypatch.setattr(assets, "urlopen", respond)
    assert assets.snapshot("animal", download=True) == path
    monkeypatch.setattr(assets, "urlopen", lambda *a, **kw: pytest.fail("Unexpected second download"))
    assert assets.snapshot("animal", download=True).read_bytes() == archive
    broken = bytes(len(archive))
    path.write_bytes(broken)
    with pytest.raises(ValueError, match="Invalid cached archive"):
        assets.snapshot("animal")
    monkeypatch.setattr(assets, "urlopen", lambda *a, **kw: io.BytesIO(broken))
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        assets.snapshot("animal", download=True)
    assert list(path.parent.iterdir()) == [path] and path.read_bytes() == broken
    monkeypatch.setattr(assets, "urlopen", respond)
    assert assets.snapshot("animal", download=True).read_bytes() == archive


def test_pin_preserves_other_cohort_and_uses_new_tags_for_revisions(tmp_path, monkeypatch):
    monkeypatch.setattr(assets, "DATA", tmp_path)
    monkeypatch.setattr(assets, "COMPACT", tmp_path / "compact.tsv.gz")
    assets.COMPACT.write_bytes(gzip.compress(b"test decisions"))
    (tmp_path / assets.FILENAMES["eukaryote"]).write_bytes(gzip.compress(b"evidence"))
    for kind in assets.FILENAMES:
        assets.manifest_path(kind).write_text("{}")
    assets.pin("eukaryote", tmp_path, "evidence-2026-12-07")
    assert assets.entry("animal") == {}
    saved = assets.entry("eukaryote")
    assert saved["compact_sha256"] == assets.sha256(assets.COMPACT)
    assets.pin("eukaryote", tmp_path, saved["tag"])
    (tmp_path / assets.FILENAMES["eukaryote"]).write_bytes(gzip.compress(b"revised evidence"))
    with pytest.raises(ValueError, match="new tag"):
        assets.pin("eukaryote", tmp_path, saved["tag"])
    assert assets.entry("eukaryote") == saved
    assets.pin("eukaryote", tmp_path, saved["tag"] + "-r2")
    assert assets.entry("eukaryote")["sha256"] != saved["sha256"]
