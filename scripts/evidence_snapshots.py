"""Fetch or pin a dated Genbargo SQLite release asset."""

import argparse
import hashlib
import json
import os
import re
import shutil
from http.client import HTTPException
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
COMPACT = ROOT / "assembly_specifications/eukaryote_annotations.tsv.gz"
FILENAMES = {"animal": "animal_publications.sqlite.gz", "eukaryote": "eukaryote_annotations.sqlite.gz"}
RELEASES = "https://github.com/conchoecia/genbargo/releases/download"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def manifest_path(kind):
    return DATA / FILENAMES[kind].replace(".sqlite.gz", ".json")


def entry(kind):
    return json.loads(manifest_path(kind).read_text())


def cache_path(kind, spec):
    cache = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(cache) / "genbargo" / "evidence" / spec["sha256"] / FILENAMES[kind]


def verified(path, spec):
    return path.stat().st_size == spec["bytes"] and sha256(path) == spec["sha256"]


def snapshot(kind, *, download=False):
    """Return the matching local gzip archive, or None on an offline cache miss."""
    spec = entry(kind)
    if kind == "eukaryote" and sha256(COMPACT) != spec["compact_sha256"]:
        raise ValueError("The evidence manifest and compact decision table describe different snapshots")
    path = cache_path(kind, spec)
    if path.is_file():
        if verified(path, spec):
            return path
        if not download:
            raise ValueError(f"Invalid cached archive. Run: python scripts/evidence_snapshots.py fetch {kind}")
    if not download:
        return None
    path.parent.mkdir(parents=True, exist_ok=True)
    url = f"{RELEASES}/{spec['tag']}/{FILENAMES[kind]}"
    with NamedTemporaryFile(dir=path.parent, delete=False) as dest:
        partial = Path(dest.name)
    try:
        with urlopen(url, timeout=90) as src, partial.open("wb") as dest:
            shutil.copyfileobj(src, dest, length=1024 * 1024)
        if not verified(partial, spec):
            raise ValueError(f"Size or SHA-256 mismatch for {url}")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)
    return path


def pin(kind, directory, tag):
    """Record one locally built archive; preserve the other cohort's published snapshot."""
    if not re.fullmatch(r"evidence-\d{4}-\d{2}-\d{2}(?:-r[1-9]\d*)?", tag):
        raise ValueError("Use a dated evidence-YYYY-MM-DD tag, optionally followed by -rN")
    path = directory / FILENAMES[kind]
    record = {"tag": tag, "sha256": sha256(path), "bytes": path.stat().st_size}
    if kind == "eukaryote":
        candidate = directory / COMPACT.name
        if sha256(candidate) != sha256(COMPACT):
            raise ValueError("The built decision table does not match the repository's compact table")
        record["compact_sha256"] = sha256(candidate)
    manifest = manifest_path(kind)
    old = entry(kind)
    if old.get("tag") == tag and old != record:
        raise ValueError("Use a new tag for a revised snapshot")
    with NamedTemporaryFile(dir=manifest.parent, delete=False) as dest:
        partial = Path(dest.name)
    try:
        partial.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
        partial.chmod(0o644)
        partial.replace(manifest)
    finally:
        partial.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    tasks = parser.add_subparsers(dest="task", required=True)
    get = tasks.add_parser("fetch", help="verify or download the pinned archive and print its local path")
    get.add_argument("kind", choices=FILENAMES)
    record = tasks.add_parser("pin", help="update the manifest for a built and published archive")
    record.add_argument("kind", choices=FILENAMES)
    record.add_argument("directory", type=Path, help="build output directory")
    record.add_argument("--tag", required=True)
    args = parser.parse_args()
    try:
        if args.task == "fetch":
            print(snapshot(args.kind, download=True))
        else:
            pin(args.kind, args.directory, args.tag)
    except (OSError, ValueError, HTTPException) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
