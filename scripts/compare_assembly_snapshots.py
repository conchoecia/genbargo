"""Compare two matching sets of NCBI Assembly summary files without loading the archive into memory."""

import argparse
import csv
import gzip
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from find_assembly_papers import version

FIELDS = (
    "version_status",
    "bioproject",
    "biosample",
    "taxid",
    "asm_name",
    "seq_rel_date",
    "gbrs_paired_asm",
    "paired_asm_comp",
    "excluded_from_refseq",
    "asm_not_live_date",
)


def load(db, paths, table):
    db.execute(f"CREATE TABLE {table}(acc TEXT PRIMARY KEY, base TEXT, ver INTEGER, metadata TEXT) WITHOUT ROWID")
    for path in paths:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
            for line in stream:
                header = line.lstrip("# ").rstrip("\r\n").split("\t")
                if header[0] == "assembly_accession":
                    break
            else:
                raise ValueError(f"No Assembly summary header in {path.name}")
            if not set(("version_status", "bioproject", "seq_rel_date")).issubset(header):
                raise ValueError(f"Missing Assembly summary columns in {path.name}")
            reader = csv.DictReader(stream, fieldnames=header, delimiter="\t")
            for row in reader:
                acc = version(row["assembly_accession"])
                if None in row or any(row[k] is None for k in header):
                    raise ValueError(f"Incomplete or malformed row for {acc}")
                base, ver = acc.split(".")
                values = json.dumps({k: row[k] for k in FIELDS if k in row}, sort_keys=True)
                try:
                    db.execute(f"INSERT INTO {table} VALUES(?,?,?,?)", (acc, base, int(ver), values))
                except sqlite3.IntegrityError:
                    if db.execute(f"SELECT metadata FROM {table} WHERE acc=?", (acc,)).fetchone()[0] != values:
                        raise ValueError(f"Conflicting rows for {acc} in the same snapshot") from None
    if not db.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone():
        raise ValueError(f"The {table} snapshot is empty")
    db.execute(f"CREATE INDEX {table}_versions ON {table}(base,ver)")


def changes(db):
    for acc, base, ver, previous, current in db.execute("""
        SELECT a.acc,a.base,a.ver,b.metadata,a.metadata FROM after a LEFT JOIN before b USING(acc)
            WHERE b.metadata IS NULL OR b.metadata!=a.metadata
        UNION ALL
        SELECT b.acc,b.base,b.ver,b.metadata,NULL FROM before b LEFT JOIN after a USING(acc) WHERE a.acc IS NULL
        ORDER BY 1"""):
        before, after = (json.loads(value) if value is not None else {} for value in (previous, current))
        status = "added" if not before else "absent_from_snapshot" if not after else "metadata_changed"
        event = {
            "accession": acc,
            "event": status,
            "changed_fields": {k: [before.get(k), after.get(k)] for k in FIELDS if before.get(k) != after.get(k)},
        }
        if after and not before:
            earlier = db.execute(
                "SELECT acc FROM before WHERE base=? AND ver<? ORDER BY ver DESC LIMIT 1", (base, ver)
            ).fetchone()
            if earlier:
                event["previous_version_in_snapshot"] = earlier[0]
        if before:
            later = db.execute(
                "SELECT acc FROM after WHERE base=? AND ver>? ORDER BY ver LIMIT 1", (base, ver)
            ).fetchone()
            if later:
                event["higher_version_in_snapshot"] = later[0]
        yield event


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", nargs="+", type=Path, required=True, help="previous summary file(s), optionally gzip")
    p.add_argument("--after", nargs="+", type=Path, required=True, help="new file(s) for the same archive scope")
    args = p.parse_args()
    counts = {}
    with TemporaryDirectory() as tmp, closing(sqlite3.connect(Path(tmp) / "comparison.sqlite")) as db:
        load(db, args.before, "before")
        load(db, args.after, "after")
        for event in changes(db):
            counts[event["event"]] = counts.get(event["event"], 0) + 1
            print(json.dumps(event))
        print(
            json.dumps(
                {
                    "counts": counts,
                    "before": db.execute("SELECT count(*) FROM before").fetchone()[0],
                    "after": db.execute("SELECT count(*) FROM after").fetchone()[0],
                }
            ),
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
