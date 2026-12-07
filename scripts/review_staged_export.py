"""Review staged Git blobs locally for possible private data. Emit finding types without matched content."""

import argparse
import json
import os
import re
import subprocess
from pathlib import Path

SENSITIVE = {
    "local_path_or_host": re.compile(
        r"(?:/(?:home|Users|Volumes|nas|media)/[\w.-]+/|[\w.-]+\.(?:ts\.net|local)\b)", re.I
    ),
    "possible_credential": re.compile(
        r"-----BEGIN [A-Z ]*PRIVATE KEY-----|\b(?:github_pat_|gh[pousr]_)[A-Za-z0-9_]{20,}|\bAKIA[A-Z0-9]{16}\b"
    ),
    "url_credentials": re.compile(r"https?://[^\s/:@]+:[^\s/@]+@"),
}
PRIVATE_FILE = re.compile(
    r"(?:^|/)(?:\.env(?:\..*)?|\.netrc|\.ssh|id_rsa|id_ed25519|decisions\.sqlite(?:-\w+)?|requests\.tsv|[^/]*(?:private[_-]targets|target[_-]list|reviewer[_-]notes)[^/]*)(?:/|$)",
    re.I,
)
ACCESSION_ONLY = re.compile(r"GC[AF]_\d{9}\.\d+")
SIZE_LIMIT = 5 * 1024 * 1024


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def review(repo, terms=()):
    root = Path(os.fsdecode(git(repo, "rev-parse", "--show-toplevel").rstrip(b"\n")))
    staged = git(root, "diff", "--cached", "--no-renames", "--name-only", "--diff-filter=ACMT", "-z")
    paths = [os.fsdecode(p) for p in staged.split(b"\0") if p]
    findings = []
    terms = [term.casefold() for term in terms if term]
    for index, name in enumerate(paths, 1):
        flags = set()
        if PRIVATE_FILE.search(name):
            flags.add("private_filename")
        entry = git(root, "ls-files", "--stage", "-z", "--", ":(literal)" + name)
        mode, blob, _ = entry.split(b" ", 2)
        if mode != b"100644" and mode != b"100755":
            flags.add("inspect_nonregular_entry")
            data = ""
        elif int(git(root, "cat-file", "-s", blob)) > SIZE_LIMIT:
            flags.add("inspect_large_artifact")
            data = ""
        else:
            raw = git(root, "cat-file", "blob", blob)
            try:
                if b"\0" in raw:
                    raise ValueError
                data = raw.decode("utf-8")
            except ValueError:
                flags.add("inspect_binary_artifact")
                data = ""
        if terms and any(term in (name + "\n" + data).casefold() for term in terms):
            flags.add("matched_private_term")
        flags.update(label for label, pattern in SENSITIVE.items() if pattern.search(name + "\n" + data))
        if data.startswith("version https://git-lfs.github.com/spec/"):
            flags.add("inspect_lfs_object")
        if name.lower().endswith((".tsv", ".csv", ".txt", ".list")):
            if any(ACCESSION_ONLY.fullmatch(line.strip()) for line in data.splitlines()):
                flags.add("review_accession_selection")
        if flags:
            hide_name = any(term in name.casefold() for term in terms) or any(
                p.search(name) for p in SENSITIVE.values()
            )
            findings.append({"path": f"(staged entry {index})" if hide_name else name, "review": sorted(flags)})
    return {"staged_files": len(paths), "findings": findings}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--private-terms", type=Path, help="optional private file with one literal per line")
    args = parser.parse_args()
    terms = args.private_terms.read_text(encoding="utf-8").splitlines() if args.private_terms else []
    result = review(Path.cwd(), terms)
    print(json.dumps(result, ensure_ascii=True))
    raise SystemExit(int(bool(result["findings"])))
