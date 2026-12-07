---
name: review-public-export
description: Review a Genbargo contribution for private target lists, reviewer data, credentials and evidence redistribution rights before sharing a public patch or dataset.
---

Work locally. Identify exactly which tracked changes, commits, PR description and generated assets would be public. Inspect the staged patch for an upcoming commit. Before pushing a branch also inspect each outgoing commit, including author metadata, messages, deleted material and file names.

```sh
python scripts/review_staged_export.py
git diff --cached --stat
git diff --cached
git log --format=fuller --stat "$base"..HEAD
git log -p "$base"..HEAD
```

The helper reads staged Git blobs, reports paths and finding types, and exits with status 1 when a file needs inspection. Use `--private-terms FILE` for a local list of sensitive strings held outside the checkout. Its scope is the staged snapshot. A clear result still requires reviewing selection criteria, redistribution rights and outgoing history.

For evidence tables, review the released columns and how the *rows were selected*. A list of public accessions can disclose a private build plan. Use a reproducible public selection criterion or share independently sourced evidence with permission. Keep local decisions, target lists, unpublished sample aliases, correspondence and private notes outside the public contribution. Check paths, credentials, institution-specific hosts and identifying examples in code, fixtures, logs, links and PR text. Keep suspected secret values out of the review summary.

For SQLite and compressed data, inspect the uncompressed schema, tables and values. Build the release from an explicit set of public columns and rows in a fresh database. Removing private rows from a working database can leave content in free pages or journals. Exclude caches and database sidecar files. Check workbook hidden sheets, notes and properties, and embedded document metadata if present.

Trace publication links and locators back to public sources. Check reuse rights and credit for any excerpt, image or redistributed supplement. A DOI, table identifier and independently worded factual description often suffice. Inspect the final staged artifact after regenerating it.

Return a local summary naming the files reviewed, unresolved disclosures and any fields removed. This review does not itself publish the patch or send the review notes anywhere.

For a compressed SQLite or TSV export, inspect the decompressed fields as well as the staged blob. A passage from a public article can include an author-specific filesystem path or an embedded credential. Omit that excerpt and retain the paper identifier, evidence role, and public locator.
