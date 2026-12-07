---
name: refresh-assembly-index
description: Refresh a dated NCBI assembly inventory or compare snapshots for new versions, changed records, and replacements. Use when maintaining archive coverage or selecting changed builds for review.
---

For Genbargo’s routine inventory, fetch the public descendants of NCBI taxid 2759 at Chromosome or Complete Genome level. The command uses the NCBI `datasets` CLI and Entrez Assembly to refresh exact GCA/GCF versions. It retains both reported levels and the Entrez record ID where available. Use a new cache per dated snapshot. To annotate the entire public cohort, run `python scripts/build_eukaryote_annotations.py "$work" --date "$snapshot_date"` after refreshing the inventory. It checks the source sets against the packaged snapshot, retains public source locators and produces a decision row for each exact version. Typical downstream runs reuse the resulting decisions and concentrate new searches on requested builds. See `docs/eukaryote_annotations.md`.

```sh
python scripts/refresh_eukaryote_inventory.py --cache "$cache_dir" --date "$snapshot_date"
```

Choose the archive and taxonomic scope of the existing inventory. For archive-wide work use the assembly summaries from the NCBI Genomes FTP service. Obtain matching GenBank and RefSeq *current and historical* files when that is the promised coverage. Full archives can be large. A requested build lookup can run against the current inventory without downloading the archive. [NCBI Genomes FTP](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/) · [NCBI assembly summaries](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/)

Keep each complete download in its own dated directory. Record the URLs, scope, retrieval times, SHA-256 digests and row counts. Verify the requested files finished and compare their headers and counts with the previous snapshot. Keep the previous inventory usable while building the next one.

From the repository root, compare like-for-like input sets. The helper reads plain or gzip-compressed Assembly summary files, indexes them on temporary disk, writes one change per JSON line, and sends totals to standard error. Here the two shell arrays contain the paths for the corresponding dates.

```bash
python scripts/compare_assembly_snapshots.py --before "${old_files[@]}" --after "${new_files[@]}" > "$private_delta"
```

- Keep an individual record per exact GCA or GCF version. The output reports a higher version in the same accession series when present. Check the archive's version status, history and any replacement link before assigning a successor. Track paired RefSeq and GenBank records individually.
- Investigate records that disappear. Check for a scope change, truncated download, suppression or a replacement under a different accession. Keep historical evidence attached to its original build. A changed archive record can prompt a fresh policy or paper review. A new version needs its own decision.
- If rebuilding the bundled animal SQLite index, use its documented snapshot builder when present. Check integrity, old and new coverage totals, preserved evidence locators and a small sample of version transitions before replacing an index. Publish shared archive evidence through the review workflow. Keep the intersection with a private target list local. See `docs/animal_publications.md` in checkouts that bundle the index.
