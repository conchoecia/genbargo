# genbargo

[![ci](https://github.com/conchoecia/genbargo/actions/workflows/ci.yml/badge.svg)](https://github.com/conchoecia/genbargo/actions/workflows/ci.yml)
[![weekly dashboard](https://github.com/conchoecia/genbargo/actions/workflows/weekly.yml/badge.svg)](https://github.com/conchoecia/genbargo/actions/workflows/weekly.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**genbargo** checks publication priority for third-party genome-wide analyses of public assemblies. Each versioned accession receives a status, decision basis and supporting evidence. The tool checks project membership, dated policy terms and papers that present the build. Missing evidence goes to review.

The filter handles VGP, Sanger 25, Darwin Tree of Life, Aquatic Symbiosis Genomics and DNA Zoo, and flags affiliate terms for review. The VGP policy changed on May 1, 2024 according to when work on the genome started. A public deposit before the cutoff establishes the older cohort. Later deposits sometimes need a start date. [Policy history and input fields](embargo_policies/README.md)

The offline publication lookup covers **4,451 exact versions** with producer journal approvals, each with a DOI, publication date and evidence locator. It also covers 739 exact builds from producer preprints, including 426 HPRC2 builds. When a build has both, the publication builder prefers the journal record. [Initiative journal approvals](assembly_specifications/initiative_journal_approvals.tsv) · [Eukaryote journal approvals](assembly_specifications/eukaryote_journal_approvals.tsv) · [Earlier animal approvals](assembly_specifications/animal_journal_approvals.tsv) · [Original journal approvals](assembly_specifications/publication_approvals.tsv)

The source tables include exact ENA declarations for the 55 bundled Sanger builds, curated producer papers and the VGP Phase I accession supplement. Pass a Chrombase validation table with `--citation-claims assembly_claims.tsv` to display additional producer and reuse candidates. [Publication evidence and refresh commands](docs/publication_curation_handoff.md)

The additional initiative rules cover HPRC, Bat1K, GBB, Squalomix, CCGP, plant projects and individual depositors. Use `--initiative-evidence` to evaluate additional dated, version-specific events such as a producer release or data freeze. [Rules and evidence format](embargo_policies/additional_embargo_policies.md#using-the-rules)

## Install

```bash
git clone https://github.com/conchoecia/genbargo.git
cd genbargo
conda env create -f environment.yml   # pandas, biopython, ete4, ncbi-datasets-cli, ...
conda activate genbargo
```

Or, into an existing environment: `pip install -e .` (the NCBI `datasets` /
`dataformat` binaries, needed only for `scrape`, come from `ncbi-datasets-cli`).

## Routine review scope

Genbargo covers public **eukaryotic** assemblies at NCBI’s **Chromosome** or **Complete Genome** level, with an exact accession version for every decision. The December 7, 2026 inventory contains **24,147 distinct GenBank and RefSeq versions**, including 9,754 non-animal versions. Entrez returned 22,258 Assembly records (20,757 Chromosome and 1,501 Complete Genome) and their exact accession aliases. NCBI Datasets returned 23,460 exact versions, including three absent from the Entrez results. The inventory keeps the level from each source, the Entrez record ID where available, the taxid, the organism and the snapshot date. An inventory entry establishes eligibility for review. Publication and policy decisions require separate evidence. [Download the inventory](assembly_specifications/eukaryote_inventory.tsv.gz)

The December 7 annotation pass recorded **6,955 cleared versions, 20 currently embargoed and 17,172 requiring review**. There is a verified producer journal paper for 2,645 versions and a producer preprint alone for 713. The compact table contains every decision. The SQLite index includes paper and policy evidence, source URLs and record-level gaps. [Dated decisions](assembly_specifications/eukaryote_annotations.tsv.gz) · [Evidence downloads](docs/eukaryote_annotations.md#download-the-evidence) · [Query and refresh instructions](docs/eukaryote_annotations.md)

A fresh clone can check archived decisions offline. For full paper and policy evidence, run `python scripts/evidence_snapshots.py fetch eukaryote`. This verifies and caches the gzip archive pinned to this checkout. The full animal publication index is available with `fetch animal`. [Dated evidence releases](https://github.com/conchoecia/genbargo/releases)

Viral, bacterial, archaeal, contig and scaffold builds are outside routine review. The requested-build checker returns `not_assessed` before policy or literature searches for a known exclusion. An accession missing from the snapshot can be newly submitted. An online run checks its exact identity and cohort at NCBI. An offline run without sufficient metadata reports `scope_unverified`. A scope exclusion or an unverified scope carries no embargo clearance. Existing animal evidence remains available for historical and explicit literature queries.

## Check a list of proposed builds

From the checkout, pass the exact versions you plan to use. Each run checks the bundled dated decisions and your local reviews first. Online searches require Python and `requests` and look up versions that still need evidence. Add `--offline` to use the available local records. You can also import a dated Genbargo report.

```bash
python scripts/check_requested_assemblies.py check --targets "$targets"
# Optional import of a previous local review
python scripts/check_requested_assemblies.py import-report "$report" --evaluated-on "$report_date"
```

The [embargo review skill](.agents/skills/check-assembly-embargo/SKILL.md) explains how to assess an old BioProject notice, record a release and keep the target list private. The [paper search](.agents/skills/find-assembly-papers/SKILL.md) and [paper review](.agents/skills/review-assembly-paper/SKILL.md) skills cover producer publications and their evidence.

Searches for an unresolved assembly also query Europe PMC full text and indexed accession IDs, and PubMed’s Secondary Source ID field. Results include article identifiers, the route that found each paper, and exact-version passages from available open articles. Three additional skills cover [archive refresh](.agents/skills/refresh-assembly-index/SKILL.md), [supplementary tables and haplotypes](.agents/skills/review-assembly-supplement/SKILL.md), and [public-export review](.agents/skills/review-public-export/SKILL.md).

## Usage

```bash
# End-to-end (what the weekly Action runs): scrape -> annotate -> dashboard
genbargo all --config genbargo.config.yaml

# Or step by step:
genbargo scrape --outdir input                        # 2759 = Eukaryota
genbargo filter -t input/2759_YYYYMMDD.tsv -c -d output
```

`genbargo filter` is also available as the backward-compatible script
`filter_assemblies.py` (same flags: `-t -c -p -d -r -n`).

Key outputs

- `dashboard/README.md` — the human-readable dashboard (+ `all.tsv`, `embargoed.tsv` and `review.tsv`).
- `output/<prefix>_{all,embargoed,notembargoed}_<date>.tsv` — full spreadsheets.
- `output/<prefix>_report_<date>.txt` — text summary.

## Automation

A weekly [GitHub Action](.github/workflows/weekly.yml) regenerates the dashboard
from fresh NCBI data and opens a pull request with the summary. The full tables are generated by the same command locally. When the repository disables PR creation by Actions, the workflow leaves a link in the run summary to open the dashboard PR. Set the repository secrets
`ENTREZ_EMAIL` (required by NCBI) and, optionally, `NCBI_API_KEY` (higher Entrez
rate limit). Configure the scraped taxon and other options in
[`genbargo.config.yaml`](genbargo.config.yaml).

## Development

```bash
pip install -e ".[dev]"
pytest          # embargo-date logic (uses a pinned "today")
ruff check genbargo tests
```

## License

MIT — see [LICENSE](LICENSE). If you use genbargo, please cite it
([CITATION.cff](CITATION.cff)).

Use `filter_assemblies.py --as-of YYYY-MM-DD` or `genbargo filter --as-of YYYY-MM-DD` to evaluate a dated metadata snapshot. The date governs both the policy calculation and output filenames. Archive the input metadata, policy revision and publication evidence used for each run. Entries in the automatic publication cache are curation candidates. For express publication under a VGP policy, add the exact assembly accession.version, publication date, DOI or PMID, and title to the reviewed manual table. A missing date, a future publication, or a link found only in the automatic cache cannot lift an embargo.

An online publication refresh retries negative lookups after 30 days. Previously identified papers remain available for review in the publication cache.

## Citing genbargo

If you use `genbargo` in your work, please cite the following paper:

> Schultz, D.T., Blümel, A., Destanović, D., Sarigol, F., & Simakov, O. (2026).
> Topological mixing and irreversibility in animal chromosome evolution.
> *Science Advances*, **12**(34), eadz5561.
> [https://doi.org/10.1126/sciadv.adz5561](https://doi.org/10.1126/sciadv.adz5561)

See also [`CITATION.cff`](CITATION.cff).
