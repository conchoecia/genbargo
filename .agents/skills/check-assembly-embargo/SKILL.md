---
name: check-assembly-embargo
description: Check third-party genome-wide publication priority for requested public assembly versions. Reuse dated decisions and investigate unresolved builds for BioProject policies, release notices, producer publications and policy deadlines.
---

The registry covers third-party genome-wide publication using the assembly. Evaluate raw-read use, annotations or other purposes separately. The routine eukaryote index contains dated decisions and separate, source-located policy and paper evidence. Scope each run to the versions the user is considering building.

Routine review covers Eukaryota (NCBI taxid 2759) at Chromosome or Complete Genome level, including previous assembly versions. Check the exact version against the bundled inventory or public lineage and level before reusing a clearance. Known viral, bacterial, archaeal, contig and scaffold builds receive `not_assessed` with `outside_routine_scope`. An unverified scope also receives `not_assessed`, with `scope_unverified`. On a snapshot miss, an online run can verify membership at NCBI before any BioProject or literature search.

1. If a local decision report is available, import it using the date it was evaluated. Include holds and unresolved rows so a later review can supersede an earlier clearance. The default registry is private to the local user, under the user state directory (`genbargo/decisions.sqlite`). Use `--registry PATH` to select another database. Keep target lists and optional HTTP caches outside the checkout in a private directory.

   ```sh
   python scripts/check_requested_assemblies.py import-report "$report" --evaluated-on "$report_date"
   ```

2. Run the lookup on the requested TSV (`Assembly Accession` column) or one accession per line. Use `--offline` to plan an entirely local run. The default uses the compact decisions in the checkout. For detailed evidence, `python scripts/evidence_snapshots.py fetch eukaryote` caches the matching public release for subsequent offline checks. A private reviewed hold remains active until it is resolved. Use `--evidence-index PATH` for another local copy. With network access the command uses Python and `requests` to search only unresolved public builds in NCBI and Europe PMC. The literature packet includes source-located accession mentions when open article text is available. Supplying a fresh HTTP cache starts a new snapshot. `--recheck` also investigates previously cleared builds, for example after a correction or new policy notice.

   ```sh
   python scripts/check_requested_assemblies.py check --targets "$targets" --as-of "$evaluation_date"
   ```

3. When reading NCBI BioProject XML, a TopAdmin link whose ProjectIDRef identifies the current project names its parent in Hierarchical/MemberID. Starting at an umbrella, links whose ProjectIDRef names another project can be children. Confirm the accession when following each parent. This also applies to exchanged ENA projects. Recheck inherited archive notices from older runs if the relationship to the build is unclear.

   Inspect `last_evaluation.origin`, the evaluation date, and the source. For a public batch annotation, the `policy_evidence` view identifies each direct BioProject, parent project and BioSample. Explicit open-deposition declarations can confirm the named policy. For a species project, verify the child-to-parent link, matching NCBI taxon, and wording that explicitly covers generated assemblies. The evidence index records these links in `species_assembly_declarations`. A generic policy citation can persist after a dated release. Reuse `reused_clearance` with its basis, source and evaluation date. For `needs_review`, inspect the Assembly description, the linked GenBank and RefSeq BioProjects, linked umbrella projects and BioSample comments/attributes. Each matching field has a public locator. The private registry retains the separate source observations in `genbargo_policy_checks` with the first and last times those results were observed locally; repeated identical results share a row. Read the full record and linked producer policy when context or a historical revision matters. If a field is empty, a keyword query has no hits, or the record was unavailable, carry that uncertainty forward. Entries marked `partial_search` or `search_failed` remain open.

4. Establish what the notice covers: this assembly version, the specimen’s raw reads, an annotation, a particular analysis or the wider project. Record the original notice and any subsequent producer release as separate evidence. Compare the applicable policy version with a dated release explicitly covering this build, a qualifying producer publication, or a deadline whose inputs are documented. VGP assigns genomes started before May 1, 2024 to its 2018 policy and genomes started on or after that date to its revised policy. Check the start date separately from the public assembly release date, and record a missing boundary date when it affects the decision. For a direct notice giving a period from GenBank release, look up the precise GenBank version and deposit date, including when the requested version is RefSeq. Check producer publications, annotation timing, and additional terms before recording an end date. A database edit date, elapsed time by itself, or an unchanged link to a VGP policy cannot establish the effective release date. When the target and conditions match, a documented release can settle an older generic notice. Keep contradictory terms that genuinely cover the same material unresolved.

For a surveyed initiative, check the [implemented rules and evidence format](../../../embargo_policies/additional_embargo_policies.md#using-the-rules). Identify the agreement, exact assembly version, reserved analysis and triggering event. Distinguish an archive deposit, consortium freeze, portal release, named manuscript and removal of a specific notice. Record the public source and row, field or section for each independent condition. A dated producer preprint qualifies where the governing policy recognizes it. Use `genbargo filter --initiative-evidence events.tsv` to test new evidence locally. Keep individual permissions local and require public, general release evidence for a reusable clearance.

5. Record the reviewed outcome for the next run. For a producer's explicit release, supply its effective date and the public field, table or section tying it to the exact build and use. Use `held` or `unresolved` without `--lifted-on` when appropriate. For a publication- or clock-based decision, import the policy evaluator’s dated report. A review takes precedence over an import for the same build and evaluation day. A later evaluation supersedes either.

   ```sh
   python scripts/check_requested_assemblies.py record-review "$accession" released \
     --evaluated-on "$evaluation_date" --lifted-on "$release_date" \
     --policy "$policy" --source "$public_source_url" --locator "$evidence_locator"
   ```

The Canada lynx is a public scope example. Its GenBank BioProject names a release in April 2021, while the BioSample comment describes a publication embargo on the raw data. Compare the source text before applying either to an intended use. [GenBank BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA489107/) · [BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN09948483/) · [VGP policy history](https://vertebrategenomesproject.org/data-use-policies)

Keep private target selections and any correspondence local. For online checks, send only known public accession and archive identifiers. When the choice of taxa itself is sensitive, use the offline mode and public bulk downloads. A historical as-of query can surface present-day metadata for review; check when the underlying evidence became available before backdating a decision.
