# Eukaryotic assembly annotations

The compressed decision table has one row per exact version in the dated routine inventory. The SQLite index retains multiple supporting observations per version. A producer paper can establish first presentation. A source that reserves additional uses can still require review. The evaluation concerns publication priority for third-party genome-wide analysis.

| Field or view | Interpretation |
| --- | --- |
| `routine_annotations` | Dated policy decision, basis, source, lift date where established, publication coverage and numbers of policy sources checked, unavailable and containing notices. |
| `coverage` | Strongest publication evidence available for each version. Journal and preprint rows identify producer evidence. Other rows describe candidates or an unsuccessful search for a candidate. |
| `publication_evidence` | One observation per version, paper, role, source and locator. Assembly and BioProject PubMed links, indexed accessions, article mentions, producer tables, deposition statements and supplement matches retain their own scopes. Selected licensed passages include credit. |
| `weighted_publication_evidence` | Adds a categorical weight to every observation. A producer claim, an exact-version mention, an Assembly link, a project or sample lead, and a taxon-title lead carry different evidentiary weight. |
| `policy_evidence` | Public record URL, relationship to the assembly, retrieval outcome, matching field, policy wording category and digest of the matched passage. A checked source with a null cue had no matching wording. Source identifiers distinguish NCBI Assembly, Datasets, BioProject and BioSample. The digest allows comparison of notices at different dates. |
| `initiative_followup_evidence` | Dated producer preprints, reviewed sequence matches and unresolved leads. For a sequence match, `published_accession` identifies the version supported by the cited publication. Each row retains its own source and locator. |
| `species_assembly_declarations` | Linked child BioProject, immediate parent and matched NCBI taxon. The parent explicitly includes assemblies generated for that species and declares the open policy in its Description. |
| `scholarly_batch_members` and `scholarly_batch_hits` | Europe PMC candidate pools, including preprints. Each pool came from a disjunction of several exact versions. Only a version-specific observation establishes a link to an individual assembly. |
| `metadata` | Collection date, inventory fingerprint and scope. |

For one version, use the requested-build checker. A later private review takes precedence, and an explicit private hold stays in place until reviewed. A known public clearance is reusable from its evaluation date. An unresolved version triggers the usual targeted searches.

```sh
python scripts/check_requested_assemblies.py check GCA_949782835.1 --offline
```

## Download the evidence

The checker reads dated decisions from the tracked compact table even with an empty cache. On an unresolved offline lookup, `evidence_index_status: not_cached` means the full evidence was unavailable locally. Run the fetch command once to use the full database offline. It prints the verified archive path under `$XDG_CACHE_HOME/genbargo/evidence/` (default `~/.cache/genbargo/evidence/`). The cache is keyed by SHA-256 so different checkout versions can coexist. Use `--evidence-index PATH` to explicitly select a plain or gzipped SQLite database, including an older download. [Pinned eukaryote archive](../data/eukaryote_annotations.json)

To inspect the evidence with SQLite, decompress the archive into your working directory.

```sh
archive=$(python scripts/evidence_snapshots.py fetch eukaryote)
gzip -dc "$archive" > "$work/eukaryote.sqlite"
sqlite3 "$work/eukaryote.sqlite" \
  "SELECT p.doi,e.evidence_type,e.role,e.scope,e.locator,e.source_url
   FROM publication_evidence e JOIN papers p USING(paper_id)
   WHERE e.accession='GCA_949782835.1' AND p.retracted=0;"
```

## Refresh

From a checkout with the curation dependencies and the NCBI `datasets` executable, run the following command against the inventory for the specified date. Use a separate work directory per collection. Run the archive refresh first when either source has changed. Keep the public cache or archive it separately to replay what the sources returned that day.

```sh
python scripts/evidence_snapshots.py fetch animal
python scripts/build_eukaryote_annotations.py "$work" --date "$snapshot_date"
```

The command checks Assembly and BioProject PubMed links, PubMed Secondary Source IDs, literal accession and indexed-accession searches in Europe PMC, PMC full text, genome-note journals and taxon names in PubMed titles. Grouped discovery returns a pool of articles. Assigning a paper to an assembly requires independent version-specific evidence or an archive link with its recorded scope. Inaccessible article bodies, unversioned references and unpublished assemblies can leave the producer unresolved.

When adjusting policy rules on the same snapshot, `--stage package` reuses the verified publication tables after checking their digests and the inventory date and fingerprint.

The policy scan checks Assembly metadata, linked and parent BioProjects, and BioSamples. Public exports retain field locators for policy notices. References to the DToL or AEGIS open release terms are evaluated against the named policy and the project declaration. The Anopheles Reference Genomes sentence releasing data "for reuse for any purpose upon deposition in ENA" is evaluated the same way, on the assembly's own project or on the PRJEB51690 umbrella. A species-level parent can establish the terms when it explicitly covers generated assemblies, its NCBI taxon matches, and the direct project is its recorded child. AEGIS asks users to respect sample-specific rights recorded on the deposit. Additional unverified wording remains available for scope review. A dated BioProject declaration that cites Rhie et al. can resolve a VGP assembly when its submitted-build table corroborates the exact version and any additional BioSample notice covers raw reads alone. An archive notice can concern reads, a specimen, or an umbrella consortium. [DToL release terms](https://www.darwintreeoflife.org/wp-content/uploads/2024/10/DToL-Open-Data-Release-Policy.docx_.pdf) · [AEGIS release terms](https://www.sanger.ac.uk/wp-content/uploads/AEGIS-Open-Data-Release-Policy.pdf)

A direct BioProject can give an explicit period from GenBank release. The decision table records a current hold when the version falls inside that period and the scoped records agree. For a RefSeq version the clock uses the identified GenBank version and its release date. Recheck at the anniversary for a producer paper, annotation or updated declaration. A general reference to Sanger’s data sharing policy leaves the project-specific publication terms open. Such a build is reported under that policy and stays in review until a producer paper or the project's own open terms settle it. Notices that point to the ERGA pilot policy or to Bat1K controlled use are reported under those policies. [VGP data use policy](https://vertebrategenomesproject.org/data-use-policies) · [Sanger data sharing policy](https://www.sanger.ac.uk/about/research-policies/open-access-science/) · [How each is decided](../embargo_policies/README.md#sanger-institutional-data-sharing-policy)

## Publish a snapshot

The builders leave the full gzip databases in their working directories. Commit the compact decisions, reviewed evidence tables and manifest changes through a pull request. Publish the gzip archive as a data-only GitHub Release asset. Use a new dated tag for each release, with a revision such as `evidence-2026-12-07-r2` for a same-day correction. A checkout pins each cohort independently.

For an eukaryote refresh, set `tag` to the new evidence tag, `source_commit` to the pushed commit containing the build inputs, and `work` to the completed build directory. Run the following from the repository root.

```sh
gh release create "$tag" "$work/eukaryote_annotations.sqlite.gz" \
  --repo conchoecia/genbargo --target "$source_commit" --latest=false \
  --title "$tag" --notes "Public eukaryote assembly evidence snapshot."
python scripts/evidence_snapshots.py pin eukaryote "$work" --tag "$tag"
python scripts/evidence_snapshots.py fetch eukaryote
```

For an animal refresh, use `animal_publications.sqlite.gz` and `animal` in those commands. For a joint release, pass both archives to `gh release create` and pin each from its build directory. CI fetches both pinned assets before running the full database tests.
