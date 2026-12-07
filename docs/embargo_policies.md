# Genome data-use policies

Genbargo evaluates public assembly builds for third-party genome-wide first presentation. A depositor can reserve first publication while making sequence files public. INSDC's own policy gives access to its public records. An unknown producer policy is reported as requiring review. [INSDC policy](https://www.insdc.org/policy/)

Routine review covers eukaryotic Chromosome and Complete Genome assemblies. Mixed input tables retain known exclusions as `Not assessed` with basis `outside_routine_scope`. Entries with insufficient scope evidence use `scope_unverified`. These rows appear in the full table and are excluded from the active, review and cleared sets.

## Vertebrate Genomes Project

The VGP's operative transition date is **May 1, 2024**, announced in a revision last updated July 8, 2024. The project uses the start of work on the genome. A deposit before the transition establishes the old cohort. A later deposit supplies an upper bound on the start date. The VGP website footer also mentions June 30, while the operative paragraph explicitly identifies May 1 and defines the cohort. [VGP policy](https://vertebrategenomesproject.org/data-use-policies)

| Genome work started | Decision for genome-wide presentation |
| --- | --- |
| Before May 1, 2024 | The January 2018 external policy provides for producer publication or a G10K Council release. Its two-year phase target has no automatic expiry in the archived text. The 2024 revision characterizes the earlier term as two years. After the target, genbargo asks for release evidence. |
| May 1, 2024 or later | Producer publication can release the assembly early. Otherwise use one calendar year from the public annotation if it arrived within the first year. For an unannotated genome, the deposit supplies the clock origin. |
| Start unknown, public release on or after May 1 | The release-date estimate points to the newer policy. The cohort remains unresolved until a start date or a release applicable under both policies is documented. |

Sources include the [original January 2018 external policy](../embargo_policies/VGP_20180109.txt), [archived website](../embargo_policies/VGP_2018_policy_website.pdf), and [revised policy and hummingbird example](https://vertebrategenomesproject.org/data-use-policies).

Supply a documented ISO date in `Genome Project Start Date` to resolve the cohort. `Genome First Assembly Release Date` identifies the first public deposit when the input describes a later version. Preserve where those dates came from. BioProject registration, sample collection, and RefSeq updates can describe different events. A current NCBI annotation date can also be a revision. Use the first applicable public annotation for the policy calculation. With missing annotation metadata, `-c` allows an additional year under the revised policy. Both versions exempt independent read mapping and certain small locus or gene-family studies. The permitted counts and within- versus across-species scope differ between versions. Consult the text for the proposed analysis.

The VGP umbrella includes contributing projects with their own terms. A sole umbrella match goes to review. An exact VGP producer paper can establish first presentation even when the genome's start date is unknown. Historical G10K Council announcements and assembly-specific permissions still require review.

## Other projects

| Project and evidence | Treatment |
| --- | --- |
| Darwin Tree of Life, PRJEB40665 | Open for reuse upon ENA deposition. The 2020 and June 2024 versions both say this. The 2024 revision clarifies intermediate data and updates the genome-note example. [2020 policy v1.03](https://www.darwintreeoflife.org/wp-content/uploads/2023/10/DToL-Open-Data-Release-Policy.docx_.pdf) · [2024 policy v1.04](https://www.darwintreeoflife.org/wp-content/uploads/2024/10/DToL-Open-Data-Release-Policy.docx_.pdf) |
| Aquatic Symbiosis Genomics, PRJEB43743 | Open at ENA deposition with acknowledgement and citation. [Project policy](https://www.sanger.ac.uk/collaboration/aquatic-symbiosis-genomics-project/) · [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/715896) |
| Sanger 25 Genomes, PRJEB33226 | The project reserves first publication and distinguishes deposit from publication. A reviewed producer paper can satisfy that condition. Where Sanger 25 and DToL ancestry overlap, use the policy named in the assembly's own ENA study description. [Sanger 25 policy](https://www.sanger.ac.uk/collaboration/25-genomes-for-25-years/) · [European robin study](https://www.ncbi.nlm.nih.gov/bioproject/637283) |
| DNA Zoo | Its contributions are open. For upgraded assemblies, check the upstream draft. Record a reviewed `DNA Zoo Draft Status` of `no external draft` or `published draft`, the source URL in `DNA Zoo Draft Evidence` and, for a published draft, `DNA Zoo Draft Release Date`. The methods DOI belongs in citation guidance. [DNA Zoo usage statement](https://www.dnazoo.org/usage) |
| ERGA | Its pilot allowed teams to delay **public upload** until first publication, up to two years. ERGA's open-data policy covers metadata, release and stewardship. Genbargo asks for the producing project's terms where ERGA is the only relevant affiliation. [Pilot paper](https://www.nature.com/articles/s44185-024-00054-6) · [ERGA Open Data Policy](https://zenodo.org/records/10785625) |
| ATLASea, PRJEB64126 | The October 2026 policy allows an optional, communicated first-presentation embargo of up to one year. Check the notice for the individual genome. [ATLASea policy](https://www.atlasea.fr/atlasea-data-use-policy/) |
| DOE Joint Genome Institute | The transition depends on proposal timing, sample receipt and product delivery. Current and legacy projects can have different access or use terms. Genbargo requires review of the project record. [Current policy and transition provisions](https://jgi.doe.gov/data-policy-support/data-policy) |
| Other VGP affiliates | The revised VGP policy identifies exceptions, including DToL and Revive & Restore or Colossal-sponsored genomes. Bat1K, B10K, T2T, HPRC, ERGA, EBP affiliation or a sequencing centre alone supplies insufficient evidence of an accession's terms. [VGP exceptions and project list](https://vertebrategenomesproject.org/data-use-policies) |

The [additional policy survey](additional_embargo_policies.md) documents Bat1K, Squalomix, GBB, i5k, plant genome projects and individual deposit terms. It includes release evidence and a reproducible cross-reference to the routine inventory.

## Checking a decision

`EmbargoBasis`, `PolicyMembershipEvidence`, `PolicyCohortEvidence` and `EmbargoReason` record the decision. Unknown deadlines stay blank. `Embargo Ambiguous` includes missing policy evidence, unresolved producer publication and accession-specific comments that require interpretation. The legacy filter's `*_embargoed_*` files contain active embargoes and unresolved policy or publication decisions. The dashboard counts active and review cases separately and exports `embargoed.tsv` and `review.tsv`. Historical runs need period-appropriate metadata and policy evidence.

The scraper puts assembly-level BioProject ancestry in one field per build. BioSample parentage alone cannot identify which project produced a particular assembly. The bundled Sanger table records the direct ENA study and its last update. The classifier uses that declaration on or after the recorded update. The script below repeats both the NCBI and ENA lookups. Its output can also be joined to a new input TSV by exact accession to supply `Study`, `DeclaredPolicy` and `StudyLastUpdated`. Review changed records before replacing a saved snapshot.

```bash
python scripts/refresh_project_policies.py assembly_specifications/Sanger_25_genomes.tsv study_policies.tsv
```


## New project declarations in the eukaryote inventory

A direct BioProject declaration can establish that AEGIS applies. Its November 2024 policy permits reuse on ENA deposition, asks for acknowledgement and citation, and preserves sample-specific rights indicated on the accession. [AEGIS policy, page 1](https://www.sanger.ac.uk/wp-content/uploads/AEGIS-Open-Data-Release-Policy.pdf)

Ocean Genomes points to the OceanOmics Centre policy. Version 1.0.0, approved June 12, 2026, provides for individual agreements. Its standard window runs from completion of generation and quality control until the first associated publication or ordinarily up to 12 months. Written extensions are possible. The snapshot flags a linked project's declaration for case-specific review when the archive does not settle the applicable agreement. [Ocean Genomes umbrella](https://www.ncbi.nlm.nih.gov/bioproject/1046164/) · [OceanOmics policy, sections 7.3 and 8](https://minderoo-oceanomics.s3.us-west-2.amazonaws.com/OceanOmics_centre_data_use_and_sharing_policy/OceanOmicsCentre_Data_Use_Sharing_Policy_v1.0.0.pdf)
