# Finding publications for an assembly

Start with the versioned accession. Check the producer's data-availability statement, genome-data table or supplement. Record the relevant date for the version of the **paper** that contains the evidence. The tool reports a documented date by which the genome was presented. An earlier preprint or announcement can move that date back.

## Sources and relationships

| Source | What the evidence establishes |
| --- | --- |
| Reviewed producer paper in `assembly_specifications/publications_manual.tsv` | A genome note or project paper presents a specific build. Each row records its citation, date and evidence locator. The two manually verified RefSeq counterparts also identify the NCBI-paired GenBank build and the absence of reported sequence differences. |
| Rhie et al. v1, May 23, 2020 | Extended Data Table 1 marks four exact VGP RefSeq builds for Anna’s hummingbird, zebra finch (two builds) and platypus. The table also includes three earlier references for comparison. The four VGP columns are indexed as producer preprints. [Preprint](https://doi.org/10.1101/2020.05.22.110833) |
| VGP Phase I v1, June 25, 2026 | Supplementary Table 1 of the consortium preprint identifies the main assembly, additional high-quality haplotypes and alternate haplotypes. The 299 exact main builds attributed to VGP can establish producer presentation where VGP terms apply. Other listed builds supply literature evidence. Row-level initial-publication leads may concern another haplotype or an earlier build. [Preprint and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13320880/) |
| Chrombase exact-build audit | Join `assembly_claims.tsv` using `--citation-claims`. The output preserves the DOI, PMID and the originating audit's relationship label, including downstream use and unresolved identities. Leads are attached as bibliographic metadata regardless of the evaluation date. [Chrombase validation tables](https://github.com/conchoecia/chrombase/tree/main/validation/schultz_2026) |
| NCBI Entrez, BioProject publications and full-text accession search | These nominate papers for review. A BioProject can have several assemblies and a citing paper can scaffold, annotate or compare a different genome. Missing links can be revisited. |

For example, the European golden eagle genome note presents `GCA_900496995.4`. A North American golden eagle study later used it to transfer annotations. The brown trout note presents `GCA_901001165.1`, while a Yadong trout study discusses the earlier reference. The Figure of Eighty moth note lists the primary and alternate *Tethea ocularis* assemblies together. Its DToL reuse rights already applied at deposition. [Eagle note](https://doi.org/10.12688/wellcomeopenres.16631.1) · [Eagle reuse](https://doi.org/10.1093/jhered/esag022) · [Brown trout note](https://doi.org/10.12688/wellcomeopenres.16838.1) · [Yadong trout](https://doi.org/10.1038/s41597-025-04418-w) · [Moth note](https://doi.org/10.12688/wellcomeopenres.21493.1)

## Updating the evidence

1. Search the exact version, its ENA study, assembly name and organism. Read the methods and data-availability section. Verify primary versus alternate haplotype, GenBank versus RefSeq, and article version. A changed assembly version needs its own evidence.
2. Enter one row per reviewed build in the manual TSV, with `Assembly Accession`, `PMID` or `DOI`, `Publication`, ISO `PublicationDate`, `Source` with a locator and `LastChecked`. Set `PublicationType` to `preprint` or `journal` in the bundled table. Use the earliest **verified** publication. Leave a downstream paper in the literature leads.
3. Run the filter on either side of the documented publication date. Check the status, its basis and the accession in the filtered TSV. A verified publication is recorded even if an open policy or a prior timed release already applies.

The Phase I extraction below needs Python with openpyxl. It checks the workbook checksum and reads only the three nuclear assembly accession columns. The published table has 1,560 mentions and 1,553 distinct versioned accessions. Three accessions occur on multiple species rows and are withheld from automated use. A main and alternate entry in the same row can describe the same build.

```bash
curl -fL https://pmc-oa-opendata.s3.amazonaws.com/PMC13320880.1/media-4.xlsx -o media-4.xlsx
python scripts/import_vgp_phase1.py media-4.xlsx assembly_specifications/vgp_phase1.tsv
```

`AssemblyPublicationDOI`, `AssemblyPublicationDate`, `AssemblyPublicationRole` and `AssemblyPublicationEvidence` show the selected reviewed citation or consortium listing. `EmbargoLiftPublication*` identifies the publication used in a release decision. `CitationGuidance` records requests such as DNA Zoo's methods paper. The Phase I table also retains its row number, project assignments and original publication lead for auditing.

## Checked-in journal approvals

[publication_approvals.tsv](../assembly_specifications/publication_approvals.tsv) is the runtime list of published assembly versions. It contains 1,718 builds from 1,644 journal articles. Look up the entire accession including its version. Every approval records the article DOI, date of that article version, title, PMID when available, and an evidence locator. Open-review journal articles can be present before peer review is complete. The VGP Phase I preprint is tracked in its own table.

The filter records eligible entries in `JournalPublicationDOI`, `JournalPublicationDate` and `JournalPublicationEvidence`. An approval establishes producer first presentation for an otherwise unmatched project. A dated open-deposition policy keeps its original release date. A separate record-level notice or unresolved affiliate terms still appear in the policy decision. The journal publication fields are available in both cases.

`genbargo pubs` and the legacy publication builder export one citation per exact build. They prefer a journal approval available by the evaluation date, then a producer preprint, and consult Entrez for unresolved builds. The filter can use the earlier preprint date for VGP first presentation. Phase I companion analyses require their own assembly-level review. A run containing only approved builds needs no network or contact email. An approval starts on its stored publication date in historical reports.

To rebuild, use the three public validation tables at Chrombase commit `94701e041b61b046de8db993a8ec2b6696bb3ec7` and the article XML or HTML files identified by `source_document_id` in that snapshot. The importer uses lxml, verifies the document DOI and full date, and requires both a producer adjudication and the literal versioned accession in the article. Project-only, species-only, unversioned and paired-accession claims from the automated import remain leads. Manually adjudicated equivalences retain their explicit NCBI provenance. A linked retraction excludes the Arctic charr record GCF_002910315.2. [Source adjudications](https://github.com/conchoecia/chrombase/tree/94701e041b61b046de8db993a8ec2b6696bb3ec7/validation/schultz_2026) · [Retraction](https://doi.org/10.1371/journal.pone.0204076)

```bash
python scripts/build_publication_approvals.py VALIDATION_DIR ARTICLE_DIR \
    assembly_specifications/publications_manual.tsv assembly_specifications/publication_approvals.tsv
```

## Verified release of the Darwin’s frog genome

Formenti et al. presented the Darwin’s frog (*Rhinoderma darwinii*) assembly in their VGP Phase I preprint on June 25, 2026 (PMID 42395566). Supplementary Table 1, row 481, identifies haplotype `aRhiDar2.hap1` by both its GenBank accession `GCA_050947455.1` and its RefSeq accession `GCF_050947455.1`. It gives VGP as the primary project. Supplementary Table 2, row 393, includes that haplotype in the 579-species analysis cohort and reports its assembly method and span of 3,657,511,227 bp. The curated row uses the exact RefSeq accession in the September 2025 annotated-assembly snapshot. [Preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC13320880/) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13320880.1/media-4.xlsx)

The assembly was deposited June 17, 2025, and the annotation was released July 30, 2025. The VGP policy recognizes producer preprints as first presentations and releases a genome early when the producers publish it. The June 25 publication preceded the July 30, 2026 time-based deadline by 35 days. [NCBI assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_050947455.1/) · [NCBI annotation](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Rhinoderma_darwinii/GCF_050947455.1-RS_2025_07/) · [VGP data-use policy](https://vertebrategenomesproject.org/data-use-policies)
