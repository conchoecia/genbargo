# Finding publications for an assembly

Start with the versioned accession. Check the producer's data-availability statement, genome-data table or supplement. Record the relevant date for the version of the **paper** that contains the evidence. The tool reports a documented date by which the genome was presented. An earlier preprint or announcement can move that date back.

## Sources and relationships

| Source | What the evidence establishes |
| --- | --- |
| Reviewed producer paper in `assembly_specifications/publications_manual.tsv` | A genome note or project paper presents a specific build. Each row records its citation, date and evidence locator. The two manually verified RefSeq counterparts also identify the NCBI-paired GenBank build and the absence of reported sequence differences. |
| VGP Phase I v1, June 25, 2026 | Supplementary Table 1 of the consortium preprint identifies the main assembly, additional high-quality haplotypes and alternate haplotypes. Exact main builds attributed to VGP can establish producer presentation where VGP terms apply. Other listed builds supply literature evidence. Row-level initial-publication leads may concern another haplotype or an earlier build. [Preprint and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13320880/) |
| Chrombase exact-build audit | Join `assembly_claims.tsv` using `--citation-claims`. The output preserves the DOI, PMID and the originating audit's relationship label, including downstream use and unresolved identities. Leads are attached as bibliographic metadata regardless of the evaluation date. [Chrombase validation tables](https://github.com/conchoecia/chrombase/tree/main/validation/schultz_2026) |
| NCBI Entrez, BioProject publications and full-text accession search | These nominate papers for review. A BioProject can have several assemblies and a citing paper can scaffold, annotate or compare a different genome. Missing links can be revisited. |

For example, the European golden eagle genome note presents `GCA_900496995.4`. A North American golden eagle study later used it to transfer annotations. The brown trout note presents `GCA_901001165.1`, while a Yadong trout study discusses the earlier reference. The Figure of Eighty moth note lists the primary and alternate *Tethea ocularis* assemblies together. Its DToL reuse rights already applied at deposition. [Eagle note](https://doi.org/10.12688/wellcomeopenres.16631.1) · [Eagle reuse](https://doi.org/10.1093/jhered/esag022) · [Brown trout note](https://doi.org/10.12688/wellcomeopenres.16838.1) · [Yadong trout](https://doi.org/10.1038/s41597-025-04418-w) · [Moth note](https://doi.org/10.12688/wellcomeopenres.21493.1)

## Updating the evidence

1. Search the exact version, its ENA study, assembly name and organism. Read the methods and data-availability section. Verify primary versus alternate haplotype, GenBank versus RefSeq, and article version. A changed assembly version needs its own evidence.
2. Enter one row per reviewed build in the manual TSV, with `Assembly Accession`, `PMID` or `DOI`, `Publication`, ISO `PublicationDate`, `Source` with a locator and `LastChecked`. Use the earliest **verified** publication. Leave a downstream paper in the literature leads.
3. Run the filter on either side of the documented publication date. Check the status, its basis and the accession in the filtered TSV. A verified publication is recorded even if an open policy or a prior timed release already applies.

The Phase I extraction below needs Python with openpyxl. It checks the workbook checksum and reads only the three nuclear assembly accession columns. The published table has 1,560 mentions and 1,553 distinct versioned accessions. Three accessions occur on multiple species rows and are withheld from automated use. A main and alternate entry in the same row can describe the same build.

```bash
curl -fL https://pmc-oa-opendata.s3.amazonaws.com/PMC13320880.1/media-4.xlsx -o media-4.xlsx
python scripts/import_vgp_phase1.py media-4.xlsx assembly_specifications/vgp_phase1.tsv
```

`AssemblyPublicationDOI`, `AssemblyPublicationDate`, `AssemblyPublicationRole` and `AssemblyPublicationEvidence` show the selected reviewed citation or consortium listing. `EmbargoLiftPublication*` identifies the publication used in a release decision. `CitationGuidance` records requests such as DNA Zoo's methods paper. The Phase I table also retains its row number, project assignments and original publication lead for auditing.
