---
name: review-assembly-supplement
description: Resolve whether an article supplement describes a particular public genome assembly version or haplotype, including multi-species, corrected and reference-comparison tables.
---

Find the supplement through the article, publisher’s data repository or PMC supplementary materials. Check that it belongs to the correct DOI and article version. Record the file link, table title, retrieval date and checksum. If there is a correction, inspect both versions and record which one supports the match.

For a local copy of a public CSV, TSV or XLSX workbook, locate the exact version across every sheet. XLSX input requires `openpyxl`. Output gives the file digest and one-based sheet coordinates, omitting unrelated row content.

```sh
python scripts/locate_assembly_in_supplement.py "$supplement" "$accession"
```

Read the table caption, column headings, matching row and relevant footnotes. A submitted-assemblies table, a reference-genomes table and a benchmarking panel can all contain the same accession. Record the role stated by the authors and whether the row describes the primary assembly, an alternate haplotype, or a reference. For a PDF, check the rendered page to preserve row and column alignment. Inspect formula cells, supplementary archives and figure-only tables manually when a literal search comes up empty.

For example, in Rhie et al., the sheet “ST10 Submitted Acc.” in Supplementary Information 3 contains Canada lynx accession `GCA_007474595.2` in H6. The heading and the data row establish the build’s role. [Producer paper and supplementary information](https://doi.org/10.1038/s41586-021-03451-0)

For example, the barley pangenome workbook has separate columns for the ENA study, raw-read BioSamples, assembly accession and assembly BioSample. Match the assembly columns and check other versions under the accession before accepting a row. The Arabidopsis producer workbook names ecotypes and reports scaffold N50 rounded in megabases. Check the reported precision, project and competing deposits together. [Barley supplementary tables](https://doi.org/10.1038/s41586-024-08187-1) · [Arabidopsis supplementary tables](https://doi.org/10.1038/s41588-024-01715-9)

When a table omits the full version, check the deposited BioSample, assembly name, strain or haplotype, WGS version and assembly statistics against competing archive builds. Preserve ambiguity if more than one build fits. Keep the public DOI, locator and observed identifiers for each independent piece of evidence. Apply the paper-review criteria before recording a producer approval. Quote only material that may be redistributed with the intended attribution.
