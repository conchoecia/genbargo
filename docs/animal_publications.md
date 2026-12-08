# Animal assembly publications

The December 7, 2026 snapshot covers the public records returned by NCBI Assembly for Metazoa, including historical records. Each versioned GenBank or RefSeq accession has its own row. A paired record can supply two accessions. Multiple Assembly UIDs can also refer to the same exact accession. The index preserves both relationships. [NCBI Assembly search](https://www.ncbi.nlm.nih.gov/assembly/?term=txid33208%5BOrganism%3Aexp%5D)

The animal journal approval table ships with Genbargo. The filter and publication builder consult it offline alongside the original approvals and VGP preprints. The earliest documented qualifying paper date for each build applies to historical queries. The publication builder prefers an eligible journal citation. Separate project rules and record-specific notices still govern the embargo decision. An unresolved publication search leaves the existing policy decision in effect.

Of 38,147 exact versions, 3,942 have a producer journal article, 288 have a producer preprint only, 14,546 have assembly- or project-level leads, 7,784 have only a species-title lead and 11,587 have no mapped candidate. The journal approvals cover 2,149 distinct article identifiers, counting version-specific DOIs separately.

## Look up a build

Fetch the gzip archive identified in the [animal snapshot manifest](../data/animal_publications.json). The command verifies its size and SHA-256 and prints its local cache path. The database includes the full cohort, candidate papers, the source of each link and the evidence for each approval. Repeated papers and earlier article versions are retained.

```sh
archive=$(python scripts/evidence_snapshots.py fetch animal)
gzip -dc "$archive" > animal_publications.sqlite
sqlite3 -header -column animal_publications.sqlite
```

```sql
SELECT accession, status FROM coverage WHERE accession = 'GCA_004027315.2';

SELECT relationship, approval_date, doi, pmid, locator
FROM assembly_papers JOIN papers USING (paper_id)
WHERE accession = 'GCA_004027315.2'
ORDER BY approval_date DESC, relationship;

SELECT DISTINCT p.doi, p.pmid, p.title FROM assemblies a
JOIN species_titles s USING (taxid) JOIN papers p USING (paper_id)
WHERE a.accession = 'GCA_004027315.2' AND p.retracted = 0;
```

| Relationship | Evidence |
| --- | --- |
| `producer_journal` | Exact build in a producer's genome-data table, deposition statement, reviewed supplement or curated assembly identification. The locator identifies what was checked. The stored date belongs to the article version containing the evidence. |
| `producer_preprint` | The existing VGP producer preprint list, with its own publication date. Some builds subsequently appeared in a journal. |
| `assembly_pubmed`, `bioproject_pubmed` | NCBI links the paper to an Assembly UID or one of its GenBank or RefSeq BioProjects. Shared projects and paired records can lead to several builds. |
| `exact_mention` | The literal accession version occurs in article XML, including references, links or comparison tables. |
| `consortium_listing`, `supplement_lead` | The assembly appears in a consortium list, or a sample and WGS project match but the version evidence is insufficient. |
| `species_titles` table | A PubMed genome or assembly title contains the catalogued scientific name. This lead applies to the taxon and can cover several different builds. |

The `coverage` view assigns each build to the strongest available category. A `no_candidate` result means the searches found no mapped candidate. Authors sometimes give only specimen identifiers, use a different taxonomic name, or publish a spreadsheet that is unindexed. A journal record can be a Genome Note published under an open peer-review model.

## Inspect all the evidence for a paper

The `publication_evidence` view returns one row per observation about a build and paper. Filter by versioned accession and DOI to see the source, its scope, the exact location, and any excerpt together. A pair can have both an NCBI Assembly link and a BioProject link, as well as a passage, a table row, or a supplement entry.

```sql
SELECT evidence_type, role, scope, locator, excerpt, source_url
FROM publication_evidence
WHERE accession = 'GCA_036417725.1'
  AND paper_id = '10.1038/s41597-024-03853-5'
ORDER BY role DESC, evidence_type, locator;
```

For this soybean hawkmoth example, the Data Records section names the deposited accession. NCBI also links the same paper to Assembly UID 21256271 and BioProject PRJNA1060222. Running the query returns those observations separately, alongside the text, table, bibliography and species-title matches. [Producer article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11443141/) · [Assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_036417725.1/) · [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1060222/)

| Source of evidence | Details retained |
| --- | --- |
| NCBI Assembly and BioProject | Separate `assembly_pubmed` and `bioproject_pubmed` rows with the archive UID or project accession and a public record link. These come from NCBI's Entrez links. An Assembly UID can cover a GenBank/RefSeq pair, and a project can cover several builds. |
| Primary paper | `producer_table_row` for an exact assembly or haplotype in a producer's data table, `deposition_statement` for the authors' deposition sentence, and `deposit_identity_match` for an independently corroborated build name or metric. The verifier also supports a deposition statement linked to an accession through a numbered data reference. |
| Supplement or reviewed identification | `producer_supplement_row` for a submitted or generated assembly, `supplement_build_match` for a specimen/WGS/assembly-metric match, and `reviewed_build_identification` for an individually checked paper-to-build identification. `supplement_lead` records partial matches. |
| A paper that mentions the assembly | `text_mention`, `table_mention` and `bibliography_mention` locate representative visible occurrences. `exact_mention` records an accession anywhere in the XML, including a link. A paper can cite a genome for comparison or reuse. |
| Taxon or consortium | `species_title` records a title match at taxon level. `consortium_listing` records a build's inclusion in a consortium supplement. The `scope` column shows how broadly each observation applies. |

The view includes the existing journal and preprint decision records. Multiple rows can describe the same underlying evidence, especially when a paper appears in both PMC and a publisher archive. Row counts do not measure confidence. An absent archive-link row means the corresponding link was not found in this snapshot.

A populated `excerpt` contains up to 24 consecutive words around the matched identifier or deposition phrase, with whitespace normalized. Table cells are read left to right. The extract carries the source, article-level license and available credit. This snapshot includes snippets for explicitly marked CC BY, CC0 and Public Domain Mark sources. Other sources retain their locators. Bibliography entries and archive links carry no excerpt.

## Rebuild

Install Genbargo with its optional curation dependencies and install Poppler's `pdftotext`. From the checkout run the following command with the actual collection date.

```sh
python -m pip install -e '.[curation]'
python scripts/build_animal_publications.py /path/to/work --date YYYY-MM-DD
```

Use an empty working directory for a new snapshot. Reuse the same directory to resume interrupted downloads. The command writes `animal_publications.sqlite.gz` to that working directory and rebuilds the tracked animal approval table. Publish an updated archive using the [dated release procedure](eukaryote_annotations.md#publish-a-snapshot). Intermediate records and article texts stay in the working directory.

The search covers Assembly-to-PubMed, linked GenBank and RefSeq BioProjects, exact accession-version searches in PMC, species-name title searches in PubMed and versioned Genome Note XML from Wellcome Open Research and F1000Research. The publisher search uses version-specific links in Crossref’s two journal catalogs. The verifier checks the article version, a complete publication date and the location of the producer claim. The named-deposit rule requires an independent build identifier and one matching GenBank version. A paper link never propagates an approval automatically to a paired accession, a later assembly version or a project sibling. Indexed PubMed retractions are screened during collection. [NCBI link definitions](https://www.ncbi.nlm.nih.gov/corehtml/query/static/entrezlinks.html) · [Publisher API](https://f1000research.com/developers)

The consortium checks use Zoonomia Supplementary Table 1 sets A and B, Rhie et al. Supplementary Table 10 submitted VGP builds, and the B10K producer project in the original and corrected bird tables. B10K rows require a unique GenBank match by BioSample, WGS master and at least one exact assembly metric. [Zoonomia](https://doi.org/10.1038/s41586-020-2876-6) · [VGP](https://doi.org/10.1038/s41586-021-03451-0) · [B10K](https://doi.org/10.1038/s41586-020-2873-9) · [B10K correction](https://doi.org/10.1038/s41586-021-03473-8)
