# Animal assembly publications

The December 7, 2026 snapshot covers the public records returned by NCBI Assembly for Metazoa, including historical records. Each versioned GenBank or RefSeq accession has its own row. A paired record can supply two accessions. Multiple Assembly UIDs can also refer to the same exact accession. The index preserves both relationships. [NCBI Assembly search](https://www.ncbi.nlm.nih.gov/assembly/?term=txid33208%5BOrganism%3Aexp%5D)

The animal journal approval table ships with Genbargo. The filter and publication builder consult it offline alongside the original approvals and VGP preprints. The earliest documented qualifying paper date for each build applies to historical queries. The publication builder prefers an eligible journal citation. Separate project rules and record-specific notices still govern the embargo decision. An unresolved publication search leaves the existing policy decision in effect.

Of 38,147 exact versions, 3,942 have a producer journal article, 287 have a producer preprint only, 14,547 have assembly- or project-level leads, 7,784 have only a species-title lead and 11,587 have no mapped candidate. The journal approvals cover 2,149 distinct article identifiers, counting version-specific DOIs separately.

## Look up a build

Download the [compressed SQLite index](../data/animal_publications.sqlite.gz) from the repository. The database includes the full cohort, candidate papers, the source of each link and the evidence for each approval. Repeated papers and earlier article versions are retained.

```sh
gzip -dc data/animal_publications.sqlite.gz > animal_publications.sqlite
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

## Rebuild

Install Genbargo with its optional curation dependencies and install Poppler's `pdftotext`. From the checkout run the following command with the actual collection date.

```sh
python -m pip install -e '.[curation]'
python scripts/build_animal_publications.py /path/to/work --date YYYY-MM-DD
```

Use an empty working directory for a new snapshot. Reuse the same directory to resume interrupted downloads. The command rebuilds the SQLite file and animal approval table. Intermediate records and article texts stay in the working directory.

The search covers Assembly-to-PubMed, linked GenBank and RefSeq BioProjects, exact accession-version searches in PMC, species-name title searches in PubMed and versioned Genome Note XML from Wellcome Open Research and F1000Research. The publisher search uses version-specific links in Crossref’s two journal catalogs. The verifier checks the article version, a complete publication date and the location of the producer claim. The named-deposit rule requires an independent build identifier and one matching GenBank version. A paper link never propagates an approval automatically to a paired accession, a later assembly version or a project sibling. Indexed PubMed retractions are screened during collection. [NCBI link definitions](https://www.ncbi.nlm.nih.gov/corehtml/query/static/entrezlinks.html) · [Publisher API](https://f1000research.com/developers)

The consortium checks use Zoonomia Supplementary Table 1 sets A and B, Rhie et al. Supplementary Table 10 submitted VGP builds, and the B10K producer project in the original and corrected bird tables. B10K rows require a unique GenBank match by BioSample, WGS master and at least one exact assembly metric. [Zoonomia](https://doi.org/10.1038/s41586-020-2876-6) · [VGP](https://doi.org/10.1038/s41586-021-03451-0) · [B10K](https://doi.org/10.1038/s41586-020-2873-9) · [B10K correction](https://doi.org/10.1038/s41586-021-03473-8)
