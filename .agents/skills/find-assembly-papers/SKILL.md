---
name: find-assembly-papers
description: Find candidate producer papers for a public, versioned GenBank or RefSeq assembly. Use for citation discovery or a missing assembly–paper link.
---

For an embargo check on a build list, start with the check-assembly-embargo skill to reuse the decision registry. For a literature search, start with the exact accession, including its version. Keep the user's private cohort and its selection criteria local. For routine builds, query the eukaryote annotations in a local working directory first. The historical animal index also covers other assembly levels. Read `publication_evidence` for every source and locator and `coverage` for the strongest recorded role. In a full-inventory refresh, batch public identifiers to nominate articles, then check their actual accession text, archive links or supplement rows before assigning them to individual builds.

```sql
SELECT a.relationship, p.doi, p.pmid, a.locator
FROM assembly_papers a JOIN papers p USING (paper_id)
WHERE a.accession = 'GCA_036417725.1' AND p.retracted = 0;
```

For a requested online search of a known public accession, run the helper from the repository root with Python and `requests` installed. It queries NCBI and sends the verified public accession to Europe PMC. Its default cache is temporary. Use `--cache DIRECTORY` outside the checkout to replay a search, or a fresh cache for a new snapshot.

```sh
python scripts/find_assembly_papers.py GCA_036417725.1
```

The packet also reports policy notices in the assembly, linked and parent BioProjects, and BioSamples. Read the Assembly and BioProject PMID lists independently. An Assembly UID can represent a GenBank/RefSeq pair. A BioProject can include many assemblies. The PMC search returns the total match count and up to 20 IDs. Follow its search link for additional results and check where the accession occurs. An empty result or a query warning leaves the search unresolved.

Read `scholarly_literature` for the quoted Europe PMC text search, the Europe PMC indexed accession search and the PubMed Secondary Source ID search. Each has its own hit count, link and truncation status or a named search error. Candidates retain every matching route. The two Europe PMC queries can point to the same underlying article. The query permits a public preprint as a candidate. [Europe PMC search API](https://www.ebi.ac.uk/europepmc/webservices/rest/) · [PubMed Secondary Source ID](https://pubmed.ncbi.nlm.nih.gov/help/#si)

By default the helper returns up to 100 records per scholarly query and inspects up to three open articles for exact version mentions. Change `--paper-limit` or `--context-limit` as needed. Open the source link to read the complete deposition statement or table row. Missing machine-readable text, a different build suffix or a mention only in references leaves the role open. Use the supplement review skill for supplementary tables. The hawkmoth assembly `GCA_036417725.1` appears both in the authors’ deposition statement and in a later paper about another species. [Producer paper](https://doi.org/10.1038/s41597-024-03853-5) · [Later paper](https://doi.org/10.1016/j.dib.2025.111978)

If the direct routes fall short, look for a genome or assembly paper under the deposited scientific name and its public synonyms. Check the paper's data-availability section, tables, data references and supplements for the public assembly name, BioSample, WGS version or strain. Keep other haplotypes, earlier builds and comparative references visible as alternatives. One paper may describe many assemblies.

Return each candidate's DOI or PMID, evidence route, public source link and scope (exact version, Assembly record, project or taxon). Keep failures distinct from completed searches with zero hits. Use the review skill when the task calls for a producer decision. Search public sources with archive-derived terms. Unpublished sample names, private project descriptions, credentials and lists from the user's workspace stay out of queries and public artifacts.
