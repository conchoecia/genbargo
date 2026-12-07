---
name: find-assembly-papers
description: Find candidate producer papers for a public, versioned GenBank or RefSeq assembly. Use for citation discovery or a missing assembly–paper link.
---

For an embargo check on a build list, start with the check-assembly-embargo skill to reuse the decision registry. For a literature search, start with the exact accession, including its version. Keep the user's private cohort and its selection criteria local. If the checkout includes the animal publication index, decompress it in a local working directory. Query it offline first, especially for a private list. A missing animal-index entry is expected for other taxa.

```sql
SELECT a.relationship, p.doi, p.pmid, a.locator
FROM assembly_papers a JOIN papers p USING (paper_id)
WHERE a.accession = 'GCA_036417725.1' AND p.retracted = 0;
```

For a requested online search of a known public accession, run the helper from the repository root with Python and `requests` installed. It sends the accession and public record identifiers to NCBI. Its default cache is temporary. Use `--cache DIRECTORY` outside the checkout to replay a search, or a fresh cache for a new snapshot.

```sh
python scripts/find_assembly_papers.py GCA_036417725.1
```

The packet also reports policy notices in the assembly, linked and parent BioProjects, and BioSamples. Read the Assembly and BioProject PMID lists independently. An Assembly UID can represent a GenBank/RefSeq pair. A BioProject can include many assemblies. The PMC search returns the total match count and up to 20 IDs. Follow its search link for additional results and check where the accession occurs. An empty result or a query warning leaves the search unresolved.

If the direct routes fall short, look for a genome or assembly paper under the deposited scientific name and its public synonyms. Check the paper's data-availability section, tables, data references and supplements for the public assembly name, BioSample, WGS version or strain. Keep other haplotypes, earlier builds and comparative references visible as alternatives. One paper may describe many assemblies.

Return each candidate's DOI or PMID, evidence route, public source link and scope (exact version, Assembly record, project or taxon). Keep failures distinct from completed searches with zero hits. Use the review skill when the task calls for a producer decision. Search public sources with archive-derived terms. Unpublished sample names, private project descriptions, credentials and lists from the user's workspace stay out of queries and public artifacts.
