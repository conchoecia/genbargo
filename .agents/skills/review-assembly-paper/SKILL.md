---
name: review-assembly-paper
description: Decide whether a public paper presents a particular assembly version or uses it as a reference. Use for evidence review, historical publication dates, or curation of an approval.
---

Open the candidate article version and its public accession record. Record what the authors produced, which exact build it was, and the publication date of the article version that contains that evidence.

- Start with the producer's genome-data table, deposition statement or submitted-assemblies supplement. Capture a stable locator such as a section, table row and haplotype. A paper may name both its new assembly and the reference it compared against.
- When the accession is absent, verify a unique identity from the public deposit and an independent build-specific identifier such as an assembly name or exact assembly statistic. Check competing builds from the same BioSample or WGS project. A species, BioProject, strain or unversioned WGS master can be shared.
- For a replaced assembly or a paired RefSeq edition, compare the paper’s build with the candidate. From a Genbargo checkout, run `python scripts/compare_assembly_components.py old.json new.json` on complete NCBI Datasets sequence reports. Check additions such as mitochondria for independent publication. When a policy releases the underlying data, record a supported sequence match as policy evidence and keep the journal approval attached to the build the authors presented.
- Keep confirmations, downstream reuse, and unresolved candidates distinct. Record each supporting observation independently with accession, DOI/PMID, source URL, locator and scope. Archive links and mentions in the same paper can corroborate the trail without establishing authorship. A missing or inaccessible supplement leaves the relevant claim unresolved.
- Check the version-specific journal or preprint date and any corrections or retractions. Preserve a qualifying earlier preprint and a later journal paper as separate records. Apply the repository's project policy separately when an embargo decision is requested.

If publishing an excerpt, retain the source, available credit and applicable reuse license. Otherwise record the public locator and a factual description. Use only publicly verifiable evidence in shared records. Keep private specimens, correspondence, review notes, local paths and unpublished attributions out of the repository.

If the evidence index is available, `publication_evidence` exposes observations by accession and paper. An approval-table change should retain the evidence locator and affect only the verified accession version. The candidate search alone does not authorize an approval.
