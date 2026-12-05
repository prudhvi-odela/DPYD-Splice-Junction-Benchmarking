# HipSci bounded genotype-only pilot

Plan locked in commit 80c505f on research/dpyd-short-report before querying either VCF target. The GRCh37 Ensembl forward positions and reference bases matched the two alleles in the locked plan. [rs3918290 mapping](https://grch37.rest.ensembl.org/variation/human/rs3918290?content-type=application/json) · [rs75017182 mapping](https://grch37.rest.ensembl.org/variation/human/rs75017182?content-type=application/json) · [HipSci release paper](https://doi.org/10.1038/nature22403)

## Indexed query result

The VCF independently contained both exact rsID, chromosome, position and REF/ALT combinations. It declares GT, GP (genotype probabilities), GC (array GenCall score), IA/IB (allele intensities), BAF/LRR (array intensity summaries) and PQ/PS (phase fields). The INFO definition for IMP2 is ordered as estimated allele frequency, INFO, certainty. Its second entry is the locked site score. GT is phased allele coding. Neither phase nor array intensity overrides the confidence requirements. The header does not declare site-level DP or GQ, nor a usable assembly reference line. The two exact GRCh37 allele mappings, the archived release provenance and the exact hit coordinates support the target interpretation.

| Site | GRCh37 forward allele | Site INFO | GP for reference homozygote | Locked outcome |
| --- | --- | ---: | ---: | --- |
| rs3918290 | 1:97915614 C>T | 1 | 1 | One verified noncarrier under the pilot's imputation rule, with orthogonal DNA confirmation pending |
| rs75017182 | 1:98045449 G>C | 0 | 1 | UNVERIFIED, despite reference-coded GT. The site failed the locked INFO threshold of 0.8 |

Both records were unfiltered (FILTER '.'). Both carried a complete diploid reference-coded GT. The second call does not enter the noncarrier count. Neither site was absent. Counts apply to this one screened donor.

## Transport and failures

The per-request source URLs, requested ranges, response codes, Content-Range values and client-read bytes are in query_log.jsonl. Attempt 1 retrieved the index, then timed out waiting for the header response. Attempt 2 timed out while reading the index body. That attempt returned no completed body to the original client read. Its partial network transfer is UNVERIFIED. Conservatively charging the entire requested index for that attempt still puts the total below 5.66 MB. Attempt 3 added a range-specific URL query string and used incrementally accounted reads. It completed with one indexed chunk per target. The log records 3,821,658 body bytes returned to the client across the attempts. The cap was 25,000,000 bytes. No full VCF response was consumed.

Reproduce from the repository with a fresh local log and private result path:

    python scripts/hipsci_bounded_vcf.py local/hipsci-query.jsonl local/hipsci-private.json

Use precreated output directories. The script writes target rows and VCF headers to its private result path. Do not add those files to Git.

## Donor eligibility and scale

Public ENA metadata endpoints returned 695 genotype analysis rows (248,715 bytes) for PRJEB11749 and 660 RNA analysis rows (150,842 bytes) for PRJEB7388. Both requests returned HTTP 200. The RNA metadata contained 330 aliases with paired BAM/BAI listings. An exact alias join matched 329 to a genotype VCF/TBI listing. The release pedigree returned HTTP 200 and 117,453 bytes. It mapped 205 of the joined aliases unambiguously to 137 values of Derived-from donor. The other 124 joined aliases lacked a unique pedigree mapping under the rule and were excluded from donor totals. Clone IDs were collapsed within that recorded donor identifier. The approved example mapped to one of those 137 donors.

Metadata endpoints use accession, result=analysis, format=tsv, limit=1000 and fields=analysis_accession,sample_alias,submitted_ftp,submitted_bytes at https://www.ebi.ac.uk/ena/portal/api/filereport. Pedigree source: https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ127/ERZ127270/hipsci_20151028.ped. The pedigree uses HipSci-specific donor identifiers. The checked sources offered no shared donor identifiers or crosswalk to Geuvadis or the selected MAGE panel. Cross-cohort identity exclusion remains UNVERIFIED.

Using the smallest listed full TBI among eligible aliases per donor, indexes alone total 243,889,612 bytes for the 136 unqueried donors, before any VCF blocks. This estimate applies to the implemented full-index method. A later bounded screen could use a small explicitly chosen subset or a tested, more compact index strategy. Screening the metadata-linked cohort would exceed the current budget, so it stopped at one donor.

## Publication gate and UNVERIFIED list

**No-go for regional RNA extraction at either allele.** The pilot found no verified carriers. It demonstrated a regional DNA query and highlighted why a reference-coded imputation at a poorly informed site cannot serve as a control. The 136 linked, unqueried donors have unknown target genotype status. The excluded aliases cannot be counted as additional people.

- UNVERIFIED: HipSci carrier and noncarrier totals beyond the one screened donor, the HapB3 genotype in the example, orthogonal DNA confirmation, and molecular sample identity.
- UNVERIFIED: cross-cohort donor overlap, eligibility of unmapped aliases, region-level RNA coverage, read-level mapping and all RNA outcomes.
- No RNA files were downloaded. A later HipSci result would be a cross-cell-type iPSC follow-up. MAGE remains the same-cell-type candidate. The locked Geuvadis and MAGE analyses and manuscript were preserved. No external message was sent.
