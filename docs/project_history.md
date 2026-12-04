# DPYD splice-junction project
Project history and study guide, 5 December 2026

## The question
Can public data that link DNA genotype to RNA sequencing recover an established splice change in DPYD? The main positive control is rs3918290 (DPYD*2A). The expected RNA change skips exon 14, joining exon 13 directly to exon 15. Geuvadis RNA comes from lymphoblastoid cell lines.

A splice junction is the connection between two exons in processed RNA. A sequencing read spanning that connection supports the junction. Reads on the usual exon 13→14 and 14→15 connections help show how much RNA evidence was available. A carrier has one copy of the target T allele here. A C/C donor has two reference alleles. Several RNA runs can belong to one donor, so the main analysis counts people.

## How the project developed
**Initial feasibility and published controls.** We used GenomeIndia GI-DB to check whether aggregate DPYD variant records could be recovered. The repository contains a 25-row convenience extract and two browser-verified control lookups. The targeted location API hit a quota error. These population summaries provided background on variant availability. The RNA analysis used separate data.

**Initial RNA test and expansion.** We used Ensembl to identify the expected junctions and compared published controls with SpliceAI, Pangolin and public RNA resources. The original Geuvadis pilot linked 40 runs from 29 donors, including four carriers. Exact skip reads appeared in three carriers. The expansion linked 645 eligible runs from 447 donors. It added 418 noncarriers and used the same four carriers as the pilot.

**Stage 1. Plan and prior work.** We committed the analysis plan before running the new stage analyses. It fixed the exact junction, donor-level endpoint and coverage comparisons at 3, 5 and 10 reads. We logged the literature search and checked the closest prior work. The exact overlap with the Rivas et al. Geuvadis analysis is UNVERIFIED because the supplement was identified but could not be retrieved.

**Stage 2. Independent candidate selection and archive audit.** High-coverage DNA calls confirmed two independent MAGE candidates for rs3918290 and six for rs75017182 (HapB3). Suitable sample-linked GRCh38 RNA alignments were not located. MAGE RNA outcomes remain pending. For HapB3, an RNA-positive donor would need supporting reads at both boundaries of the inserted exon. A separate, pre-documented GRCh37 audit used four available Geuvadis carrier runs. Two runs were unavailable.

## Stage 3. What the Geuvadis numbers show
| Historical-index comparison | Carriers with skip reads | C/C donors with skip reads |
| --- | --- | --- |
| All eligible donors | 3 of 4 | 0 of 443 |
| Five-read coverage rule applied to zeros | 3 of 4 | 0 of 288 |
| Same five-read rule applied to everyone | 2 of 3 | 0 of 288 |

The same five-read rule excluded a carrier who already had seven exact skip reads because one usual junction had four reads. Skipping can reduce support for usual junctions, so a rule based on those junctions changes who is counted. At ten reads, no carrier met the symmetric rule. The exact 95% interval for carrier recovery in the all-donor comparison runs from 19.41% to 99.37%. Four carriers give limited precision.

The skip fraction compares skip reads with skip reads plus the mean of the two usual-junction counts for each donor. If all three counts are zero, the fraction is undefined. The calculation and coverage comparisons are documented in the reproducibility package.

## Why the archive audit matters
The archived Geuvadis alignments showed the exact skip in all four available carrier runs. In run ERR188137 the index reported zero skip reads, while the archived BAM contained two distinct fragments crossing the expected junction. A BAM file records how RNA sequencing reads were aligned. The fragments had reference-matching anchors, but the available annotations did not establish unique mapping. The reason the sources disagreed remains unresolved. Both sources describe the same Geuvadis libraries. The BAM counts stay separate from the historical-index comparisons.

## Stage 4. Manuscript and publication status
We completed a short-report draft, a claims ledger that links its scientific statements to their evidence, a four-panel figure and a critical review covering ten likely objections. The contribution under review is how coverage rules and source choice affect interpretation of a zero for a known junction. The evidence concerns one cohort and four carriers. It does not establish a new splice mechanism or support clinical or liver-splicing conclusions.

**Current decision.** Hold journal submission. Resolve the closest prior-work overlap if the Rivas supplement becomes accessible. Complete the locked MAGE RNA analysis if traceable alignments or suitable computing resources become available. Author verification, data-reuse declarations and the final venue decision remain open. BMC Research Notes was the closest candidate considered for a focused single-cohort report.

## Where to find the evidence
- [Repository and research branch](https://github.com/prudhvi-odela/DPYD-Splice-Junction-Benchmarking/tree/research/dpyd-short-report)
- [Geuvadis cohort paper](https://doi.org/10.1038/nature12531)
- [MAGE cohort paper](https://doi.org/10.1038/s41586-024-07708-2)
- [Rivas paper and supplement record](https://pmc.ncbi.nlm.nih.gov/articles/PMC4537935/)
- [Locked plan](locked_analysis_plan.md), [Stage 3 results](stage3/statistical_review.md) and [Stage 4 manuscript](stage4/manuscript.md)
