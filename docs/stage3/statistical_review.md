# Stage 3 Geuvadis-only statistical review

5 December 2026 IST. The analysis uses seven original historical-index inputs whose SHA-256 values match the published baseline. It uses the Stage 1 plan locked at commit 20be55a. The previously observed Geuvadis detection result was known when that plan was written. The Geuvadis statistics include no GRCh37 BAM reads. MAGE RNA replication remains pending.

## Detection results

| Historical-index comparison | C/T detected, exact 95% CI | C/C detected, exact 95% CI |
| --- | --- | --- |
| Primary, all 447 eligible donors | 3/4 (19.4%–99.4%) | 0/443 (0%–0.829%) |
| Five reads at each usual junction to interpret zeros | 3/4 (19.4%–99.4%) | 0/288 (0%–1.273%) |
| Symmetric five-read sensitivity | 2/3 (9.43%–99.16%) | 0/288 (0%–1.273%) |

The interval method is two-sided 95% Clopper–Pearson. For the all-eligible result, “zero” means the exact skip was not detected in the index. At five reads, the zero-interpretation rule excluded 155 low-coverage C/C donors and retained all direct detections. The symmetric five-read rule additionally excluded one C/T donor with seven skip reads and four reads at the less-covered usual junction. At a symmetric ten-read threshold, no C/T donor qualified. The 3/5/10 sensitivity table reports every rule and threshold with excluded counts. Coverage selection can change the comparison, particularly when the event of interest reduces usual-junction reads.

The only locked group test was for the coverage-qualified 3/4 versus 0/288 table. The carrier-minus-noncarrier detection difference was **75.0 percentage points** (Newcombe hybrid Wilson 95% CI **30.04 to 95.44 percentage points**). The two-sided descriptive Fisher exact p-value was **9.739516627789763 × 10⁻⁷**. The interval and p-value quantify this observed table under the named methods. They do not account for coverage selection, potential sample structure, or tissue and pipeline differences. The small p-value adds little to the established splice mechanism, while the four-carrier interval remains wide. [Newcombe interval method](https://pubmed.ncbi.nlm.nih.gov/9595617/)

## Skip fraction

Per linked donor, the fraction was S/(S+(I+O)/2), where S is the exact skip count and I/O are counts for the two usual junctions. Fractions are undefined when the denominator is zero. Four of four C/T donors had a defined fraction. The median was **146/253 (57.71%)** and the range was **0% to 65.0%**. Among C/C donors, **425** had defined fractions, all zero, and **18** had zero denominators. The fraction is a junction-read summary. An all-zero denominator is undefined, and a defined zero does not establish adequate coverage. The donor-identified table stays private.

## Separate verification and remaining questions

The GRCh37 audit involved four available Geuvadis carrier runs and no noncarriers. It observed the skip in all four runs, including two distinct splice-supporting fragments in the run with an indexed zero. Two original run alignments were unavailable. The alignment annotations and the source of the discrepancy remain unresolved. Report the result as a comparison between alignment sources using the same Geuvadis libraries. MAGE has confirmed DNA candidates and no measured RNA replication result. The Rivas supplementary comparison remains unverified. Neither a priority claim nor a submission decision follows from the Stage 3 results. [Separate GRCh37 audit](../stage2/grch37/verification_report.md)

GenomeIndia GI-DB is supplementary population-frequency context. The gene response reached 5,000 rows, the location API returned a quota error, and the two control counts were verified in the browser. The historical API field freq agreed with ALT AC/AN in the pilot and NS_GT exceeded NS. No GI-DB rows enter this analysis. [GenomeIndia pilot](../../results/README.md)
