# Stage 1 literature review and access record

5 December 2026 (India Standard Time). Stage 1 searched published literature and inspected publicly available supplementary material. No new Geuvadis or MAGE junction analysis was run. The existing repository figure is included in the handoff as baseline evidence.

## Access at this stage

Accessible material included the local repository and public baseline, PubMed and Europe PMC responses, selected full texts and supplements, the E-GEUV-1 archive manifest, and the public GTEx summary endpoint. Access to a bibliographic record or archive manifest is recorded separately from access to its data files. Controlled GTEx person-level data, MAGE read-level measures and both cohorts' verified carrier BAMs remain unverified for this project.

## Decision

Proceed to Stage 2 only after approval. The strongest defensible framing is coverage-aware recovery of an established event. Biological mechanism, genotype-linked Geuvadis splice analysis, and public RNA evidence at this allele all have precedents. We did not verify an earlier report of this exact exon 13-to-15 Geuvadis comparison with these donor denominators and explicit zero-read rules. That narrow observation is bounded by unresolved supplements and incomplete search coverage. It cannot support a priority claim.

## Closest previous studies

- Vreken et al. observed the exon deletion in cDNA from a heterozygous patient. This establishes prior molecular evidence for the same skipping mechanism. [PubMed record and abstract](https://pubmed.ncbi.nlm.nih.gov/9470816/)
- Rivas et al. analyzed how variants affect RNA, including exon skipping, using Geuvadis and GTEx. The author-hosted full paper was opened. Its supplementary data were listed, but the publisher returned HTTP 403 and Europe PMC reported that the article was not open access for supplemental retrieval. The variant-level overlap remains UNVERIFIED. [Full paper](https://compbio.mit.edu/publications/Rivas_Science_15.pdf)
- Zhang et al. compared correct-junction read counts between carriers and homozygous-reference donors in Geuvadis and GTEx; its studied positions and statistical question differ. The article text and supplement inventory were opened. The exact target was not adjudicated in its attachments. [Article](https://genome.cshlp.org/content/28/7/968)
- Shiraishi et al. already reported the exact GRCh38 chr1:97450058 C>T allele in an RNA-based intron-retention screen. Supplementary Data 3 and 4 both list it, with a field named Detected_Count equal to 15. This is a count from their screen, with a different event definition. It provides no count of Geuvadis carriers with the exon 13-to-15 skip. [Paper](https://www.nature.com/articles/s41467-022-32887-9) · [Supplementary Data 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-32887-9/MediaObjects/41467_2022_32887_MOESM6_ESM.txt) · [Supplementary Data 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-32887-9/MediaObjects/41467_2022_32887_MOESM7_ESM.txt)

## Search and supplement scope

The search log records PubMed ESearch, Europe PMC, native bioRxiv and public bioRxiv fallback searches. Broad Europe PMC queries exposed the first 100 records and were used for discovery. The tighter exact-marker search returned four records, including Shiraishi and three conference-abstract collections. The collections were not exhaustively adjudicated. Native bioRxiv search returned HTTP 403. The web index and Europe PMC preprint subset gave partial coverage. Query result counts are database counts, not counts of studies supporting the result. This is a reproducible, bounded overlap review. It was single-reviewer and no claim of systematic completeness is made.

- Geuvadis. Opened the source paper and E-GEUV-1 processed-data manifest. Checked all 116,079 EUR373 and 4,149 YRI89 rows in the significant transcript-ratio QTL tables after verifying both archive MD5 checksums against EBI. The literal scan found no match to the target rsID, candidate coordinates, DPYD symbol, or Ensembl gene ID. These FDR-filtered QTL tables do not answer whether a known rare event can be recovered in an exact junction lookup. The Monlong sQTLseekeR supplementary PDF had no literal DPYD marker on text search, and complete association outputs were not verified. [Geuvadis paper](https://www.nature.com/articles/nature12531) · [E-GEUV-1 archive](https://www.ebi.ac.uk/biostudies/studies/E-GEUV-1) · [sQTLseekeR paper](https://www.nature.com/articles/ncomms5698)
- GTEx. Opened the consortium atlas and portal methods. Both version-specific public singleTissueSqtl queries returned HTTP 200 and zero displayed rows for chr1_97450058_C_T_b38. This service check establishes no inference about whether the association was tested, or whether the junction occurs. Complete nominal all-pairs summaries, supplementary locus-level evidence and controlled paired samples remain UNVERIFIED. [Atlas](https://www.science.org/doi/10.1126/science.aaz1776) · [Portal methods](https://www.gtexportal.org/home/methods)
- Related methods. LeafCutter demonstrates annotation-free intron quantification and sQTL mapping. FRASER and FRASER 2.0 show prior count-based splicing outlier analysis, including depth-related behavior. Snaptron and recount3 supply infrastructure for exact junction queries and indexed RNA counts. These methods are established components. [LeafCutter](https://www.nature.com/articles/s41588-017-0004-9) · [FRASER](https://pmc.ncbi.nlm.nih.gov/articles/PMC7822922/) · [FRASER 2.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC10716352/) · [Snaptron](https://pmc.ncbi.nlm.nih.gov/articles/PMC5870547/) · [recount3](https://doi.org/10.1186/s13059-021-02533-6)
- MAGE. Opened the author manuscript and project documentation. The cohort has paired RNA-seq and 1000 Genomes genotypes for 731 lymphoblastoid-cell donors. The reported older run labels include a correction, which the locked plan requires. Screening the processed archive or comparing exact junction counts in its candidate carriers is outside this literature-stage outcome. MAGE counts published in the baseline are metadata-screening counts. [MAGE paper](https://doi.org/10.1038/s41586-024-07708-2) · [Project documentation and correction](https://github.com/mccoy-lab/MAGE)

## Unverified items and assumptions

1. Exact Rivas variant-level Geuvadis overlap. Publisher supplemental access and Europe PMC retrieval did not provide the full data files.
2. Exact Zhang supplementary overlap. Europe PMC XML supplied an attachment manifest, but ZIP retrieval timed out and alternate relevant attachment URLs failed. This does not imply the table omits DPYD.
3. Complete Geuvadis nominal all-pairs results, full Monlong locus tables, and complete GTEx atlas sQTL supplements at the target. The inspected transcript-ratio files represent significant results only.
4. Exhaustive bioRxiv, broad search and conference-supplement coverage. Native bioRxiv access returned 403. Conclusions are limited to inspected sources.
5. Source-alignment access, reference builds and identity checks for individual Geuvadis and MAGE BAMs. The Geuvadis archive manifest lists BAM/BAI pairs. Per-carrier usability and reference provenance require Stage 2 checks. No controlled GTEx person-level data were accessed.
6. The baseline splice event uses a one-based closed negative-strand intron. Older files may use GRCh37, alternate interval conventions, or transcript-level identifiers. A literal search cannot resolve all equivalent encodings.
7. MAGE carrier genotypes against high-coverage calls, matched-control eligibility, event measurements, and zero-skip carrier read-level and molecular-identity QC remain UNVERIFIED pending Stage 2. The locked skip fraction is an operational junction-count summary. Its extraction and statistical analysis remain pending.

## Reproduction and artifact map

- The Git plan commit precedes the literature searches. The plan defines donor eligibility, per-event counting, coverage sensitivity, tests, and stage gates.
- The search log, comparison table and claims ledger distinguish source findings from pending claims. The audit script reads saved API and supplement responses. Search and supplement downloads are workspace-local. Supplement access attempts, source signatures and extracted evidence are recorded in the supplement audit.
- The previously generated baseline figure is linked to the aggregate plot data verified at baseline commit 1825ec7. A new figure would imply a new outcome analysis, which was not part of Stage 1.

## Interpretation to carry into the next stage

For HapB3, full detection requires at least one qualifying read at each locked boundary in the same fully linked donor. Report one-boundary-only evidence as partial, even at high canonical coverage. Two boundaries in the same donor establish support for the expected event and do not prove that both boundaries appear on the same RNA molecule. Preserve raw counts separately from these interpretations.
