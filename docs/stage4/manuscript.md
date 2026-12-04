# Coverage-dependent recovery of the DPYD exon 14 skip in Geuvadis RNA sequencing

> Working short-report draft for author review. Journal submission is on hold.

## Abstract

**Background** The established DPYD splice-donor variant rs3918290 provides a positive control for detecting exon 14 skipping in public genotype-linked RNA sequencing.

**Methods** We retrospectively examined the exact exon 13→15 junction in Geuvadis lymphoblastoid cell libraries and compared donor-level detection under different canonical-junction coverage rules. We separately inspected available archived GRCh37 alignments from the same carrier libraries.

**Results** The historical index detected the skip in 3 of 4 heterozygotes (exact 95% confidence interval, 19.41%–99.37%) and 0 of 443 reference homozygotes. A symmetric five-read rule excluded one heterozygote with seven exact skip reads and left 2 of 3 carriers and 0 of 288 noncarriers with a detected skip. One RNA run with zero indexed skip reads had two distinct fragments spanning the expected junction in its archived alignment.

**Conclusions** Coverage rules changed which donors qualified for comparison, and an indexed zero disagreed with the archived alignment for one run. Independent RNA replication remains pending.

## Introduction

DPYD rs3918290 (DPYD*2A, GRCh38 chr1:97,450,058 C>T) disrupts the donor after exon 14, and earlier patient cDNA studies documented the exon deletion [1]. Previous work assessed variant-associated splice disruption in Geuvadis and GTEx [2]. Other studies compared correctly spliced junction reads in carriers and homozygous reference individuals [3]. A separate public-transcriptome screen reported the exact rs3918290 allele in an intron-retention analysis [4]. We asked whether the expected exon 13→15 skip was detectable in genotype-linked public RNA sequencing and how eligibility rules and the source of the alignment changed the interpretation of low read counts.

## Methods

We used public Geuvadis lymphoblastoid-cell RNA sequencing from ENA PRJEB3366 [5]. We linked ENA runs to recount3 and 1000 Genomes Phase 3 genotypes, retained exact C/T or C/C genotypes in CEU, FIN, GBR, TSI and YRI, and summed linked runs within donor. Snaptron/recount3 supplied the exact negative-strand junction counts [6,7]. The GRCh38 one-based closed introns were chr1:97,382,462–97,515,725 for the skip, chr1:97,450,224–97,515,725 for the exon 13→14 junction and chr1:97,382,462–97,450,058 for the exon 14→15 junction.

The primary endpoint was one or more exact indexed skip reads among all linked eligible donors. In the coverage-qualified comparison, a zero was classified as interpretable when both canonical junctions had at least five reads, and positives were retained regardless of canonical coverage. We repeated the coverage check at 3, 5 and 10 reads and separately applied the same thresholds symmetrically to positives and zeros. We defined the skip fraction as S/[S+(I+O)/2], where S is the skip count and I and O are the canonical counts, with a zero denominator recorded as undefined. We computed two-sided exact binomial intervals for detection and a Newcombe hybrid Wilson interval and descriptive two-sided Fisher exact test for the five-read zero-interpretation comparison [8]. These specifications were locked before the additional analyses, after the original Geuvadis result had been observed.

A separately approved and timestamped deviation evaluated four exact archived GRCh37 carrier BAMs and did not change the historical analysis. We counted exact CIGAR N operations with at least eight contiguous aligned bases on both sides and nominal MAPQ ≥20, excluded unmapped, secondary, supplementary, duplicate and vendor-failed records, and required NH=1 when recorded. Strand used alignment tags when available and the unique reference splice motif otherwise. Within each run we identified distinct fragments by read name and interpreted MAPQ 255 as unavailable mapping quality [9].

## Results

Of 464 donor IDs, 447 met the eligibility criteria and all 645 linked RNA runs had an unambiguous index mapping. The exact skip was detected in 3/4 C/T heterozygotes (19.41%–99.37% exact 95% CI) and 0/443 C/C donors (0%–0.829%). At five canonical reads, 155 noncarrier zeros were below the threshold, giving 3/4 versus 0/288 with the zero-interpretation rule. The symmetric rule excluded a carrier with seven skip reads and four reads at the less-covered canonical junction, yielding 2/3 versus 0/288. Under a symmetric ten-read rule, no heterozygotes qualified. For the five-read zero-interpretation comparison, the detection difference was 75.0 percentage points (95% CI, 30.04–95.44) and the descriptive Fisher p-value was 9.74 × 10⁻⁷. The skip fraction was defined for all four carriers, with median 57.71% and range 0%–65.0%. Of 443 noncarriers, 425 had defined fractions of zero and 18 had zero denominators.

All four available carrier RNA runs had at least one exact skip-supporting read in the archived GRCh37 alignment, and two of the six historical carrier runs lacked exact archive matches. The historically zero run, ERR188137, had two distinct fragments with the exact 133,264-base gap and reference-matching anchors of 52/24 and 37/39 bases. One record had MAPQ 255 and the other 180, and neither provided an NH tag or a strand tag. Both NM tags reported one edit despite the reference-matching anchors, leaving the alignment annotation discrepancy and unique mapping unverified. The reason the two alignment sources disagreed remains unresolved. The legacy observations remained outside the historical numerator.

## Discussion

Applying the same canonical-read minimum to both outcomes can exclude an observed junction signal when usual-junction counts are low, as it did for one carrier. The all-eligible comparison describes indexed detection and includes noncarrier zeros with limited local coverage. The same-library disagreement shows that an indexed zero can differ from direct inspection of an archived alignment. The exact overlap with the Rivas variant-level supplementary comparison remains UNVERIFIED.

## Limitations

The historical comparison included four carriers from one lymphoblastoid-cell cohort and gives a wide interval for carrier detection. The small descriptive p-value captures the observed separation in the specified table and provides limited information about recovery in another library. The archived-alignment check reused the original carrier libraries, included no noncarrier BAMs and had two unavailable runs. The GRCh37 archive and the GRCh38 index differ in reference and alignment processing, and a read-by-read reconciliation was unavailable. The operational skip fraction summarizes junction counts and does not estimate transcript-level inclusion. Independent MAGE RNA replication is pending.

## Data and code availability

The original RNA data are available from ENA under PRJEB3366 and the legacy alignments are catalogued in E-GEUV-1 [5]. The project repository provides the baseline workflow, and the locally tagged Stage 3 release records the source URLs, input checksums, aggregate outputs, and commands for replay. The identified donor table and RNA slices are held privately. GenomeIndia GI-DB was used only as supplementary frequency context, with its API cap, quota error and field inconsistencies documented separately.

## Declarations

**AI assistance** OpenAI Codex was used to help retrieve and screen sources, develop and verify scripts, generate data-derived plots and prepare this working draft and its evidence ledger. The human authors must verify the analysis, source interpretation and final language, and confirm the tool details and disclosure before submission.

**Author contributions** Author names, affiliations and CRediT roles require author confirmation before submission. Funding, competing interests and acknowledgements also require author confirmation.

**Ethics and data reuse** This secondary analysis used publicly available data, with identifiable intermediate crosswalks kept private. The required institutional determination and venue-specific data-sharing language remain to be confirmed.

## Figure 1

![Donor flow, historical coverage, skip fractions and legacy alignment evidence](figure_1_geuvadis.png)

Panel A shows cohort selection and run linkage. Panel B plots exact indexed skip counts against the smaller canonical count, with marker area increasing for coincident donor observations and a dashed line marking five reads. Panel C shows median and range among defined donor skip fractions. Panel D is a schematic of the two legacy ERR188137 fragments, with measured anchor lengths and a compressed intron gap.

## References

1. Vreken P et al. Heterozygous DPYD splice-donor variant and exon skipping. *European Journal of Cancer* (1997). [PMID 9470816](https://pubmed.ncbi.nlm.nih.gov/9470816/)

2. Rivas MA et al. Effect of predicted protein-truncating genetic variants on the human transcriptome. *Science* (2015). [DOI](https://doi.org/10.1126/science.1261877)

3. Zhang C et al. Base-specific mutational intolerance near splice sites clarifies the role of nonessential splice nucleotides. *Genome Research* (2018). [PMID 29858273](https://pubmed.ncbi.nlm.nih.gov/29858273/)

4. Shiraishi Y et al. Systematic identification of intron retention associated variants from massive publicly available transcriptome sequencing data. *Nature Communications* (2022). [DOI](https://doi.org/10.1038/s41467-022-32887-9)

5. Lappalainen T et al. Transcriptome and genome sequencing uncovers functional variation in humans. *Nature* (2013). [DOI](https://doi.org/10.1038/nature12531) · [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJEB3366) · [E-GEUV-1](https://www.ebi.ac.uk/biostudies/studies/E-GEUV-1)

6. Wilks C et al. Snaptron: querying splicing patterns across tens of thousands of RNA-seq samples. *Bioinformatics* (2018). [DOI](https://doi.org/10.1093/bioinformatics/btx547)

7. Wilks C et al. recount3: summaries and queries for large-scale RNA-seq expression and splicing. *Genome Biology* (2021). [DOI](https://doi.org/10.1186/s13059-021-02533-6)

8. Newcombe RG. Interval estimation for the difference between independent proportions. *Statistics in Medicine* (1998). [PMID 9595617](https://pubmed.ncbi.nlm.nih.gov/9595617/)

9. SAM/BAM Format Specification Working Group. Sequence Alignment/Map Format Specification. [SAM v1](https://samtools.github.io/hts-specs/SAMv1.pdf)
