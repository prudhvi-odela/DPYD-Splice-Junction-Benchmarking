# Coverage-aware detection of DPYD exon 14 skipping in Geuvadis RNA sequencing

## Abstract

**Background.** The rs3918290 T allele is an established cause of DPYD exon 14 skipping. We assessed whether the expected junction could be recovered in public genotype-linked RNA sequencing and how local canonical-junction coverage affected the interpretation of zero reads.

**Methods.** We expanded an existing Geuvadis benchmark from 25 reference homozygotes to all eligible C/C donors within the original five populations. We matched ENA run accessions to recount3 records and linked donors to 1000 Genomes Phase 3 genotypes. We summed technical runs per donor. The primary sensitivity analysis applied the same minimum coverage to both genotype groups at each of the two canonical junctions.

**Results.** Of 464 ENA donor identifiers, 447 had eligible panel membership and an eligible genotype. All 645 runs from these 447 donors mapped uniquely to recount3. The exact exon 13-to-15 junction was detected in three of four heterozygotes and in zero of 443 reference homozygotes in the retrieved index. Under a symmetric five-read threshold, two of three qualifying heterozygotes and zero of 288 qualifying reference homozygotes had a detected skip. One heterozygote with seven skip reads had only four reads at its less-covered canonical junction and was below the threshold. At ten reads, no heterozygote qualified.

**Conclusions.** The expanded Geuvadis comparison supports recovery of the expected exon skip in rs3918290 carriers and shows that coverage selection affects the number of interpretable rare-variant carriers. The results describe detection in indexed lymphoblastoid-cell RNA-seq.

## Methods

The expanded analysis used the eligibility frame of the repository's original comparison: CEU, FIN, GBR, TSI and YRI, exact Phase 3 C/T or C/C genotype, and a verified ENA donor-to-run identity. Seventeen of 464 ENA donor identifiers had no matching population in the Phase 3 panel and were outside the frame. We required an unambiguous recount3 mapping for every run before assigning a donor-level coverage category. The previous 25 noncarriers were reconstructed with the published SHA-256 sampling rule. All six historical aggregate rows matched. The expanded analysis reuses the four carrier donors and is a within-cohort extension. [Original data and methods](https://github.com/prudhvi-odela/DPYD-Splice-Junction-Benchmarking/blob/main/docs/methods.md)

The three coordinates were queried as closed, one-based GRCh38 intron intervals on the negative strand. The skip interval was chr1:97382462–97515725 and the canonical intervals were chr1:97450224–97515725 and chr1:97382462–97450058. Any indexed read at the exact skip interval was counted as an observed skip. Donor counts were aggregated across runs. Under the historical pilot rule, a skip read could establish detection below the canonical threshold. Under the symmetric rule, both canonical junctions had to meet the threshold for all donors before classification as detected or covered with no skip. Thresholds were 3, 5 and 10, and we used 5 for the headline sensitivity comparison to match the original pilot threshold. [Snaptron methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5870547/)

## Results

### Donor and run flow

| Stage | Donors | RNA runs |
| --- | ---: | ---: |
| ENA metadata, PRJEB3366 | 464 | 667 |
| Eligible genotype and panel membership | 447 | 645 |
| All runs linked to recount3 | 447 | 645 |
| C/T heterozygotes | 4 | 6 |
| C/C reference homozygotes | 443 | 639 |

### Symmetric coverage sensitivity

| Minimum reads at each canonical junction | C/T skip / covered zero / low coverage | C/C skip / covered zero / low coverage |
| ---: | ---: | ---: |
| 3 | 3 / 1 / 0 | 0 / 368 / 75 |
| 5 | 2 / 1 / 1 | 0 / 288 / 155 |
| 10 | 0 / 0 / 4 | 0 / 150 / 293 |

Under the historical five-read rule, the expanded contrast was 3/4 heterozygotes and 0/288 coverage-qualified reference homozygotes. Under the symmetric five-read rule, the contrast was 2/3 and 0/288, with one heterozygote below threshold despite seven skip reads. The other positive heterozygotes had 13 and nine skip reads, with minima of five and seven reads across their two canonical junctions. The remaining heterozygote had five reads at each canonical junction and zero skip reads. In the three populations with a carrier (CEU, FIN and TSI), none of the 150 five-read-qualified C/C donors had an exact skip. This within-cohort check is descriptive. The exact binomial 95% intervals for the symmetric five-read proportions were 9.4%–99.2% for 2/3 and 0%–1.27% for 0/288. These intervals describe uncertainty for the observed groups and do not adjust for how coverage determines inclusion.

### Figure legend

**Figure 1. Exact exon 13-to-15 junction reads by genotype and canonical-junction coverage.** The horizontal axis shows the smaller canonical-junction read count for each donor. The vertical axis shows exact skip reads. Each marker represents one or more donors at the same coordinates, with marker area increasing with donor count. The shaded region denotes fewer than five reads at one or both canonical junctions. The x-axis uses a symmetric log scale with linear spacing near zero.

## Interpretation and scope

The comparison gives substantially more reference-homozygote evidence than the published repository pilot. The carrier count remains four. Coverage selection changes which carriers can be assessed under the symmetric rule and may be influenced by loss of canonical splice reads, so the threshold analysis is a sensitivity check. A covered zero represents no exact skip reads detected in these indexed data. This design cannot estimate clinical assay sensitivity, establish liver splicing, or demonstrate an independent biological replication. The two GenomeIndia variant counts are cohort-frequency context. The exact Geuvadis priority claim remains open pending review of earlier supplementary data. [Established DPYD mechanism](https://pubmed.ncbi.nlm.nih.gov/9470816/) · [Prior Geuvadis genotype-linked splicing analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC4537935/)

## Reproduction

Run the analysis with Python 3.10 or later. The analysis itself uses only the standard library. The figure and historical-pilot verification script requires Matplotlib 3.6 or later. The aggregate release includes no donor or run identifiers.

```sh
python scripts/expand_geuvadis_dpyd.py --download --inputs local/geuvadis-inputs --out local/geuvadis-results
python scripts/plot_geuvadis_dpyd.py --results local/geuvadis-results --published-pilot results/rs3918290_donor_summary.tsv
```

The provenance JSON records the source URLs and input SHA-256 digests. Input files can be retained locally for byte-identical replay. Outputs are the aggregate coverage table, aggregate plot input, donor/run flow and sources, and the 300-dpi figure.
