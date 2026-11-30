# Methods

Reference is GRCh38 NC_000001.11 and reverse-strand MANE Select NM_000110.4 / ENST00000370192.8. Donor → acceptor values below are 1-based exonic anchors.

| Control | Forward allele | Expected event and anchors |
|---|---|---|
| rs3918290 | chr1:97450058 C>T | Exon 13 → 15: 97515726 → 97382461 |
| rs75017182 | chr1:97579893 G>C | Exon 10 → cryptic exon: 97593218 → 97579937; cryptic exon → exon 11: 97579894 → 97573970 |
| rs759732624 | chr1:97098486 T>A | Exon 20 → 22: 97193069 → 97082470 |

Broad production basic endpoints ran with GRCh38, a 1,000 bp window and unmasked scores. The service documented GENCODE v50. Requests used exact alleles. Snaptron queries used inclusive intron intervals and the donor comparison required minus-strand junctions.

For rs3918290 the inclusive intron intervals were 97382462–97515725 (skip), 97450224–97515725 (incoming canonical), and 97382462–97450058 (outgoing canonical). Link ENA sample alias to exact genotype and recount3 run identifier. Include all four heterozygotes and five C/C donors per CEU, FIN, GBR, TSI and YRI using ascending SHA-256 of `DPYD-rs3918290-v1:<donor ID>`. Pool technical runs per donor. For zero skip reads require complete run linkage and at least five reads at each canonical junction. Sensitivity thresholds are three and ten. Any observed exact skip read qualifies as observed. [Sources](references.md)
