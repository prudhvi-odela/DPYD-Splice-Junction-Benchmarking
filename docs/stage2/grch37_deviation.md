# Approved Stage 2 GRCh37 verification deviation

Locked 2026-12-05T01:41:51.6510877+05:30 before retrieving or counting RNA read records. The original GRCh38 plan remains unchanged. This is a separate technical consistency check of original Geuvadis alignments, with no MAGE or Stage 3 endpoint.

## Inputs

E-GEUV-1 processed directory and its manifest, with .bam and .bam.bai for the following exact run-library pairs. Keep donor links private.

| Run | BAM basename |
| --- | --- |
| ERR188320 | HG00185.1.M_111124_5.bam |
| ERR188075 | HG00349.4.M_120208_4.bam |
| ERR188134 | NA12827.3.M_120202_2.bam |
| ERR188137 | NA20812.2.M_111216_6.bam |

ERR204857 and ERR204840 lack exact-run archived pairs. Mark unavailable and do not substitute. Require manifest BAI checksum, archive run linkage, chr1 length 249250621 and verified GRCh37 negative-strand motif. A gene name or donor match alone is insufficient. Report molecular identity as unresolved.

## Junctions and counts

One-based closed GRCh37 introns on chr1. S exon 13 to 15, 97848018–97981281. I exon 13 to 14, 97915780–97981281. O exon 14 to 15, 97848018–97915614. All three verified negative-strand GT–AG. Use indexed regional access. Count exact CIGAR N with MAPQ at least 20, at least eight contiguous aligned bases on both sides, and flags unmapped, secondary, supplementary, duplicate and vendor-failed excluded (mask 3844). Require NH=1 when supplied and report missing NH. Resolve strand by concordant XS/ts or the unique reference motif if tags are absent. Disagreements are unresolved or excluded. Report filtered reads and distinct fragment names within each run, and an ordered filter audit for discrepancies. Retain read identifiers privately. Report zero only after successful region extraction; if strand is unresolved report that separately. No thresholds may change.

Compare each run to historical indexed counts by exact ENA to recount3 linkage. Pool available counts within donor without treating runs as separate donors. Separate complete donors from observed-run subtotals for incomplete donors. Do not turn unavailable libraries into zeros. Differences are documented as comparisons between alignment and counting methods. Stop at Stage 2.
