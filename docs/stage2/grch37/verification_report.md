# Stage 2 Geuvadis GRCh37 read verification

The approved, timestamped deviation was committed as c89485e before regional RNA read extraction or counting for this check. This analysis used archived E-GEUV-1 alignments for four of the six original carrier runs. The locked GRCh38 plan, and the historical GRCh38 results, are preserved in their original scope.

## Results

All four queryable legacy BAMs had filtered reads spanning the exact exon 13 to 15 junction. The corresponding historical index had skip reads in three of those same four runs. The other two historical runs were unavailable in the original archive under their exact run-library names and were excluded from the paired comparison. Counts are reads, with separate fragment counts in the filters file. S is the exon 13 to 15 skip. I is exon 13 to 14. O is exon 14 to 15.

| RNA run | Historical S / I / O | Legacy S / I / O |
| --- | --- | --- |
| ERR188320 | 7 / 4 / 5 | 9 / 5 / 7 |
| ERR188075 | 7 / 5 / 3 | 6 / 6 / 6 |
| ERR204857 | 6 / 4 / 2 | Archive pair unavailable |
| ERR188134 | 4 / 4 / 3 | 3 / 5 / 3 |
| ERR204840 | 5 / 4 / 4 | Archive pair unavailable |
| ERR188137 | 0 / 5 / 5 | 2 / 8 / 5 |

The four available runs represent four donors. Two donors have complete run sets and the other two have one of two original runs available. For the two incomplete donors the legacy values are observed-run subtotals. Two unavailable runs account for 11 historical skip reads. RNA runs were never treated as independent donors.

## Discrepancy investigation

All four paired runs had at least one numerical difference, including the skip count. Across the four paired runs the historical S/I/O totals were 18/18/16 and the legacy totals were 20/24/21. The ordered filter audit shows where anchor filtering reduced canonical and skip counts. On ERR188137, neither skip read was lost at any locked filter. Both passed the locked numeric MAPQ threshold and had the exact 133,264-base splice gap. They represent two distinct read names, hence two fragments. Their anchor pairs were 52/24 and 37/39 aligned bases. Both anchor sequences matched the independent GRCh37 reference bases at the aligned positions. Each SAM NM tag nevertheless reported 1. The cause of that tag discrepancy was not verified. One record reported MAPQ 255, which denotes unavailable mapping quality in SAM, and the other reported 180. Neither record supplied NH or a strand tag. The unique negative-strand GT–AG motif was the strand evidence. These are evidence limitations and the locked count was retained.

The archive SAM headers identify the GEM-to-SAM converter. The historical result comes from recount3/Monorail, which uses STAR on GRCh38. Reference build, aligner and counting procedures differ. Those are method differences that could contribute to the discrepancy. The historical index cannot identify the read names, so the fate of either legacy read in the historical alignment is UNVERIFIED. Targeted verification used a 249,250,621-base chr1 dictionary, individually MD5-verified BAI files, confirmed HTTP byte ranges and BGZF blocks with verified record boundaries. It did not verify whole-BAM checksums or molecular sample identity.

## Interpretation

The same exact skip junction was recovered in the three available runs already positive in the historical index, and two reads were found in the available legacy BAM for the historical zero run. Describe the latter as a pipeline-dependent detection discrepancy. The historical Geuvadis primary comparison remains 3/4 versus 0/443 within its original index. No comparable legacy BAM analysis of noncarriers was performed. This is a within-cohort, same-library alignment comparison. Independent MAGE RNA replication, complete GRCh38 read verification, molecular identity and Stage 3 remain pending. No new hypothesis tests were run.

## Audit and reproduction

Direct index downloads and some parallel range requests timed out or were incomplete. The indexes were recovered using resumed and bounded byte-range transfers, then matched the official manifest MD5. Direct samtools access was attempted with an initial contig alias that does not match the verified BAM headers. The final method reconstructed only the buffered BAI chunks from bounded source ranges, verified decompression and record boundaries, and used samtools 1.19.2 to select chr1:97848017–97981282 from the indexed regional stream. Some regional requests also timed out and resumed from verified ranges. The first partial cohort pass completed for two runs and was superseded by the completed four-run pass. The reference-anchor diagnostic was performed only on ERR188137 to investigate the zero-to-positive discrepancy, without changing any endpoint or counting filter.

The source BAM and index basenames are fixed in the deviation. The retrieval script expects a saved header slice, matching BAI checksum and the archive URL. The counting script uses only SAM files accompanied by a completion marker created after successful reconstruction, indexing and samtools region extraction. The run table, donor table, filter audit and anonymized alignment profiles contain no read names or sequences. Raw slices and read names remain private.

Sources: [Original Geuvadis archive](https://www.ebi.ac.uk/biostudies/studies/E-GEUV-1), [recount3 methods](https://doi.org/10.1186/s13059-021-02533-6), [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf).
