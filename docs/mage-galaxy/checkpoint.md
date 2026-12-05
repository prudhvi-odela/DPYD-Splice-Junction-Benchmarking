# Galaxy MAGE pilot status

As checked on 5 December 2026 IST, the single-library STAR feasibility job for the public accession specified in the addendum was running on Galaxy Main. The matching GENCODE v38 GRCh38 FASTA and GTF and both ENA mates were staged. Two direct mate 2 imports failed with connection errors. Galaxy SRA extraction failed with a worker disk limit. An alternate ENA import succeeded. Its SHA-256 matched the independently completed local copy, whose byte count and MD5 matched the official ENA file report.

The submitted wrapper command confirmed a custom annotated index, 100-base junction overhang, paired reads, Basic two-pass, NH/HI/AS/nM tags and unique MAPQ 255. It produces a coordinate-sorted BAM and specifies no explicit read group. Review the wrapper settings and verify compatible name sorting, fixmate, coordinate sorting, duplicate marking and indexing before applying the locked counter.

Alignment outputs were pending at the last check. No MAGE junction outcomes were inspected. This job covers one library and the independent MAGE donor comparison remains pending.
