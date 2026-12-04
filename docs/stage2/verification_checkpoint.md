# Stage 2 verification checkpoint

5 December 2026 IST. The analysis plan was locked in commit 20be55a. Study outcomes in this report use the existing baseline unless identified as a new Stage 2 measurement. Stage 2 DNA and metadata checks succeeded. RNA replication and individual read-level verification are **UNVERIFIED**. No new RNA counts, p-values or clinical estimates were computed.

## Carrier and comparator inventory

| Cohort and event | 30× heterozygotes | Selected reference homozygotes | Same batch and population | Population-only controls | New GRCh38 RNA outcomes |
| --- | ---: | ---: | ---: | ---: | --- |
| Geuvadis rs3918290 carriers | 4 | Original baseline comparison | — | — | UNVERIFIED |
| MAGE rs3918290 | 2 | 10 | 2 | 8 | UNVERIFIED |
| MAGE rs75017182 | 6 | 29 | 4 | 25 | UNVERIFIED |

The corrected MAGE metadata contained 731 donor IDs, 638 absent from the 464-donor Geuvadis metadata. The MAGE 2020 high-coverage phased callset carried PASS at both exact alleles. It confirmed all eight previously screened candidates and all four original Geuvadis heterozygotes. The two exact allele genotype classifications in the 2022 phased derivative agreed for all 638 MAGE-only donors. The derivative has no site FILTER entry on these records and served only as a concordance check. The locked rule produced no shared comparison donors between the two MAGE events. One rs75017182 matching slot remained unfilled after the within-population pool was exhausted. These are metadata assignments and DNA calls. They establish neither independent RNA recovery nor molecular RNA sample identity. [IGSR 30× resource](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) · [MAGE paper](https://www.nature.com/articles/s41586-024-07708-2) · [Corrected MAGE manifest](https://github.com/mccoy-lab/MAGE)

## Reference and alignment checks

Ensembl transcript ENST00000370192.8 verified the canonical flanks and exon 13-to-15 skip interval for rs3918290. The GRCh38 sequence supported GT–AG at all three rs3918290 intervals. For rs75017182, the planned downstream boundary has CT–AG on the negative strand of the reference, while the verified alternate allele changes that dinucleotide to GT–AG. This is a sequence-level motif check. It is not RNA evidence. A reference motif alone cannot resolve strand at that downstream boundary. Use concordant splice-strand tags or independently verified library orientation, and label unresolved reads accordingly. A positive HapB3 event requires qualifying support at both boundaries in the same donor. Same-fragment evidence is a separate observation.

Four of six original Geuvadis RNA carrier runs had an exact-name BAM and index pair in the published archive, covering all four donor IDs. HTTP byte-range retrieval recovered four headers. All four displayed chromosome 1 length 249,250,621, consistent with GRCh37. The locked GRCh38 length is 248,956,422. The other two runs lacked exact-name archive matches. No read-level outcome was extracted from the GRCh37 files. [E-GEUV-1 archive](https://www.ebi.ac.uk/biostudies/studies/E-GEUV-1)

The ENA reports list paired FASTQs for all 53 selected runs and no submitted BAM/CRAM for the MAGE runs. A bounded HTTP range probe eventually verified raw-file access for one MAGE and one Geuvadis library. No suitable, public, sample-linked GRCh38 alignments were located. The exact selected compressed-read total is 164,090,189,473 bytes before reference, indices or alignment scratch. The shared Windows volume had 3,534,118,912 bytes free during the check. Neither whole-library realignment nor the locked cohort comparison ran here. The exact paired sizes and group totals are in alignment_inventory.json. Candidate runs with missing measurements are unresolved, not zero.

## The zero-skip Geuvadis carrier

The existing index still shows 0 exact skip reads and 5 reads at each canonical junction for this donor. Phase 3 and the phased high-coverage release agree that the target genotype is heterozygous. The unphased joint VCF regional attempt returned a header without target records. The annotation-only VCF returned both sites with PASS but did not expose per-donor genotype fields. Per-donor depth, allele depths and genotype quality remain **UNVERIFIED**. The archived expression matrix endpoint returned a valid range response, but its full 90,812,592-byte payload was not retrieved. The targeted expression value remains **UNVERIFIED**. Molecular fingerprint, allelic balance and BAM-level coverage remain **UNVERIFIED**. The historical index zero is not evidence that the splice event is biologically absent.

## Gate

Proceed with read verification only where traceable GRCh38 alignments or adequate compute are available. The external runbook specifies how to regenerate the donor manifest, realign the approved libraries and extract locked junction counts. Code was syntax-checked and the input checks were run on public data. The full alignment and the BAM junction-counting command were not run on compliant carrier BAMs. The baseline figure is included for reference. No new read-level panel can be drawn from these data. Retain the Stage 1 literature limitations and hold claims of replication or absence until the measurements exist.
