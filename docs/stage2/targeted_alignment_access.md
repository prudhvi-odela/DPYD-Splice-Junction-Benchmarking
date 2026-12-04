# Stage 2 targeted alignment access

5 December 2026 IST. This follow-up checked access and reference coordinates. Stage 2 remains open. No RNA read records were pulled or counted and no analysis-plan deviation was adopted.

## Search for existing GRCh38 alignments

| Source | Observed result |
| --- | --- |
| ENA analysis records | Queries by primary and secondary study accession for MAGE (PRJNA851328 / SRP382873) and Geuvadis (PRJEB3366 / ERP001942) each returned HTTP 200 and a header without analysis rows. |
| MAGE public archive | The byte-range copy of the ZIP central directory contained all 111 entries reported in ZIP64 metadata. It contained no named BAM, CRAM or alignment index files and no named raw junction files. The documented alternative access route is to contact the project team. |
| recount3 public release | The official Geuvadis metadata prefix listed five metadata objects. The two tested MAGE archive prefixes listed no objects. recount3 documents counts and coverage summaries; its public outputs provide no usable run-level alignment for the locked check. |
| Pantry | The release API listed 42 top-level files and no named alignment files. The authors describe RNA phenotype matrices and association outputs. Inner archive files were not exhaustively audited. |
| South Asian genome study AnVIL workspace | The workspace API returned HTTP 401 without an authorized session. Contents remain UNVERIFIED. No account or permissions were changed. |

Sources: [MAGE access instructions](https://github.com/mccoy-lab/MAGE#data-access), [MAGE archive](https://zenodo.org/records/10535719), [recount3 raw outputs](https://rna.recount.bio/docs/raw-files.html), [Pantry archive](https://zenodo.org/records/13922139), [AnVIL workspace as cited by the authors](https://anvil.terra.bio/#workspaces/anvil-dash-research/south-asian-genome).

**Decision:** Keep trying to obtain indexed GRCh38 BAM/CRAM or traceable indexed DPYD-only slices from the alignment owners. The request should cover the matched controls as well as carriers, both HapB3 junctions and the canonical intervals. Ask for run-to-file provenance, assembly and reference checksums, aligner and version, read-group information, and access terms. A per-junction summary can supplement the evidence but cannot establish read-level verification. No external message was sent.

## GRCh37 fallback readiness only

Ensembl assembly mapping of each flanked intron returned a single contiguous, equal-length mapping from GRCh38 to GRCh37. Re-extraction of the GRCh37 reference sequence confirmed negative-strand GT–AG for each mapped junction. All four exact-name archived legacy BAM indexes responded to bounded range requests with valid BAI signatures.

| Junction | GRCh37 one-based closed intron | Negative-strand motif |
| --- | --- | --- |
| Exon 13 to 15 skip | chr1:97,848,018–97,981,281 | GT–AG |
| Canonical I | chr1:97,915,780–97,981,281 | GT–AG |
| Canonical O | chr1:97,848,018–97,915,614 | GT–AG |

The public BAM inventory still covers four of six original carrier runs. Before pulling any reads, obtain explicit approval and timestamp a separate deviation that keeps the primary GRCh38 plan intact. Preserve the locked MAPQ, anchor, flag, NH and strand rules. Report per-run concordance and retain absent runs as unresolved. Keep historical recount3 counts and legacy alignment counts as separate measurements. Donors represented by incomplete run sets cannot receive a verified donor-level zero. This fallback is a technical consistency check within Geuvadis and does not address MAGE replication.
