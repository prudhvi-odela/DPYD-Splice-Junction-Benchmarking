# Detection of DPYD splice events in genotype-linked public RNA sequencing

Working manuscript and validation record | 4 December 2026

## Structured abstract

**Background.** Established DPYD splice variants offer positive controls for evaluating whether public genotype-linked RNA sequencing recovers the expected molecular event when local transcript coverage is limited.

**Methods.** The existing Geuvadis benchmark aggregated repeated runs at the donor level and queried the exact GRCh38 exon 13→15 junction for rs3918290. Zero skip reads were interpretable only when both canonical junctions passed a local read threshold. For this extension, we joined MAGE and Geuvadis run metadata to Ensembl 1000 Genomes Phase 3 genotypes for rs3918290 T and rs75017182 C, counted donors unique to MAGE relative to the Geuvadis metadata, and queried the exact downstream rs75017182 pseudoexon boundary in the SRA recount3 Snaptron index.

**Results.** In the repository's Geuvadis analysis, the exon 13→15 junction was observed in 3/4 heterozygotes and 0/18 coverage-qualified noncarriers at the five-read threshold. Seven noncarriers were insufficiently covered. The new metadata join identified 638 MAGE donors absent from the Geuvadis metadata, including two rs3918290 T carriers and six rs75017182 C carriers. These are genotype-confirmed candidates for RNA analysis. The exact downstream rs75017182 pseudoexon boundary appeared in two indexed SRA runs with 73 total reads, neither matched to the retrieved Geuvadis or MAGE run lists. Genotypes for those two indexed runs were unresolved.

**Conclusions.** The Geuvadis result corroborates a known DPYD splice event and illustrates how local coverage changes the interpretation of zero reads. The MAGE metadata establish a feasible donor-disjoint follow-up. Replication of the splice events requires read-level measurement in those donors.

## Results

### Geuvadis exon 14 skipping remains detectable under three coverage rules

| Minimum reads at each canonical junction | Carriers with a detected skip / interpretable carriers | Noncarriers with a detected skip / interpretable noncarriers | Insufficient coverage, carriers / noncarriers |
|---|---:|---:|---:|
| 3 | 3/4 | 0/22 | 0 / 3 |
| 5 | 3/4 | 0/18 | 0 / 7 |
| 10 | 3/3 | 0/10 | 1 / 15 |

Source: published repository aggregate TSV. In the original classification, a positive junction read can establish an observed skip even when canonical coverage is low. The canonical thresholds govern interpretation of zero reads. Consequently, the 3/3 at threshold ten represents exclusion of one low-coverage zero and should not be described as improved sensitivity. Report all donor categories at each threshold. [Aggregate TSV](https://github.com/prudhvi-odela/DPYD-Splice-Junction-Benchmarking/blob/main/results/rs3918290_donor_summary.tsv)

### MAGE yields non-overlapping carrier candidates

| GRCh38 alternate allele | Geuvadis carrier candidates | All MAGE carrier candidates | MAGE carriers absent from Geuvadis metadata |
|---|---:|---:|---:|
| rs3918290 T, chr1:97450058 C>T | 4 | 3 | 2 |
| rs75017182 C, chr1:97579893 G>C | 18 | 11 | 6 |

The source metadata contained 731 MAGE and 464 Geuvadis donor identifiers, with 93 identifiers shared. All 731 MAGE identifiers matched a Phase 3 record for each queried variant. The join excluded the two obsolete swapped libraries listed by the MAGE authors. This screen counts carriers per allele. It does not count events, establish biological independence beyond donor ID disjointness, or imply usable DPYD coverage. Use the corrected library manifest and cross-check target genotypes with the high-coverage MAGE release before locking sample inclusion. [MAGE paper](https://doi.org/10.1038/s41586-024-07708-2) · [Sample correction notice](https://github.com/mccoy-lab/MAGE#-2026-03-27-important-notice---sample-swap-) · [MAGE ENA metadata](https://www.ebi.ac.uk/ena/browser/view/PRJNA851328)

### The SRA index cannot complete the HapB3 carrier validation

The exact GRCh38 downstream intron chr1:97573971–97579893 returned two indexed runs, with four and 69 reads. Both run identifiers mapped to studies outside the retrieved Geuvadis and MAGE run lists. This lookup provides evidence that the junction has been observed in the index. A genotype-linked pseudoexon result requires both boundaries in the same donor, with strand, unique mapping and local coverage verified. Two short-read junctions establish boundary evidence. Reads or fragments spanning both boundaries provide stronger evidence that they occur in a single RNA molecule. [Snaptron methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5870547/) · [Published HapB3 functional evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC6138243/)

## Input and compute feasibility

ENA lists compressed read files for the selected carrier libraries. The two rs3918290 libraries total 6.17 GiB, and the six rs75017182 libraries total 17.03 GiB, counted separately per allele before adding controls. No submitted alignment URL was listed for these runs. A byte-range inspection of the 59.5 GB MAGE Zenodo archive directory located filtered, normalized LeafCutter splicing matrices, which do not by themselves supply the raw exact-junction counts and covered-zero denominators required here. No MAGE read-level alignment or event counts were generated in this checkpoint. [MAGE processed data](https://zenodo.org/records/10535719) · [MAGE raw read project](https://www.ebi.ac.uk/ena/browser/view/PRJNA851328)

## Analysis to lock before inspecting MAGE reads

1. **Primary replication.** Verify the two non-overlapping rs3918290 carrier genotypes in high-coverage GRCh38 calls. Select noncarriers from the same MAGE populations and sequencing batches where feasible, before looking at target-junction reads. Flag relatives and report the eligible donor flow. The overlap set can provide a separate technical concordance analysis and stays out of primary replication.
2. **Second molecular event.** Analyze rs75017182 using the six MAGE-only carrier candidates. Freeze both expected pseudoexon boundaries and the canonical junction. Report each boundary separately, co-occurrence within a donor and spanning fragments when available. Characterize the 18 Geuvadis carrier candidates separately if raw data or a suitable junction matrix are available.
3. **Read verification and missingness.** Prefer indexed alignments with traceable source and reference provenance. Otherwise use one pinned splice-aware alignment workflow on the selected public libraries. Keep unique mapping, strand and junction overhang explicit. Pool technical runs by donor. Report exact read counts, coverage failures, observed versus covered zero calls, and a sensitivity analysis that applies the same coverage threshold to both positive and zero calls. Keep the original Geuvadis rule as a named comparator.
4. **Benchmark extension.** A broader methods article needs a prespecified panel of established positive events and suitable comparison variants with genotype and RNA coverage in an independent cohort. Compare annotation-only and predictor-based prioritization against exact junction recovery. Separate correctness of predicted coordinates from RNA detectability. With two or six candidate carriers, report descriptive proportions and exact intervals, and treat any group tests as exploratory.
5. **Publication decision.** If read-level work confirms the known junction in non-overlapping MAGE donors and supplies interpretable evidence for the second event, consider an original research submission focused on cross-cohort detectability. A short methods or research report remains the appropriate scale if only one variant and one tissue can be evaluated. If MAGE coverage is inadequate, report that limitation and keep the claim at workflow corroboration.

## Prior work and scope

DPYD exon 14 skipping in an rs3918290 heterozygote was demonstrated in patient cDNA, and rs75017182-associated aberrant splicing has been quantified experimentally. Genotype-to-junction analyses in Geuvadis also precede this work. Check the earlier Geuvadis supplementary datasets by rsID and exact junction before making any priority claim. The proposed contribution is a reproducible, coverage-aware comparison of exact event recovery across public cohorts. The two GI-DB frequency lookups are supporting context. This study does not measure tumor or liver splicing, drug toxicity, or clinical assay sensitivity. [Original DPYD heterozygote report](https://pubmed.ncbi.nlm.nih.gov/9470816/) · [Genotype-linked splice study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6028136/) · [Geuvadis variant impact study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4537935/)
