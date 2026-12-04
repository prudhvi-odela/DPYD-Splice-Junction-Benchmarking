# DPYD Splice-Junction Benchmarking

Can splice-associated *DPYD* variant effects be evaluated using publicly available genotype-linked RNA-seq data and exact splice-junction evidence?

*DPYD* encodes dihydropyrimidine dehydrogenase. Established splice-associated alleles provide controls for testing whether computational predictions and RNA evidence can be linked to the same event. This project benchmarks three published controls and performs a donor-level comparison for rs3918290.

## Research report and figures

Start with the [plain-language project history](docs/project_history.md) or [download the Word briefing](docs/DPYD_Project_History.docx). The [locked plan](docs/locked_analysis_plan.md), [read-level audit](docs/stage2/grch37/verification_report.md), [statistical review](docs/stage3/statistical_review.md), and [manuscript draft](docs/stage4/manuscript.md) document the full analysis. Independent MAGE RNA replication remains pending.

[Original coverage plot](results/geuvadis_junction_coverage.png) · [Detection and uncertainty plot](docs/stage3/historical_detection_intervals.png) · [Four-panel manuscript figure](docs/stage4/figure_1_geuvadis.png)


## Expanded Geuvadis result

The expanded comparison included **4 rs3918290 heterozygotes and 443 C/C noncarriers**, with all 645 eligible RNA-seq runs linked to recount3. Using the same threshold of five reads at each canonical junction for both groups, the exact exon 13 to 15 skip was detected in **2 of 3 qualifying heterozygotes** and **0 of 288 qualifying noncarriers**. A fourth heterozygote had seven skip reads and fell below that threshold because the less-covered canonical junction had four reads. At ten reads, no heterozygote qualified.

[Methods and results](docs/geuvadis_expanded_results.md) · [Aggregate table](results/geuvadis_coverage_summary.tsv) · [Figure](results/geuvadis_junction_coverage.png)

The extension uses the same Geuvadis carrier donors as the pilot. The [MAGE eligibility check](docs/mage_replication_feasibility.md) identifies additional carrier candidates for future RNA-level validation. [GenomeIndia results](results/README.md) provide aggregate allele-frequency context.

## Original pilot result

The exact exon 13 → 15 junction was detected in **3 of 4 rs3918290 heterozygotes** in Geuvadis lymphoblastoid RNA-seq. The five positive runs represented three people. At the primary threshold of **at least five reads at each canonical junction per donor**, no skip reads were detected in **18 adequately covered noncarriers**. Seven additional noncarriers had insufficient coverage. All **40 runs from 29 donors** linked. The fourth carrier had zero skip reads and five reads at each canonical junction. It passed the primary threshold and had insufficient coverage at the stricter threshold of ten. [Aggregate results](results/rs3918290_donor_summary.tsv) · [Interpretation](docs/results_and_interpretation.md)

## Data and workflow

1. Establish exact GRCh38 alleles and expected junctions for rs3918290, rs75017182 and rs759732624 against the reverse-strand MANE transcript.
2. Query hosted SpliceAI and Pangolin, GTEx and the Snaptron junction index. The benchmark also used Ensembl and limited GI-DB summary queries. Predictor scores suggest splice-site changes. A split read supports a junction, and a donor-genotype join ties that observation to a genetic group.
3. Link Geuvadis RNA runs through ENA, 1000 Genomes Phase 3 genotypes and recount3 identifiers. Compare all four heterozygous donors with five prespecified noncarriers from each of five Geuvadis populations.
4. Sum repeated RNA runs within each person and classify outcomes using exact skip reads and canonical-junction coverage. Insufficient coverage leaves zero skip reads uninterpretable.

The original analysis scripts use **Python 3.13.3 and its standard library**. The expanded analysis uses Python 3.10+ and the figure requires Matplotlib 3.6+. SpliceAI and Pangolin were accessed through Broad's hosted service. RNA evidence uses existing junction indexes. [Methods](docs/methods.md) · [Workflow](docs/computational_workflow.md) · [Data sources](metadata/sources.md)

## Interpretation and limitations

This is computational workflow validation using established variants. The small cohort, lymphoblastoid tissue and shallow local RNA coverage limit inference about assay sensitivity, liver biology, clinical outcomes and other variants. The coverage threshold is operational. A covered zero means no skip was detected in the indexed evidence. The two other controls have published molecular evidence, but the inspected public sources did not verify the complete event in linked carriers. The GI-DB gene response reached its 5,000-row cap. Its 4,416 intronic SNVs were left unscreened. [Limitations](docs/limitations.md)

## Reproduce

Follow [the reproducibility guide](docs/reproducibility.md) to obtain public inputs locally or reuse a separately retained historical snapshot. Only aggregate outputs are included. Hosted endpoint revisions and source data can change, and immutable predictor model builds were unavailable.

| Path | Contents |
|---|---|
| `scripts/` | Bounded data requests, benchmark summaries, sample linkage, donor analysis and aggregate export |
| `results/` | Aggregate donor-level findings and interpretation notes |
| `docs/` | Background, question, methods, results, limitations and reproduction instructions |
| `metadata/` | Source URLs, access notes and historical input checksums |
| `environment/` | Python version specification |

[Research background](docs/research_background.md) · [Research question](docs/research_question.md) · [References](docs/references.md) · [Citation](CITATION.cff)
