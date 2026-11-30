# Computational workflow

- `fetch.py` and `audit.py` query and audit the bounded GI-DB access pilot.
- `dpyd_controls.py` records Ensembl, Broad SpliceAI/Pangolin, GTEx, ENA and targeted Snaptron inputs.
- `summarize_dpyd_controls.py` summarizes junctions and builds local Geuvadis genotype/run links.
- `dpyd_junction_samples.py` and `link_dpyd_exon14.py` resolve selected indexed junction records to runs and genotype-confirmed donors.
- `dpyd_rs3918290_donors.py` performs the prespecified coverage-aware comparison.
- `aggregate_donor_results.py` exports group counts without donor or run identifiers.

See [reproducibility](reproducibility.md) for commands and local output handling.
