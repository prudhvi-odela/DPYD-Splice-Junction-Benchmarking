# Reproducibility

Run from the repository root with Python 3.13.3. The scripts use only its standard library. On Windows, substitute `py -3` for `python` if needed. Commands below use example paths. Supply the actual snapshot filename printed by the acquisition script.

## Generate RNA evidence locally

```text
python scripts/dpyd_controls.py
python scripts/summarize_dpyd_controls.py results/<snapshot>.json
python scripts/dpyd_rs3918290_donors.py --snapshot results/<snapshot>.json --output-dir local/donor-analysis
python scripts/aggregate_donor_results.py local/donor-analysis/dpyd-rs3918290-donors.tsv local/donor-analysis/dpyd-rs3918290-runs.tsv
```

The donor script uses the adjacent `<snapshot>-geuvadis-genotypes.tsv` by default. It also accepts `--genotypes`. To repeat the targeted run-level attribution, run `python scripts/dpyd_junction_samples.py results/<snapshot>.json` and then `python scripts/link_dpyd_exon14.py results/<snapshot>.json results/<sample-snapshot>.json`. The donor comparison is independent of that optional attribution step.

## Historical rerun

If you already have the original snapshot and genotype table, pass their paths directly via `--snapshot` and `--genotypes` and use a new output directory. Compare hashes against [historical inputs](../metadata/historical_input_hashes.json). The donor script fetches two small metadata files. Hosted service re-queries may produce changed responses. Exact historical payloads are not distributed with this release.

## GI-DB access pilot

Run `python scripts/fetch.py` followed by `python scripts/audit.py`. `python scripts/fetch.py --controls` requests short control windows and may be rate-limited. Local snapshots, logs and donor outputs should stay outside version control.
