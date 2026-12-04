# Released results

The donor summary was generated from the local archived per-donor and per-run TSVs. The release contains group totals only. See [the interpretation](../docs/results_and_interpretation.md) for the three-control benchmark.

## Expanded Geuvadis analysis

- [Coverage summary](geuvadis_coverage_summary.tsv) includes both classification rules at thresholds of 3, 5 and 10 reads, with both genotype groups and population strata.
- [Figure](geuvadis_junction_coverage.png) and [plot data](geuvadis_junction_plot_data.tsv) show exact skip counts and canonical-junction coverage.
- [Donor flow and source checksums](geuvadis_flow_and_sources.json) record the public inputs and cohort linkage.
- [Methods, results and commands](../docs/geuvadis_expanded_results.md) document the expanded analysis. [MAGE feasibility](../docs/mage_replication_feasibility.md) is an earlier follow-up and reports carrier eligibility and index lookups.

## GenomeIndia pilot

- [API pilot](dpyd_pilot.csv) contains the first 25 rows in server order from the capped DPYD gene query. It is a convenience sample.
- [Browser-verified controls](dpyd_browser_controls.csv) records two aggregate variant lookups and their source pages.
- Reproduce the bounded download with [the extraction script](../scripts/extract_dpyd.ps1), passing an explicit local output directory. The targeted location API returned a quota error during the checkpoint.

GenomeIndia data are attributed to the GenomeIndia Project, funded by the Department of Biotechnology, Government of India, and to the GI-DB web resource and contributing consortium institutions. Third-party data follow the [GI-DB terms](https://ibdc.dbt.gov.in/gidb/terms.php).
