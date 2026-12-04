# Stage 3 execution record

- Ran the locked Stage 3 computed analysis from all seven original local snapshots. SHA-256 matched the repository baseline for every input. The baseline replay reproduced the published coverage and plot-input tables. All 447 analysis donors had complete source linkage across 645 runs. The analysis loaded neither MAGE nor GRCh37 BAM inputs.
- Recomputed donor fractions and comparison denominators from the observed output rows. Tests also checked the exact zero-event binomial limits, threshold accounting, and the coverage-qualified Fisher result against an exact combinatorial calculation.
- The same pipeline declined the more recently downloaded cache at the first nonmatching input, geu.raw. An audit also found a byte difference in the newer Ensembl response. These files were never substituted into the fixed results.
- Created a checksum-verified archive of the original inputs and replayed the tests. A second full analysis from the extracted archive produced byte-identical statistical tables, provenance and per-donor fractions.
- Rendered and inspected the aggregate confidence-interval plot. The pipeline and figure were run on WSL Linux x86_64 with Python 3.12.3, SciPy 1.11.4, NumPy 1.26.4 and Matplotlib 3.6.3. The figure uses no BAM counts.
