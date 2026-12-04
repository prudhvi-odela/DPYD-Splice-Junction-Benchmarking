# Reproduce Geuvadis Stage 3

Use the tagged local state stage3-geuvadis-v1. The public package contains source checksums, aggregate tables, a figure and code. The seven archived upstream input files and the donor-level output are delivered only in the private companion. Do not place that companion on a public repository or deposit it with the aggregate release. The archive SHA-256 is b3e5d5ec13e642c405610c4effdcecc2848318b8fb55e3daba1cf9412be7121e. Each member has its own digest in input_manifest.json.

From the repository or aggregate package root, extract historical_index_inputs.zip under local/stage3-inputs. Install the pinned Python and statistics packages from environment/stage3-geuvadis.yml. The statistical pipeline is one command:

    python scripts/stage3_geuvadis.py --inputs local/stage3-inputs --public-out local/stage3-results --private-out local/stage3-private

The pipeline fails on any input checksum change. A --download option retrieves missing files from the upstream URLs. The live sources may change. Use the archived files if a download does not match the baseline hash. The plot below is optional and uses the observed Matplotlib version from the run log.

    python scripts/check_stage3_geuvadis.py local/stage3-results local/stage3-private
    python scripts/plot_stage3_intervals.py local/stage3-results/detection_intervals.tsv local/stage3-results/historical_detection_intervals.png

The Zenodo metadata is prepared for review. The creator name follows the existing repository citation. Confirm author attribution and the deposited files before any upload. No DOI, remote Git tag, Zenodo deposit, or submission was created.
