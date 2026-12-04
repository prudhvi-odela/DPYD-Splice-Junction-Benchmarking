"""Verify the expanded analysis and plot donor counts from aggregate data."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def verify(summary, original, plot_rows):
    keys = {
        "donors": "donors",
        "runs": "runs",
        "linked_runs": "linked_runs",
        "skip_detected": "observed_skip",
        "covered_zero": "covered_no_skip_detected",
        "insufficient_coverage": "insufficient_coverage",
        "unresolved_linkage": "unresolved_linkage",
    }
    original = {(r["group"], r["canonical_minimum"]): r for r in original}
    pilot = [r for r in summary if r["scope"] == "pilot" and r["population"] == "ALL"
             and r["rule"] == "pilot_rule"]
    if len(pilot) != 6:
        raise ValueError("Expected six pilot rows")
    for row in pilot:
        baseline = original[row["group"], row["canonical_min"]]
        if any(row[a] != baseline[b] for a, b in keys.items()):
            raise ValueError("Pilot differs from the repository aggregate")
    outcome_fields = ("skip_detected", "covered_zero", "insufficient_coverage", "unresolved_linkage")
    for row in summary:
        if sum(int(row[k]) for k in outcome_fields) != int(row["donors"]):
            raise ValueError("Invalid classification total")
    for group in ("carrier", "noncarrier"):
        row, = [r for r in summary if r["scope"] == "expanded" and r["population"] == "ALL"
                and r["group"] == group and r["rule"] == "symmetric" and r["canonical_min"] == "5"]
        covered = [r for r in plot_rows if r["group"] == group and int(r["canonical_min_reads"]) >= 5]
        positive = sum(int(r["donors"]) for r in covered if int(r["skip_reads"]) > 0)
        negative = sum(int(r["donors"]) for r in covered if int(r["skip_reads"]) == 0)
        if (positive, negative) != (int(row["skip_detected"]), int(row["covered_zero"])):
            raise ValueError("Figure data disagree with the five-read analysis")
    print("Verified six historical pilot rows, all classification totals, and figure aggregates.")


def plot(rows, output):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharex=True, sharey=True, layout="constrained")
    fig.suptitle("DPYD exon 13 to 15 junction by rs3918290 genotype", weight="bold")
    for ax, (group, label, color) in zip(axes, [
        ("carrier", "C/T heterozygotes", "#9C3D22"),
        ("noncarrier", "C/C noncarriers", "#236478"),
    ]):
        items = [r for r in rows if r["group"] == group]
        x = [int(r["canonical_min_reads"]) for r in items]
        y = [int(r["skip_reads"]) for r in items]
        n = [int(r["donors"]) for r in items]
        ax.axvspan(-0.3, 5, color="#E9E9E9", label="Below 5-read threshold")
        ax.axvline(5, color="#555555", linestyle="--", linewidth=1)
        ax.scatter(x, y, s=[16 + 3 * count for count in n], color=color, alpha=0.79,
                   edgecolors="white", linewidths=0.6, zorder=3)
        ax.set_xscale("symlog", linthresh=5)
        ax.set_xlim(-0.3, max(int(r["canonical_min_reads"]) for r in rows) * 1.13)
        ax.set_ylim(-0.65, 14.5)
        ax.set_xticks([0, 3, 5, 10, 20, 50, 100])
        ax.set_xticklabels([0, 3, 5, 10, 20, 50, 100])
        ax.set_title(f"{label} (n = {sum(n)})")
        ax.set_xlabel("Reads at the less-covered canonical junction")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Exact exon 13 to 15 junction reads")
    axes[1].legend(loc="upper right", frameon=False, fontsize=8,
                   title="Marker area increases with donor count", title_fontsize=8)
    fig.savefig(output, dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--published-pilot", type=Path, required=True)
    args = parser.parse_args()
    summary = read_tsv(args.results / "geuvadis_coverage_summary.tsv")
    rows = read_tsv(args.results / "geuvadis_junction_plot_data.tsv")
    verify(summary, read_tsv(args.published_pilot), rows)
    plot(rows, args.results / "geuvadis_junction_coverage.png")
