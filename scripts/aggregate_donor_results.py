"""Write aggregate publication rows from locally generated donor and run TSVs."""
import argparse
import csv
from collections import Counter
from pathlib import Path
import sys


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("donors", type=Path)
    parser.add_argument("runs", type=Path)
    args = parser.parse_args()
    donors, runs = read_tsv(args.donors), read_tsv(args.runs)
    unique = {row["donor"]: row["group"] for row in donors}
    if len(unique) != len(donors) or any(unique.get(r["donor"]) != r["group"] for r in runs):
        raise ValueError("Donor rows must be unique and match the run groups.")
    if len({row["run"] for row in runs}) != len(runs):
        raise ValueError("Run rows must be unique.")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["canonical_minimum", "group", "donors", "runs", "linked_runs",
                     "observed_skip", "covered_no_skip_detected", "insufficient_coverage",
                     "unresolved_linkage"])
    for threshold in (3, 5, 10):
        for group in ("carrier", "noncarrier"):
            group_runs = [row for row in runs if row["group"] == group]
            status = Counter(row[f"status_min_{threshold}"] for row in donors if row["group"] == group)
            writer.writerow([threshold, group, sum(status.values()), len(group_runs),
                             sum(bool(row["rail_id"]) for row in group_runs),
                             status["observed_skip"], status["adequately_covered_no_skip_detected"],
                             status["insufficient_coverage"], status["unresolved_linkage"]])


if __name__ == "__main__":
    main()
