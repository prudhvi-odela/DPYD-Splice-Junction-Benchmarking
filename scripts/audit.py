"""Summarize observed GI-DB rows and flag ambiguous fields."""
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTROLS = {
    "rs3918290": ("chr1", 97450058, "C", "T"),
    "rs75017182": ("chr1", 97579893, "G", "C"),
}


def audit(snapshot):
    body = snapshot.read_bytes()
    log = json.loads((ROOT / "logs" / snapshot.name).read_text(encoding="utf-8"))
    if hashlib.sha256(body).hexdigest() != log["sha256"]:
        raise ValueError(f"Checksum mismatch: {snapshot.name}")
    groups = json.loads(body)["results"]
    rows = [row for group in groups.values() for row in group["variants"]]
    by_allele = {}
    for row in rows:
        key = row["CHROM"], int(row["POS"]), row["REF"], row["ALT"]
        by_allele.setdefault(key, []).append(row)
    return {
        "source_snapshot": snapshot.name,
        "group_counts": {name: group["count"] for name, group in groups.items()},
        "returned_rows": len(rows),
        "distinct_alleles": len(by_allele),
        "query_cap_reached": len(rows) >= 5000,
        "ns_gt_above_ns": sum(int(row["NS_GT"]) > int(row["NS"]) for row in rows),
        "freq_differs_from_alt_fraction": sum(
            not math.isclose(float(row["freq"]), int(row["AC"]) / int(row["AN"]),
                             rel_tol=1e-5, abs_tol=1e-8)
            for row in rows if int(row["AN"]) > 0 and row["freq"] not in (None, ".")
        ),
        "first_row": next(iter(rows), None),
        "controls_returned": {rsid: by_allele.get(key, []) for rsid, key in CONTROLS.items()},
    }


if __name__ == "__main__":
    snapshots = sorted((ROOT / "data" / "raw").glob("*.json"))
    if not snapshots:
        raise SystemExit("No successful API snapshots to audit.")
    for snapshot in snapshots:
        result = audit(snapshot)
        rendered = json.dumps(result, indent=2)
        (ROOT / "results" / snapshot.name).write_text(rendered + "\n", encoding="utf-8")
        print(rendered)
