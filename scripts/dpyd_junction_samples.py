"""Resolve the sample IDs for the two sparsest RNA junction checks."""
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import sys
from urllib.parse import urlencode

from dpyd_controls import get


def main():
    snapshot = Path(sys.argv[1])
    queries = json.loads(snapshot.read_text(encoding="utf-8"))["queries"]
    jobs = {}
    for key in ("gtexv2/exon21_skip", "srav3h/exon21_skip", "srav3h/cryptic_outgoing", "srav3h/exon14_skip", "srav3h/cryptic_incoming"):
        collection = key.split("/")[0]
        rows = csv.DictReader(io.StringIO(queries[key]["body"]), delimiter="\t")
        ids = [item.split(":")[0] for row in rows for item in row["samples"].split(",") if item]
        for offset in range(0, len(ids), 100):
            query = urlencode({"ids": ",".join(ids[offset:offset + 100])})
            jobs[f"{key}/{offset}"] = f"https://snaptron.cs.jhu.edu/{collection}/samples?{query}"
    with ThreadPoolExecutor(max_workers=3) as pool:
        receipts = dict(pool.map(get, jobs.items()))
    now = datetime.now(timezone.utc)
    output = snapshot.with_name(f"dpyd-control-junction-samples-{now:%Y%m%dT%H%M%S%fZ}.json")
    with output.open("x", encoding="utf-8") as out:
        json.dump({"input": snapshot.name, "queries": receipts}, out, indent=2)
    for label, receipt in receipts.items():
        print(label, receipt.get("status"), len(receipt.get("body", "")))
        for r in csv.DictReader(io.StringIO(receipt.get("body", "")), delimiter="\t"):
            print(r.get("rail_id"), r.get("run_acc"), r.get("study_acc"))


if __name__ == "__main__":
    main()
