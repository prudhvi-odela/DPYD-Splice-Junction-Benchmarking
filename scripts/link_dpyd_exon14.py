"""Join Geuvadis exon 14 skip runs to known genotypes and reference junctions."""
import csv
import io
import json
from pathlib import Path
import sys

csv.field_size_limit(10_000_000)
snapshot, sample_snapshot = map(Path, sys.argv[1:3])
queries = json.loads(snapshot.read_text())["queries"]
metadata = json.loads(sample_snapshot.read_text())["queries"]


def rows(body):
    return csv.DictReader(io.StringIO(body), delimiter="\t")


def counts(event):
    row = next(rows(queries[f"srav3h/{event}"]["body"]))
    return dict(pair.split(":") for pair in row["samples"].split(",") if pair)


events = ("exon14_skip", "exon14_incoming", "exon14_outgoing")
read_counts = [counts(event) for event in events]
runs = {
    row["run_accession"]: row["sample_alias"].removeprefix("GEUV:")
    for row in rows(queries["ena/PRJEB3366"]["body"])
}
with snapshot.with_name(snapshot.stem + "-geuvadis-genotypes.tsv").open() as source:
    genotypes = {
        row["donor"]: row["genotype"]
        for row in csv.DictReader(source, delimiter="\t") if row["rsid"] == "rs3918290"
    }
records = []
for key, receipt in metadata.items():
    if not key.startswith("srav3h/exon14_skip/"):
        continue
    for row in rows(receipt["body"]):
        run = row["run_acc"]
        if run in runs:
            donor = runs[run]
            coverage = [event_counts.get(row["rail_id"], "0") for event_counts in read_counts]
            records.append((donor, run, genotypes.get(donor, ""), *coverage))
output = snapshot.with_name(snapshot.stem + "-geuvadis-exon14-positive-runs.tsv")
with output.open("x", newline="") as out:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(("donor", "run", "genotype", *events))
    writer.writerows(sorted(records))
print(*sorted(records), sep="\n")
