"""Summarize a saved three-control receipt without network access."""
import csv
import io
import json
import sys
from collections import defaultdict
from pathlib import Path

csv.field_size_limit(10_000_000)
snapshot = Path(sys.argv[1])
queries = json.loads(snapshot.read_text(encoding="utf-8"))["queries"]


def rows(key):
    return csv.DictReader(io.StringIO(queries[key]["body"]), delimiter="\t")


def write(name, header, records):
    path = snapshot.with_name(f"{snapshot.stem}-{name}.tsv")
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(header)
        writer.writerows(records)


def main():
    runs = defaultdict(list)
    for record in rows("ena/PRJEB3366"):
        donor = record["sample_alias"].removeprefix("GEUV:")
        runs[donor].append(record["run_accession"])
    groups = []
    for rsid, ref, alt in (("rs3918290", "C", "T"), ("rs75017182", "G", "C")):
        calls = json.loads(queries[f"genotypes/{rsid}"]["body"])["genotypes"]
        for call in calls:
            prefix, _, donor = call["sample"].rpartition(":")
            if prefix != "1000GENOMES:phase_3" or donor not in runs:
                continue
            gt = call["genotype"]
            alleles = gt.replace("/", "|").split("|")
            if len(alleles) != 2 or not set(alleles) <= {ref, alt}:
                continue
            groups.append((rsid, donor, gt, "carrier" if alt in alleles else "noncarrier",
                           ",".join(sorted(set(runs[donor])))))
    write("geuvadis-genotypes", ("rsid", "donor", "genotype", "group", "ENA_runs"), groups)
    counts = []
    for key in queries:
        collection, _, target = key.partition("/")
        if collection not in {"gtexv2", "srav3h"}:
            continue
        if "body" not in queries[key]:
            counts.append((collection, target, "", "", "", "", "", "request_error"))
            continue
        matches = list(rows(key))
        if not matches:
            counts.append((collection, target, "", "", "", "", "", "no_indexed_record"))
        for row in matches:
            counts.append((collection, target, row["start"], row["end"], row["strand"],
                           row["samples_count"], row["coverage_sum"], "observed"))
    write("junction-counts", ("collection", "target", "intron_start", "intron_end",
                             "strand", "indexed_samples", "reads", "status"), counts)


if __name__ == "__main__":
    main()
