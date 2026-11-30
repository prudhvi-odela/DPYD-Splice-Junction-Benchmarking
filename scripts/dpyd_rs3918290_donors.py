"""Compare rs3918290 donor junction counts using bounded metadata and archived counts."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import defaultdict
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
STEM = "dpyd-controls-20261130T185251218814Z"
PANEL_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
INDEX_URL = ("https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/"
             "sra/metadata/42/ERP001942/sra.recount_project.ERP001942.MD.gz")
EVENTS = ("exon14_skip", "exon14_incoming", "exon14_outgoing")
GROUPS = ("CEU", "FIN", "GBR", "TSI", "YRI")


def tsv(body):
    return csv.DictReader(io.StringIO(body), delimiter="\t")


def fetch(url):
    with urlopen(url, timeout=20) as response:
        body = response.read(100_001)
    if len(body) > 100_000:
        raise ValueError(f"Metadata exceeds the download limit: {url}")
    return body


def write(path, rows):
    with path.open("x", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def coverage_status(counts, complete, minimum):
    skip, incoming, outgoing = counts
    if skip:
        return "observed_skip"
    if not complete:
        return "unresolved_linkage"
    if min(incoming, outgoing) >= minimum:
        return "adequately_covered_no_skip_detected"
    return "insufficient_coverage"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot', type=Path, default=RESULTS / (STEM + '.json'))
    parser.add_argument('--genotypes', type=Path)
    parser.add_argument('--output-dir', type=Path, default=RESULTS)
    args = parser.parse_args()
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    panel = fetch(PANEL_URL)
    groups = {row["sample"]: row["pop"] for row in tsv(panel.decode())}
    geno_path = args.genotypes or args.snapshot.with_name(args.snapshot.stem + "-geuvadis-genotypes.tsv")
    cohort = [row for row in tsv(geno_path.read_text()) if row["rsid"] == "rs3918290"]
    assert len(cohort) == len({row["donor"] for row in cohort})
    eligible = [row for row in cohort if row["group"] == "noncarrier"]
    selected = [row for row in cohort if row["group"] == "carrier"]
    assert len(selected) == 4
    for pop in GROUPS:
        matches = [row for row in eligible if groups[row["donor"]] == pop]
        matches.sort(key=lambda row: hashlib.sha256(
            f"DPYD-rs3918290-v1:{row['donor']}".encode()).hexdigest())
        assert len(matches) >= 5
        selected.extend(matches[:5])

    metadata = fetch(INDEX_URL)
    index = defaultdict(set)
    for row in tsv(gzip.decompress(metadata).decode()):
        assert row["study"] == "ERP001942"
        index[row["external_id"]].add(row["rail_id"])
    csv.field_size_limit(10_000_000)
    source_path = args.snapshot
    snapshot = json.loads(source_path.read_text())["queries"]
    event_counts = {}
    for event in EVENTS:
        receipt = snapshot[f"srav3h/{event}"]
        body = receipt["body"]
        assert hashlib.sha256(body.encode()).hexdigest() == receipt["sha256"]
        row, = list(tsv(body))
        assert row["strand"] == "-"
        event_counts[event] = dict(
            (rail_id, int(n)) for rail_id, n in
            (item.split(":") for item in row["samples"].split(",") if item))

    run_rows, donor_rows = [], []
    for row in selected:
        donor = row["donor"]
        identity = {"donor": donor, "population": groups[donor],
                    "genotype": row["genotype"], "group": row["group"]}
        total = [0] * len(EVENTS)
        linked = 0
        runs = row["ENA_runs"].split(",")
        for run in runs:
            ids = index[run]
            rail_id = next(iter(ids)) if len(ids) == 1 else ""
            counts = [event_counts[event].get(rail_id, 0) if rail_id else None for event in EVENTS]
            linked += bool(rail_id)
            total = [x + (y or 0) for x, y in zip(total, counts)]
            run_rows.append({**identity, "run": run, "rail_id": rail_id,
                             **dict(zip(EVENTS, counts))})
        complete = linked == len(runs)
        donor_rows.append({**identity, "runs": len(runs), "linked_runs": linked,
                           **dict(zip(EVENTS, total if linked else [None] * len(EVENTS))),
                           **{f"status_min_{n}": coverage_status(total, complete, n)
                              for n in (3, 5, 10)}})
    prefix = output_dir / "dpyd-rs3918290"
    write(prefix.with_name(prefix.name + "-runs.tsv"), run_rows)
    write(prefix.with_name(prefix.name + "-donors.tsv"), donor_rows)
    with prefix.with_name(prefix.name + "-sources.json").open("x") as out:
        json.dump({PANEL_URL: hashlib.sha256(panel).hexdigest(),
                   INDEX_URL: hashlib.sha256(metadata).hexdigest(),
                   source_path.name: hashlib.sha256(source_path.read_bytes()).hexdigest(),
                   geno_path.name: hashlib.sha256(geno_path.read_bytes()).hexdigest()}, out, indent=2)


if __name__ == "__main__":
    main()
