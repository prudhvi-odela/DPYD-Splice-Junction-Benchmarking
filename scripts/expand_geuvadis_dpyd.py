"""Aggregate Geuvadis rs3918290 junction evidence; donor identifiers stay local."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

SOURCES = {
    "expanded-skip.raw": "https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chr1%3A97382462-97515725&exact=1",
    "expanded-left.raw": "https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chr1%3A97450224-97515725&exact=1",
    "expanded-right.raw": "https://snaptron.cs.jhu.edu/srav3h/snaptron?regions=chr1%3A97382462-97450058&exact=1",
    "expanded-index.raw": "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/metadata/42/ERP001942/sra.recount_project.ERP001942.MD.gz",
    "expanded-panel.raw": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",
    "geu.raw": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB3366&result=read_run&fields=run_accession,sample_alias,sample_title,library_name&format=tsv",
    "rs3918290-ensembl.json": "https://rest.ensembl.org/variation/human/rs3918290?genotypes=1;content-type=application/json"
}
EVENTS = {
    "skip": (97382462, 97515725),
    "left": (97450224, 97515725),
    "right": (97382462, 97450058),
}
POPULATIONS = ("CEU", "FIN", "GBR", "TSI", "YRI")
THRESHOLDS = (3, 5, 10)


def tsv(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")


def load_inputs(directory, download):
    directory.mkdir(parents=True, exist_ok=True)
    payloads = {}
    for name, url in SOURCES.items():
        path = directory / name
        if download and not path.exists():
            with urlopen(url, timeout=60) as response:
                raw = response.read(10_000_001)
            if len(raw) > 10_000_000:
                raise ValueError(f"Unexpected size for {url}")
            path.write_bytes(raw)
        payloads[name] = path.read_bytes()
    return payloads


def junction_counts(payloads):
    counts = {}
    csv.field_size_limit(10_000_000)
    for name, (start, end) in EVENTS.items():
        row, = list(tsv(payloads[f"expanded-{name}.raw"]))
        observed = (row["chromosome"], int(row["start"]), int(row["end"]), row["strand"])
        if observed != ("chr1", start, end, "-"):
            raise ValueError(f"Unexpected exact junction for {name}: {observed}")
        values = [pair.split(":") for pair in row["samples"].split(",") if pair]
        counts[name] = {ident: int(n) for ident, n in values}
        if len(counts[name]) != len(values) or len(values) != int(row["samples_count"]):
            raise ValueError(f"Inconsistent sample vector for {name}")
    return counts


def classify(row, threshold, rule):
    if row["linked_runs"] != row["runs"]:
        return "unresolved_linkage"
    if rule == "pilot_rule" and row["skip"] > 0:
        return "skip_detected"
    if min(row["left"], row["right"]) < threshold:
        return "insufficient_coverage"
    return "skip_detected" if row["skip"] else "covered_zero"


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(payloads, out):
    variation = json.loads(payloads["rs3918290-ensembl.json"])
    if not any(m["assembly_name"] == "GRCh38" and m["seq_region_name"] == "1"
               and m["start"] == 97450058 and m["strand"] == 1 and m["allele_string"].split("/")[0] == "C" and "T" in m["allele_string"].split("/")[1:]
               for m in variation["mappings"]):
        raise ValueError("Could not verify forward-strand GRCh38 C>T")
    calls = {}
    for row in variation["genotypes"]:
        prefix = "1000GENOMES:phase_3:"
        if row["sample"].startswith(prefix):
            donor = row["sample"].removeprefix(prefix)
            genotype = tuple(sorted(row["genotype"].replace("/", "|").split("|")))
            if donor in calls and calls[donor] != genotype:
                raise ValueError("Conflicting Phase 3 calls")
            calls[donor] = genotype
    panel = {row["sample"]: row["pop"] for row in tsv(payloads["expanded-panel.raw"])}
    donors = defaultdict(set)
    run_owner = {}
    for row in tsv(payloads["geu.raw"]):
        donor = row["sample_alias"].removeprefix("GEUV:")
        run_id = row["run_accession"]
        if donor != row["sample_title"] or run_owner.setdefault(run_id, donor) != donor:
            raise ValueError("Ambiguous ENA donor mapping")
        donors[donor].add(run_id)

    index = defaultdict(set)
    for row in tsv(gzip.decompress(payloads["expanded-index.raw"])):
        if row["study"] != "ERP001942":
            raise ValueError("Unexpected recount3 study")
        index[row["external_id"]].add(row["rail_id"])
    rail_to_run = {}
    for run_id in run_owner:
        for rail_id in index[run_id]:
            if rail_to_run.setdefault(rail_id, run_id) != run_id:
                raise ValueError("One recount3 rail ID linked to multiple ENA runs")

    counts = junction_counts(payloads)
    excluded = Counter()
    cohort = []
    for donor, runs in sorted(donors.items()):
        population = panel.get(donor)
        genotype = calls.get(donor)
        if population not in POPULATIONS:
            excluded["missing_or_ineligible_population"] += 1
            continue
        if genotype not in (("C", "C"), ("C", "T")):
            excluded["missing_or_other_genotype"] += 1
            continue
        linked = [next(iter(index[r])) for r in sorted(runs) if len(index[r]) == 1]
        cohort.append(dict(donor=donor, group="carrier" if genotype == ("C", "T") else "noncarrier",
                           population=population, runs=len(runs), linked_runs=len(linked),
                           **{name: sum(values.get(i, 0) for i in linked)
                              for name, values in counts.items()}))
    pilot = [r for r in cohort if r["group"] == "carrier"]
    for pop in POPULATIONS:
        controls = [r for r in cohort if r["group"] == "noncarrier" and r["population"] == pop]
        controls.sort(key=lambda r: hashlib.sha256(
            f"DPYD-rs3918290-v1:{r['donor']}".encode()).hexdigest())
        pilot.extend(controls[:5])

    summary = []
    for scope, rows in (("expanded", cohort), ("pilot", pilot)):
        for population in ("ALL", *POPULATIONS):
            for group in ("carrier", "noncarrier"):
                subset = [r for r in rows if r["group"] == group
                          and (population == "ALL" or r["population"] == population)]
                for rule in ("pilot_rule", "symmetric"):
                    for threshold in THRESHOLDS:
                        status = Counter(classify(r, threshold, rule) for r in subset)
                        summary.append(dict(scope=scope, population=population, group=group,
                                            rule=rule, canonical_min=threshold, donors=len(subset),
                                            runs=sum(r["runs"] for r in subset),
                                            linked_runs=sum(r["linked_runs"] for r in subset),
                                            **{key: status[key] for key in
                                               ("skip_detected", "covered_zero", "insufficient_coverage",
                                                "unresolved_linkage")}))
    out.mkdir(parents=True, exist_ok=True)
    write_table(out / "geuvadis_coverage_summary.tsv", list(summary[0]), summary)
    bins = Counter((r["group"], min(r["left"], r["right"]), r["skip"]) for r in cohort
                   if r["runs"] == r["linked_runs"])
    write_table(out / "geuvadis_junction_plot_data.tsv",
                ("group", "canonical_min_reads", "skip_reads", "donors"),
                [dict(group=g, canonical_min_reads=m, skip_reads=s, donors=n)
                 for (g, m, s), n in sorted(bins.items())])
    flow = dict(ENA_donors=len(donors), ENA_runs=len(run_owner), analysis_donors=len(cohort),
                analysis_runs=sum(r["runs"] for r in cohort),
                fully_linked_donors=sum(r["linked_runs"] == r["runs"] for r in cohort),
                linked_runs=sum(r["linked_runs"] for r in cohort), excluded=dict(excluded))
    provenance = {name: dict(url=SOURCES[name], sha256=hashlib.sha256(raw).hexdigest())
                  for name, raw in payloads.items()}
    (out / "geuvadis_flow_and_sources.json").write_text(
        json.dumps(dict(flow=flow, sources=provenance), indent=2) + "\n", encoding="utf-8")
    print(json.dumps(flow))
    for row in summary:
        if row["population"] == "ALL":
            print(row)
    return cohort


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    run(load_inputs(args.inputs, args.download), args.out)
