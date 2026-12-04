"""Audit transfer provenance, locked motifs and historical carrier counts."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct

from stage2_verify_bam import EVENTS, REVCOMP


def tsv(stream):
    return csv.DictReader(stream, delimiter="\t")


def chr1_length(path):
    with gzip.open(path, "rb") as f:
        if f.read(4) != b"BAM\1":
            raise ValueError("Not BAM")
        text_bytes, = struct.unpack("<i", f.read(4))
        f.read(text_bytes)
        n, = struct.unpack("<i", f.read(4))
        for _ in range(n):
            length, = struct.unpack("<i", f.read(4))
            name = f.read(length).rstrip(b"\0")
            size, = struct.unpack("<i", f.read(4))
            if name in (b"1", b"chr1"):
                return size
    raise ValueError("No chr1 dictionary entry")


def exact_motifs(ref):
    segment = json.loads(ref.read_bytes())
    start = 97382462
    sequence = segment["seq"].upper()
    if segment["id"] != "chromosome:GRCh38:1:97382462:97593217:1" or len(sequence) != 210756:
        raise ValueError("Unexpected reference segment")
    if sequence[97579893-start] != "G" or sequence[97450058-start] != "C":
        raise ValueError("Reference allele mismatch")
    result = {}
    for event, junctions in EVENTS.items():
        result[event] = {}
        for key, (a, b) in junctions.items():
            def neg(s):
                return (s[a-start:a-start+2] + s[b-start-1:b-start+1]).translate(REVCOMP)[::-1]
            data = {"negative_strand_reference": neg(sequence)}
            if event == "rs75017182":
                offset = 97579893-start
                data["negative_strand_with_target_alt"] = neg(sequence[:offset]+"C"+sequence[offset+1:])
            result[event][key] = data
    return result


def get_count_vector(path):
    csv.field_size_limit(10_000_000)
    with path.open(encoding="utf-8-sig", newline="") as f:
        row, = list(tsv(f))
    return {a: int(b) for a, b in (item.split(":") for item in row["samples"].split(",") if item)}


def baseline_zero(run_rows, baseline):
    with gzip.open(baseline / "expanded-index.raw", "rt", encoding="utf-8") as f:
        rail = {r["external_id"]: r["rail_id"] for r in tsv(f)}
    values = {name: get_count_vector(baseline / f"expanded-{name}.raw") for name in ("skip","left","right")}
    counts = {}
    for row in run_rows:
        donor = row["donor"]
        rail_id = rail[row["run_accession"]]
        group = counts.setdefault(donor, Counter())
        group.update({key: idx.get(rail_id, 0) for key, idx in values.items()})
    zero, = [d for d,c in counts.items() if not c["skip"]]
    return zero, dict(counts[zero])


def load_genotype_qc(path, donor):
    if not path.is_file() or not path.stat().st_size:
        return "UNVERIFIED"
    samples = []
    with path.open() as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            elif not line.startswith("#"):
                chromosome, pos, _, ref, alt, _, filt, _, fmt, *fields = line.rstrip().split("\t")
                if (chromosome, pos, ref, alt, filt) == ("chr1","97450058","C","T","PASS") and donor in samples:
                    data = dict(zip(fmt.split(":"), fields[samples.index(donor)].split(":")))
                    keep = {k: data[k] for k in ("GT","AD","DP","GQ") if k in data and data[k] != "."}
                    if set(keep) == {"GT","AD","DP","GQ"}:
                        return keep
    return "UNVERIFIED"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    p.add_argument("baseline", type=Path)
    p.add_argument("archive_manifest", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    private = args.stage / "private"
    with (private / "runs.tsv").open() as f:
        runs = list(tsv(f))
    with args.archive_manifest.open() as f:
        files = {r["File Name"] if "File Name" in r else next(iter(r.values())) for r in tsv(f)}
    geu = [r for r in runs if r["cohort"] == "Geuvadis"]
    counts, header_sizes, archived_donors = Counter(), Counter(), set()
    for row in geu:
        stem = row["library_name"].split()[0]
        relative = f"E-GEUV-1/processed/{stem}.bam"
        if relative in files and relative+".bai" in files:
            counts["bam_and_index_listed"] += 1
            archived_donors.add(row["donor"])
        local = private / (row["run_accession"] + ".bam.part")
        try:
            if local.exists():
                header_sizes[str(chr1_length(local))] += 1
        except (ValueError, OSError, EOFError, struct.error):
            counts["unreadable_bam_slice"] += 1
    counts["archived_donors"] = len(archived_donors)
    counts["all_runs"] = len(geu)
    counts["header_chr1_lengths"] = dict(header_sizes)
    bytes_by_group = Counter()
    for row in runs:
        key = "/".join(row[k] for k in ("cohort", "event", "role"))
        bytes_by_group[key] += sum(int(x) for x in row["fastq_bytes"].split(";"))
    unique = {r["run_accession"]: r["fastq_bytes"] for r in runs}
    zero, zero_counts = baseline_zero(geu, args.baseline)
    baseline_genotype, = {r["genotype"] for r in geu if r["donor"] == zero}
    result = dict(archive_inventory=dict(counts), ref_motifs=exact_motifs(args.stage/"reference_segment.json"),
                  fastq_bytes_by_group=dict(bytes_by_group), unique_run_count=len(unique),
                  unique_fastq_bytes=sum(sum(int(n) for n in x.split(";")) for x in unique.values()),
                  zero_case=dict(historical_index_counts=zero_counts, phased_30x_call=baseline_genotype,
                                 unphased_dna_qc=load_genotype_qc(private/"30x_genotype_qc.vcf",zero),
                                 RNA_fingerprint="UNVERIFIED", DPYD_expression="UNVERIFIED",
                                 RNA_allelic_imbalance="UNVERIFIED"),
                  input_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                                (args.stage/"vcf2020.vcf", args.stage/"vcf2022.vcf",
                                 args.stage/"geuvadis.raw", args.stage/"mage.raw",
                                 args.stage/"transcript.raw", args.stage/"reference_segment.json",
                                 args.archive_manifest,
                                 args.baseline/"expanded-index.raw",
                                 args.baseline/"expanded-skip.raw",
                                 args.baseline/"expanded-left.raw",
                                 args.baseline/"expanded-right.raw")})
    args.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
