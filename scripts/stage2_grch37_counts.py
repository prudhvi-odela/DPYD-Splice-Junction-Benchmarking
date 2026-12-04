"""Compare GRCh37 regional RNA SAMs with historical indexed run counts."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path

from stage2_audit_inputs import get_count_vector
from stage2_verify_bam import CIGAR, anchored_introns, sq_dictionary, strand_for

EVENTS = {"S": (97848018, 97981281), "I": (97915780, 97981281), "O": (97848018, 97915614)}
RUNS = {"ERR188320": ("D1", "HG00185.1.M_111124_5"), "ERR188075": ("D2", "HG00349.4.M_120208_4"),
        "ERR204857": ("D2", None), "ERR188134": ("D3", "NA12827.3.M_120202_2"),
        "ERR204840": ("D3", None), "ERR188137": ("D4", "NA20812.2.M_111216_6")}
STEPS = ("raw_exact", "primary_qc", "mapq20", "anchor8", "NH_filter", "negative_strand",
         "unresolved_strand", "opposite_strand", "missing_NH", "accepted_fragments")


def introns(pos, cigar):
    for length, op in CIGAR.findall(cigar):
        n = int(length)
        if op == "N":
            yield pos, pos + n - 1
        if op in "MDN=X":
            pos += n


def count(sam):
    lookup = {v: k for k, v in EVENTS.items()}
    results = {key: Counter() for key in EVENTS}
    fragments = defaultdict(set)
    evidence = []
    header = []
    n_alignments = 0
    with sam.open(encoding="utf-8") as f:
        for line in f:
            if line.startswith("@"):
                header.append(line)
                continue
            fields = line.rstrip("\n").split("\t")
            name, flag, chrom, pos, mapq, cigar = fields[:6]
            if chrom not in ("1", "chr1"):
                raise ValueError("Unexpected contig")
            flag, pos, mapq = map(int, (flag, pos, mapq))
            n_alignments += 1
            exact = {x for x in introns(pos, cigar) if x in lookup}
            if not exact:
                continue
            anchors = set(anchored_introns(pos, cigar))
            tags = {f"{k}:{t}": v for k,t,v in (x.split(":",2) for x in fields[11:])}
            for locus in sorted(exact):
                stat = results[lookup[locus]]
                stat["raw_exact"] += 1
                if flag & 3844:
                    continue
                stat["primary_qc"] += 1
                if mapq < 20:
                    continue
                stat["mapq20"] += 1
                if locus not in anchors:
                    continue
                stat["anchor8"] += 1
                nh = tags.get("NH:i")
                if nh is not None and nh != "1":
                    continue
                stat["NH_filter"] += 1
                if nh is None:
                    stat["missing_NH"] += 1
                strand = strand_for(tags, flag, "unresolved", {"-"})
                if strand != "-":
                    stat["unresolved_strand" if strand == "?" else "opposite_strand"] += 1
                    continue
                stat["negative_strand"] += 1
                fragments[lookup[locus]].add(name)
                evidence.append(dict(junction=lookup[locus], qname=name, flag=flag, pos=pos,
                                     mapq=mapq, cigar=cigar, NH=nh or "missing",
                                     strand_tag=tags.get("XS:A", tags.get("ts:A", "GRCh37_motif"))))
    sq = sq_dictionary("".join(header))
    if [n for k,n in sq.items() if k in ("1","chr1")] != [249250621]:
        raise ValueError("Missing GRCh37-compatible BAM dictionary")
    for key in EVENTS:
        results[key]["accepted_fragments"] = len(fragments[key])
    return results, evidence, n_alignments


def write(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def resolve_index(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        rows = csv.DictReader(f, delimiter="\t")
        mapping = defaultdict(set)
        for row in rows:
            mapping[row["external_id"]].add(row["rail_id"])
        return {r: next(iter(mapping[r])) for r in RUNS if len(mapping[r]) == 1}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--slices", required=True, type=Path)
    p.add_argument("--baseline", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    vectors = {k: get_count_vector(args.baseline / f"expanded-{source}.raw")
               for k,source in zip(EVENTS, ("skip","left","right"))}
    index = resolve_index(args.baseline / "expanded-index.raw")
    if set(index) != set(RUNS):
        raise ValueError("Historical exact run links not verified")
    summary, filters, donors, evidence, hashes = [], [], [], [], []
    for run,(donor,stem) in RUNS.items():
        sam = args.slices / f"{run}.sam"
        verified = args.slices / f"{run}.complete"
        status = "archive_pair_unavailable" if stem is None else "UNVERIFIED_extraction"
        result = {}
        if stem and sam.is_file() and verified.is_file():
            result, proof, n = count(sam)
            status = "verified_region"
            evidence += [dict(donor_label=donor, run=run, **row) for row in proof]
            hashes.append(dict(run=run, region_alignments=n, sha256=hashlib.sha256(sam.read_bytes()).hexdigest()))
            for key, stat in result.items():
                filters.append(dict(run=run, junction=key, **{k:stat[k] for k in STEPS}))
        summary.append(dict(donor_label=donor, run=run, status=status,
                            **{f"historical_{k}": v.get(index[run],0) for k,v in vectors.items()},
                            **{f"legacy_{k}": result[k]["negative_strand"] if result else "UNVERIFIED" for k in EVENTS}))
    for donor in sorted({v[0] for v in RUNS.values()}):
        expected = [r for r in summary if r["donor_label"] == donor]
        verified = [r for r in expected if r["status"] == "verified_region"]
        donors.append(dict(donor_label=donor, expected_runs=len(expected), verified_runs=len(verified),
                           completeness="complete" if len(verified)==len(expected) else "incomplete",
                           **{f"historical_all_{k}":sum(r[f"historical_{k}"] for r in expected) for k in EVENTS},
                           **{f"historical_on_verified_runs_{k}":sum(r[f"historical_{k}"] for r in verified)
                              if verified else "" for k in EVENTS},
                           **{f"legacy_observed_runs_{k}":sum(r[f"legacy_{k}"] for r in verified)
                              if verified else "" for k in EVENTS}))
    args.out.mkdir(parents=True, exist_ok=True)
    write(args.out / "grch37_runs.tsv", summary)
    write(args.out / "grch37_filters.tsv", filters)
    write(args.out / "grch37_donors.tsv", donors)
    write(args.out / "grch37_slice_hashes.tsv", hashes)
    fields = ("run", "junction", "flag", "pos", "mapq", "cigar", "NH", "strand_tag")
    profiles = Counter(tuple(r[k] for k in fields) for r in evidence)
    write(args.out / "grch37_alignment_evidence.tsv",
          [dict(zip(fields, key), reads=n) for key,n in sorted(profiles.items())])
    write(args.slices / "grch37_private_support.tsv", evidence)


if __name__ == "__main__":
    main()
