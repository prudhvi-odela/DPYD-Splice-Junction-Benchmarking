"""Count locked GRCh38 DPYD junctions in indexed RNA BAMs. Output is private."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json
import re
import subprocess

EVENTS = {
    "rs3918290": {"S": (97382462, 97515725), "I": (97450224, 97515725),
                 "O": (97382462, 97450058)},
    "rs75017182": {"P1": (97579938, 97593217), "P2": (97573971, 97579893),
                  "K": (97573971, 97593217)},
}
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
CANONICAL = {"GTAG", "GCAG", "ATAC"}
REVCOMP = str.maketrans("ACGT", "TGCA")


def samtools(*args):
    return subprocess.check_output(["samtools", *map(str, args)], text=True)


def sq_dictionary(header):
    result = {}
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            tags = dict(x.split(":", 1) for x in line.split("\t")[1:])
            result[tags["SN"]] = int(tags["LN"])
    return result


def anchored_introns(position, cigar):
    tokens = [(int(n), op) for n, op in CIGAR.findall(cigar)]
    for i, (n, op) in enumerate(tokens):
        if op == "N":
            anchors = []
            for j, step in ((i - 1, -1), (i + 1, 1)):
                length = 0
                while 0 <= j < len(tokens) and tokens[j][1] in "M=X":
                    length += tokens[j][0]
                    j += step
                anchors.append(length)
            if min(anchors) >= 8:
                yield position, position + n - 1
        if op in "MDN=X":
            position += n


def reference_strands(reference, chrom, loci):
    strands = {}
    for start, end in loci:
        ends = samtools("faidx", reference, f"{chrom}:{start}-{start+1}",
                        f"{chrom}:{end-1}-{end}")
        plus = "".join(x for x in ends.splitlines() if not x.startswith(">")).upper()
        minus = plus.translate(REVCOMP)[::-1]
        strands[(start, end)] = ({"+": plus, "-": minus},
                                  {s for s, motif in (("+", plus), ("-", minus)) if motif in CANONICAL})
    return strands


def strand_for(tags, flag, protocol, allowed):
    evidence = {tags[k] for k in ("XS:A", "ts:A") if tags.get(k) in ("+", "-")}
    if protocol != "unresolved":
        if not (flag & 64 or flag & 128) or (flag & 64 and flag & 128):
            return "?"
        reverse = bool(flag & 16) ^ bool(flag & 128)
        same = protocol == "first_forward"
        evidence.add("-" if reverse == same else "+")
    if not evidence and len(allowed) == 1:
        evidence.update(allowed)
    return next(iter(evidence)) if len(evidence) == 1 else "?"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--event", choices=EVENTS, required=True)
    p.add_argument("--protocol", choices=("unresolved", "first_forward", "first_reverse"),
                   default="unresolved", help="Use a directional protocol only with verified provenance.")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    fai = Path(str(args.reference) + ".fai")
    reference_dict = {cols[0]: int(cols[1]) for cols in
                      (line.split("\t") for line in fai.read_text().splitlines())}
    chroms = [c for c in ("chr1", "1") if reference_dict.get(c) == 248956422]
    if len(chroms) != 1 or sq_dictionary(samtools("view", "-H", args.bam)) != reference_dict:
        raise ValueError("BAM/reference dictionary mismatch or invalid GRCh38 chromosome 1 length")
    chrom = chroms[0]
    event = EVENTS[args.event]
    loci = {interval: label for label, interval in event.items()}
    strands = reference_strands(args.reference, chrom, loci)
    start, end = min(a for a,b in loci), max(b for a,b in loci)
    records = samtools("view", "-F", 3844, "-q", 20, args.bam, f"{chrom}:{start-1}-{end+1}")
    counts = defaultdict(Counter)
    fragments = defaultdict(set)
    for line in records.splitlines():
        fields = line.split("\t")
        name, flag, position, cigar = fields[0], int(fields[1]), int(fields[3]), fields[5]
        tags = {f"{k}:{t}": v for k,t,v in (x.split(":",2) for x in fields[11:])}
        for interval in anchored_introns(position, cigar):
            if interval not in loci:
                continue
            label = loci[interval]
            nh = tags.get("NH:i")
            if nh is not None and nh != "1":
                counts[label]["excluded_NH_not_1"] += 1
                continue
            if nh is None:
                counts[label]["NH_missing_after_MAPQ_filter"] += 1
            strand = strand_for(tags, flag, args.protocol, strands[interval][1])
            if strand != "-":
                counts[label]["strand_unresolved" if strand == "?" else "wrong_strand"] += 1
                continue
            counts[label]["reads"] += 1
            fragments[label].add(name)
    summary = {label: {"reads": counts[label]["reads"], "fragments": len(fragments[label]),
                       "strand_unresolved": counts[label]["strand_unresolved"],
                       "wrong_strand": counts[label]["wrong_strand"],
                       "NH_missing_after_MAPQ_filter": counts[label]["NH_missing_after_MAPQ_filter"],
                       "excluded_NH_not_1": counts[label]["excluded_NH_not_1"],
                       "reference_motifs": strands[interval][0]}
               for label, interval in event.items()}
    result = {"event": args.event, "protocol": args.protocol, "junctions": summary}
    if args.event == "rs75017182":
        result["both_boundaries_same_fragment"] = len(fragments["P1"] & fragments["P2"])
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
