"""Inspect the historically zero-index run without exporting read IDs or sequence."""
import argparse
import csv
import json
from pathlib import Path

from stage2_verify_bam import anchored_introns

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("private_dir", type=Path)
p.add_argument("out", type=Path)
args = p.parse_args()
d = args.private_dir
refs = []
for label, start, end in [("left", 97847890, 97848040), ("right", 97981260, 97981410)]:
    ref = json.loads((d/f"ref_{label}.json").read_bytes())
    if ref["id"] != f"chromosome:GRCh37:1:{start}:{end}:1" or len(ref["seq"]) != end-start+1:
        raise ValueError("GRCh37 anchor reference mismatch")
    refs.append((start, ref["seq"]))
result = []
names = set()
for line in (d/"ERR188137.sam").read_text().splitlines():
    if line.startswith("@"):
        continue
    f = line.split("\t")
    start = int(f[3])
    if (97848018,97981281) not in anchored_introns(start,f[5]):
        continue
    import re
    m = re.fullmatch(r"(\d+)M133264N(\d+)M", f[5])
    if not m:
        raise ValueError("Unsupported diagnostic CIGAR")
    a,b = map(int,m.groups())
    tag = dict((v.split(":",2)[0],v.split(":",2)[2]) for v in f[11:])
    expected = [refs[0][1][start-refs[0][0]:start-refs[0][0]+a],
                refs[1][1][97981282-refs[1][0]:97981282-refs[1][0]+b]]
    actual = [f[9][:a],f[9][a:]]
    if [len(x) for x in expected] != [a,b] or [len(x) for x in actual] != [a,b]:
        raise ValueError("Anchor reference or query does not cover the aligned bases")
    names.add(f[0])
    result.append(dict(run="ERR188137", cigar=f[5], flag=f[1], mapq=f[4], left_anchor=a, right_anchor=b,
                       left_mismatches=sum(x!=y for x,y in zip(expected[0],actual[0])),
                       right_mismatches=sum(x!=y for x,y in zip(expected[1],actual[1])),
                       NM=tag.get("NM","missing"), NH=tag.get("NH","missing"),
                       strand_tag=tag.get("XS",tag.get("ts","missing"))))
if len(result)!=2 or len(names)!=2:
    raise ValueError("Two separate skip-supporting fragment identities were not recovered")
with args.out.open("w",encoding="utf-8",newline="") as file:
    w=csv.DictWriter(file,fieldnames=list(result[0]),delimiter="\t",lineterminator="\n")
    w.writeheader()
    w.writerows(result)
