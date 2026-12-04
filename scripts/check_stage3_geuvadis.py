"""Check real frozen-input Stage 3 outputs without constructing example donors."""
import argparse
import csv
from fractions import Fraction
import json
import math
from pathlib import Path


def read_tsv(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("public",type=Path)
    p.add_argument("private",type=Path)
    a=p.parse_args()
    per_donor=read_tsv(a.private/"per_donor_skip_fractions.tsv")
    assert len(per_donor)==len({r["donor"] for r in per_donor})==447
    for row in per_donor:
        assert row["runs"]==row["linked_runs"]
        s,i,o=(int(row[k]) for k in ("S","I","O"))
        denominator=Fraction(2*s+i+o,2)
        assert Fraction(row["denominator_exact"])==denominator
        if denominator:
            assert Fraction(row["skip_fraction_exact"])==s/denominator
        else:
            assert row["status"]=="zero_denominator" and row["skip_fraction_exact"]==""
    intervals=read_tsv(a.public/"detection_intervals.tsv")
    assert len(intervals)==6
    for row in intervals:
        subset=[r for r in per_donor if r["group"]==row["group"]]
        name=row["analysis"]
        qualified=[]
        for donor in subset:
            observed=int(donor["S"])>0
            covered=int(donor["I"])>=5 and int(donor["O"])>=5
            if (name=="all_eligible" or covered or
                    (name=="five_reads_zero_interpretation" and observed)):
                qualified.append(donor)
        assert len(qualified)==int(row["denominator"])
        assert sum(int(donor["S"])>0 for donor in qualified)==int(row["detected"])
        if row["detected"]=="0":
            assert math.isclose(float(row["exact95_high"]),1-0.025**(1/len(qualified)),
                                rel_tol=1e-10)
    for r in read_tsv(a.public/"coverage_sensitivity.tsv"):
        assert sum(int(r[k]) for k in ("skip_detected","covered_zero","insufficient_coverage",
                                       "unresolved_linkage"))==int(r["total_eligible"])
    effect=json.loads((a.public/"headline_effect.json").read_text())
    assert effect["analysis"]=="five_reads_zero_interpretation"
    assert effect["carrier"]==[3,1] and effect["noncarrier"]==[0,288]
    assert math.isclose(effect["fisher_two_sided_descriptive_p"],4/math.comb(292,3),rel_tol=1e-10)
    assert effect["newcombe95"][0]<effect["risk_difference"]<effect["newcombe95"][1]
    print("Verified observed donor fractions, six contrasts, exact zero-event limits, sensitivity totals and headline effect.")


if __name__=="__main__":
    main()
