"""One command for the locked Geuvadis-only Stage 3 analysis."""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import comb, hypot, sqrt
from pathlib import Path
import statistics

from scipy.stats import binomtest, fisher_exact, norm

from expand_geuvadis_dpyd import SOURCES, THRESHOLDS, classify, load_inputs, run, write_table

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ("carrier", "noncarrier")


def verified_inputs(directory, download, provenance):
    payloads = load_inputs(directory, download)
    for key, raw in payloads.items():
        observed = hashlib.sha256(raw).hexdigest()
        if observed != provenance[key]["sha256"]:
            raise ValueError(f"UNVERIFIED: SHA-256 drift at {key}. Restore the archived input.")
    return payloads


def counts(group_rows, threshold=None, rule=None):
    if threshold is None:
        status = Counter("unresolved_linkage" if r["runs"] != r["linked_runs"] else
                         "skip_detected" if r["skip"] else "covered_zero" for r in group_rows)
    else:
        status = Counter(classify(r, threshold, rule) for r in group_rows)
    return {k: status[k] for k in
            ("skip_detected", "covered_zero", "insufficient_coverage", "unresolved_linkage")}


def proportion_interval(x, n):
    if not n:
        return "", "", ""
    ci = binomtest(x, n).proportion_ci(confidence_level=0.95, method="exact")
    return x/n, ci.low, ci.high


def wilson(x, n):
    p = x/n
    z = norm.ppf(0.975)
    d = 1+z*z/n
    m = (p+z*z/(2*n))/d
    e = z*sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return m-e,m+e


def effect(a,b,c,d):
    n1,n0=a+b,c+d
    if not n1 or not n0:
        raise ValueError("No interpretable donor comparison for the coverage-qualified headline")
    p,q=a/n1,c/n0
    lo1,hi1=wilson(a,n1)
    lo0,hi0=wilson(c,n0)
    rd=p-q
    return rd, max(-1,rd-hypot(p-lo1,hi0-q)), min(1,rd+hypot(hi1-p,q-lo0))


def fisher_audit(a,b,c,d):
    """Check the implementation by enumerating the exact fixed-margin probabilities."""
    n,m,t=a+b,c+d,a+c
    numerator=comb(n,a)*comb(m,c)
    total=comb(n+m,t)
    tail=sum(w for i in range(max(0,t-m),min(n,t)+1)
             if (w:=comb(n,i)*comb(m,t-i))<=numerator)
    actual=fisher_exact([[a,b],[c,d]],alternative="two-sided").pvalue
    if not abs(actual-float(Fraction(tail,total))) < 1e-12:
        raise ValueError("Fisher result disagrees with exact hypergeometric enumeration")
    return actual


def create_fraction_tables(cohort, public, private):
    rows=[]
    summaries=[]
    for group in GROUPS:
        selected=[r for r in cohort if r["group"]==group]
        fractions=[]
        for r in selected:
            s,i,o=r["skip"],r["left"],r["right"]
            denominator=Fraction(2*s+i+o,2)
            complete=r["linked_runs"]==r["runs"]
            ratio=Fraction(s,1)/denominator if complete and denominator else None
            if ratio is not None:
                fractions.append(ratio)
            rows.append(dict(donor=r["donor"], group=group, population=r["population"],
                             runs=r["runs"], linked_runs=r["linked_runs"],
                             S=s if complete else "",I=i if complete else "",O=o if complete else "",
                             denominator_exact=str(denominator) if complete else "",
                             skip_fraction_exact=str(ratio) if ratio is not None else "",
                             skip_fraction=float(ratio) if ratio is not None else "",
                             status="defined" if ratio is not None else
                             "zero_denominator" if complete else "unresolved_linkage"))
        summaries.append(dict(group=group, donors=len(selected), defined=len(fractions),
                              undefined=len(selected)-len(fractions),
                              minimum_exact=str(min(fractions)) if fractions else "",
                              median_exact=str(statistics.median(fractions)) if fractions else "",
                              maximum_exact=str(max(fractions)) if fractions else ""))
    write_table(private/"per_donor_skip_fractions.tsv",list(rows[0]),rows)
    write_table(public/"skip_fraction_summary.tsv",list(summaries[0]),summaries)


def create_statistics(cohort, out):
    group_rows={g:[r for r in cohort if r["group"]==g] for g in GROUPS}
    sensitivity=[]
    for rule in ("pilot_rule","symmetric"):
        for threshold in THRESHOLDS:
            for group in GROUPS:
                sensitivity.append(dict(rule="zero_interpretation" if rule=="pilot_rule" else rule,
                                        canonical_min=threshold, group=group,
                                        total_eligible=len(group_rows[group]),
                                        **counts(group_rows[group], threshold, rule)))
    write_table(out/"coverage_sensitivity.tsv",list(sensitivity[0]),sensitivity)

    comparators=(("all_eligible",None,None),("five_reads_zero_interpretation",5,"pilot_rule"),
                 ("five_reads_symmetric",5,"symmetric"))
    comparisons=[]
    test_cells=None
    for label,min_reads,rule in comparators:
        cells=[]
        for group in GROUPS:
            status=counts(group_rows[group], min_reads, rule)
            yes,no=status["skip_detected"],status["covered_zero"]
            n=yes+no
            prop,lo,hi=proportion_interval(yes,n)
            row=dict(analysis=label,group=group,detected=yes,denominator=n,
                     observed_zero=no,low_coverage=status["insufficient_coverage"],
                     unresolved_linkage=status["unresolved_linkage"],
                     proportion=prop,exact95_low=lo,exact95_high=hi)
            comparisons.append(row)
            cells.extend((yes,no))
        if label=="five_reads_zero_interpretation":
            test_cells=cells
    expected=[(3,4),(0,443),(3,4),(0,288),(2,3),(0,288)]
    if [(r["detected"],r["denominator"]) for r in comparisons] != expected:
        raise ValueError("Reconstructed contrasts disagree with previously verified baseline")
    write_table(out/"detection_intervals.tsv",list(comparisons[0]),comparisons)
    rd,lo,hi=effect(*test_cells)
    a,b,c,d=test_cells
    fisher=fisher_audit(a,b,c,d)
    (out/"headline_effect.json").write_text(json.dumps(dict(
        analysis="five_reads_zero_interpretation", carrier=[a,b], noncarrier=[c,d],
        risk_difference=rd, newcombe95=[lo,hi], fisher_two_sided_descriptive_p=fisher),
        indent=2)+"\n",encoding="utf-8")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--public-out", type=Path, required=True)
    p.add_argument("--private-out", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    args=p.parse_args()
    public,private=args.public_out,args.private_out
    if public.resolve()==private.resolve() or public.resolve() in private.resolve().parents:
        raise ValueError("Keep the per-donor output outside the public output directory")
    provenance=json.loads((ROOT/"results/geuvadis_flow_and_sources.json").read_text())["sources"]
    payloads=verified_inputs(args.inputs,args.download,provenance)
    private.mkdir(parents=True,exist_ok=True)
    public.mkdir(parents=True,exist_ok=True)
    cohort=run(payloads,private/"baseline_replay")
    for name in ("geuvadis_coverage_summary.tsv","geuvadis_junction_plot_data.tsv"):
        if ((private/"baseline_replay"/name).read_text()!=(ROOT/"results"/name).read_text()):
            raise ValueError(f"Baseline replay differs at {name}")
    create_statistics(cohort,public)
    create_fraction_tables(cohort,public,private)
    (public/"input_manifest.json").write_text(json.dumps(provenance,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
