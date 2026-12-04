"""Plot the exact intervals from the Geuvadis-only Stage 3 table."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABELS = {
    "all_eligible": "All eligible donors",
    "five_reads_zero_interpretation": "Five reads to interpret zeros",
    "five_reads_symmetric": "Symmetric five-read rule",
}
COLORS = {"carrier": "#985031", "noncarrier": "#29596C"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path)
    p.add_argument("figure",type=Path)
    args=p.parse_args()
    with args.table.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    fig,ax=plt.subplots(figsize=(8.2,4.5),layout="constrained")
    for i,r in enumerate(rows):
        value,low,high=(100*float(r[k]) for k in ("proportion","exact95_low","exact95_high"))
        y=5-i+(2-i//2)*0.54
        color=COLORS[r["group"]]
        ax.errorbar(value,y,xerr=[[value-low],[high-value]],fmt="o",capsize=3,color=color,zorder=3)
        name="Carriers" if r["group"]=="carrier" else "Noncarriers"
        ax.text(103,y,f"{name}  {r['detected']}/{r['denominator']}",va="center",fontsize=9,color=color)
        if i%2==0:
            ax.text(0,y+0.57,LABELS[r["analysis"]],ha="left",va="bottom",weight="bold",fontsize=10)
    ax.set_xlim(-2,132)
    ax.set_ylim(-0.55,7.2)
    ax.set_xticks(range(0,101,20))
    ax.set_yticks([])
    ax.set_xlabel("Donors with at least one indexed skip read (%)")
    ax.set_title("Historical Geuvadis detection with exact 95% confidence intervals",loc="left",pad=12)
    ax.grid(axis="x",alpha=0.24)
    ax.spines[["top","right","left"]].set_visible(False)
    fig.savefig(args.figure,dpi=250)


if __name__=="__main__":
    main()
