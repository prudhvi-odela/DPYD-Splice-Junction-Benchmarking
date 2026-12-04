"""Build the four-panel short-report figure from the staged aggregate tables."""
import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def records(path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    root=args.root
    flow=json.loads((root/"results/geuvadis_flow_and_sources.json").read_text())["flow"]
    covered=records(root/"docs/stage3/detection_intervals.tsv")
    fraction={r["group"]:r for r in records(root/"docs/stage3/skip_fraction_summary.tsv")}
    plot_rows=records(root/"results/geuvadis_junction_plot_data.tsv")
    reads=records(root/"docs/stage2/grch37/grch37_zero_details.tsv")
    audit=records(root/"docs/stage2/grch37/grch37_runs.tsv")
    zero,=[r for r in audit if r["run"]=="ERR188137"]
    primary={r["group"]:r for r in covered if r["analysis"]=="all_eligible"}
    if zero["historical_S"]!="0" or int(zero["legacy_S"])!=len(reads):
        raise ValueError("Read schematic and audit disagree")
    fig,axs=plt.subplots(2,2,figsize=(11.2,7.8),layout="constrained")
    blue,rust,ink="#226071","#9D452B","#24313B"
    ax=axs[0,0]
    ax.set_title("A  Donor flow",loc="left",weight="bold")
    ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis("off")
    items=[(.5,.85,f"{flow['ENA_donors']} ENA donor IDs"),
           (.5,.55,f"{flow['analysis_donors']} eligible donors\\n{flow['linked_runs']} uniquely linked RNA runs".replace("\\n","\n")),
           (.25,.19,f"{primary['carrier']['denominator']} C/T donors"),
           (.75,.19,f"{primary['noncarrier']['denominator']} C/C donors")]
    for x,y,label in items:
        ax.text(x,y,label,ha="center",va="center",fontsize=10,color=ink,
                bbox=dict(boxstyle="round,pad=.45",fc="#EEF3F5",ec="#C2D2D7"))
    for x,y,u,v in [(.5,.79,.5,.65),(.49,.43,.27,.27),(.51,.43,.73,.27)]:
        ax.annotate("",xy=(u,v),xytext=(x,y),arrowprops=dict(arrowstyle="->",color="#58737D"))
    ax.text(.56,.72,f"{flow['excluded']['missing_or_ineligible_population']} outside panel frame",
            fontsize=8,color="#58636C",va="center")

    ax=axs[0,1]
    ax.set_title("B  Historical skip reads and local coverage",loc="left",weight="bold")
    for g,c,label in [("noncarrier",blue,"C/C"),("carrier",rust,"C/T")]:
        rs=[r for r in plot_rows if r["group"]==g]
        ax.scatter([int(r["canonical_min_reads"]) for r in rs],[int(r["skip_reads"]) for r in rs],
                   s=[22+2*int(r["donors"]) for r in rs],c=c,alpha=.77,edgecolors="white",
                   linewidth=.5,label=label,zorder=3)
    ax.set_xscale("symlog",linthresh=5)
    ax.set_xticks([0,3,5,10,20,50,100]); ax.set_xticklabels([0,3,5,10,20,50,100])
    ax.axvline(5,color="#67747A",ls="--",lw=1)
    ax.set_xlabel("Lower count of the two canonical junctions")
    ax.set_ylabel("Exact skip reads")
    ax.set_ylim(-1,15)
    ax.legend(loc="upper right",frameon=False,ncol=2)

    ax=axs[1,0]
    ax.set_title("C  Historical donor skip fractions",loc="left",weight="bold")
    for j,g in enumerate(("carrier","noncarrier")):
        r=fraction[g]
        lo,med,hi=(100*float(Fraction(r[k])) for k in ("minimum_exact","median_exact","maximum_exact"))
        label=("C/T" if g=="carrier" else "C/C")+f" ({r['defined']} defined, {r['undefined']} undefined)"
        y=1-j
        ax.errorbar(med,y,xerr=[[med-lo],[hi-med]],fmt="o",capsize=4,color=rust if j==0 else blue)
        ax.text(75,y,label,va="center",fontsize=9)
    ax.set_xlim(-3,125); ax.set_ylim(-.55,1.55)
    ax.set_xticks([0,25,50,75,100]); ax.set_yticks([])
    ax.set_xlabel("Skip fraction (%)  •  dot: median  •  line: range")
    ax.grid(axis="x",alpha=.2)

    ax=axs[1,1]
    ax.set_title("D  ERR188137 legacy alignment evidence",loc="left",weight="bold")
    ax.set_xlim(-57,68); ax.set_ylim(-.5,2.05); ax.axis("off")
    for i,r in enumerate(reads):
        y=1-i*.6
        a,b=int(r["left_anchor"]),int(r["right_anchor"])
        ax.plot([-a,0],[y,y],color=rust,lw=6,solid_capstyle="butt")
        ax.plot([13,13+b],[y,y],color=rust,lw=6,solid_capstyle="butt")
        ax.plot([0,13],[y,y],ls="--",lw=1,color="#5F6368")
        ax.text(-a,y+.13,f"{a} aligned bases",fontsize=8)
        ax.text(14,y+.13,f"{b} aligned bases",fontsize=8)
    ax.text(-54,1.65,"Exact intron gap 133,264 bases (dashed gap not to scale)",fontsize=9)
    ax.text(-54,-.15,"Historical index 0 reads  •  legacy BAM 2 distinct fragments",fontsize=9)
    for ax in (axs[0,1],axs[1,0]):
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(args.out,dpi=300)


if __name__=="__main__":
    main()
