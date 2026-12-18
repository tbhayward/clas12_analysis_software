"""Plot a complete 24-bin carbon cross-check. Pass the directory of bin JSON files."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

KEYS = "u1 u2 lu1 ul1 ul2 ll0 ll1".split()
LABELS = [r"$F_{"+s+r"}/F_{UU}$" for s in (
    r"UU}^{\cos\phi", r"UU}^{\cos2\phi", r"LU}^{\sin\phi",
    r"UL}^{\sin\phi", r"UL}^{\sin2\phi", "LL", r"LL}^{\cos\phi")]
EDGES = [.10, .25, .35, .45, .60]
NAVY, TEAL, RED = "#193755", "#008577", "#cb5125"
plt.rcParams.update({"text.color": NAVY, "axes.labelcolor": NAVY, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#a7b5c3",
                     "xtick.color": NAVY, "ytick.color": NAVY, "font.size": 11})


def main(folder):
    data = [json.loads((folder/f"bin_{i:02}.json").read_text()) for i in range(1, 25)]
    if [r["bin_number"] for r in data] != list(range(1, 25)):
        raise ValueError("Unexpected bin numbering")
    out = folder/"plots"
    out.mkdir(exist_ok=True)
    t = np.array([r["nominal"]["metadata"]["mean_minus_tprime_gev2"] for r in data])
    good = np.array([all(r["joint"][k] for k in ("valid", "accurate_covariance",
                     "positive_definite_covariance")) and not r["joint"]["parameters_at_limit"]
                     for r in data])

    def matrix(model, field, keys=KEYS):
        return np.array([[r[model][field][k] for r in data] for k in keys], float)

    n, h = (matrix(m, "values") for m in ("nominal", "joint"))
    se, he = (matrix(m, "errors") for m in ("nominal", "joint"))
    carbon = matrix("joint", "values", ["carbon_"+k for k in KEYS[:3]])
    f = matrix("joint", "values", ["f_su22", "f_fa22", "f_sp23"])
    mix = f[:, None, :]*h[:3] + (1-f[:, None, :])*carbon
    delta = (h-n)/se
    worst = np.max(abs(mix-n[:3])/se[:3], axis=0)
    print("Passing bins", np.flatnonzero(good)+1)
    print("Median absolute shifts in nominal error units", np.median(abs(delta), axis=1))
    print("Median maximum period mixture shifts", np.median(worst, axis=1))
    fig, grid = plt.subplots(7, 4, figsize=(15, 17), sharex=True, sharey="row")
    fig.subplots_adjust(left=.095, right=.985, bottom=.063, top=.904, hspace=.18, wspace=.105)
    fig.text(.05,.97, "Exclusive π⁺   |   Nominal and joint NH₃ + carbon fits", size=22, weight="bold")
    handles = [Line2D([], [], marker=m, color=c, ls="", ms=8, label=l) for m,c,l in
               [("o",NAVY,"Nominal"), ("D",TEAL,"Joint fit passes checks"),
                ("x",RED,"Joint fit or covariance flagged")]]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.044,.962), frameon=False, ncol=3, fontsize=13)
    for i, row in enumerate(grid):
        for j, ax in enumerate(row):
            ix = np.arange(6*j, 6*j+6)
            ax.axhline(0, color="#98aabc", lw=.9, ls="--")
            ax.grid(axis="y", color="#e7ecf2")
            ax.set_xlim(.02,1.26)
            ax.set_xticks([.2,.4,.6,.8,1,1.2])
            ax.errorbar(t[ix]-.012,n[i,ix],se[i,ix],fmt="o",ms=5,c=NAVY,capsize=2,lw=1.3)
            ok, bad = ix[good[ix]], ix[~good[ix]]
            ax.errorbar(t[ok]+.012,h[i,ok],he[i,ok],fmt="D",ms=6,c=TEAL,capsize=3,lw=1.5)
            ax.plot(t[bad]+.012,h[i,bad],"x",c=RED,ms=8,mew=2)
            ax.margins(y=.14)
            if not j:
                ax.set_ylabel(LABELS[i], fontsize=15)
            if not i:
                ax.set_title(rf"${EDGES[j]:.2f} < x_B < {EDGES[j+1]:.2f}$", pad=10, fontsize=14)
    fig.supxlabel(r"$-t'\ (\mathrm{GeV}^2)$", y=.027)
    fig.text(.5,.008,"Points offset horizontally for visibility. Bars show statistical errors. Flagged estimates are shown without errors.", ha="center")
    fig.savefig(out/"nominal_vs_joint.png",dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(16,8))
    fig.subplots_adjust(left=.105,right=.985,top=.75,bottom=.15)
    fig.text(.04,.925,"Where the joint fit moves relative to nominal",size=23,weight="bold")
    fig.text(.04,.863,"Signed change divided by the nominal statistical error. Blue is lower, orange is higher. Color saturates at ±3.",size=14)
    ax.imshow(delta, cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
    ax.set_yticks(range(7), LABELS,fontsize=15)
    ax.set_xticks(range(24),range(1,25))
    ax.tick_params(length=0,pad=8)
    for i,j in np.ndindex(delta.shape):
        x=delta[i,j]
        ax.text(j,i, f"{x:+.1f}" if abs(x)>=.05 else "0", ha="center",va="center",
                color="white" if abs(x)>1.65 else "#12263b",fontsize=11)
    for j in range(4):
        ax.text(j*6+2.5,-.83,rf"${EDGES[j]:.2f} < x_B < {EDGES[j+1]:.2f}$",ha="center",fontsize=14)
        if j:
            ax.axvline(j*6-.5,c="white",lw=4)
    ax.axhline(2.5,c="white",lw=4)
    for j,label in enumerate(ax.get_xticklabels()):
        label.set_color(TEAL if good[j] else RED)
        label.set_weight("bold")
    ax.set_xlabel("Kinematic bin",labelpad=9)
    fig.text(.04,.035,"Green bin numbers pass joint fit and covariance checks. Orange bins are diagnostic only. The fits share events, so these changes are not significance tests.",size=12)
    fig.savefig(out/"shifts.png",dpi=180)
    plt.close(fig)

    fig, grid = plt.subplots(3,1,figsize=(15,9), sharex=True)
    fig.subplots_adjust(top=.82,left=.10,right=.98,hspace=.22,bottom=.13)
    fig.text(.045,.93,"How well does the joint fit reproduce the NH₃ coefficients?",size=21,weight="bold")
    fig.text(.045,.875,"Absolute change from nominal in units of its statistical error. The mixture uses each period’s fitted dilution factor.",fontsize=13)
    for i,ax in enumerate(grid):
        bins = np.arange(1,25)
        ax.bar(bins-.19,abs(delta[i]),width=.37,color="#b95a31",label="Hydrogen alone")
        ax.bar(bins+.19,worst[i],width=.37,color=NAVY,label="Largest NH₃ mixture change across periods")
        ax.set_ylabel(LABELS[i],fontsize=15)
        ax.set_xlim(.4,24.6)
        ax.set_xticks(bins)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e7ecf2")
        for b in [6.5,12.5,18.5]:
            ax.axvline(b,c="#c2cdda",lw=1)
    grid[0].legend(frameon=False,ncol=2,loc="upper right")
    grid[-1].set_xlabel("Kinematic bin")
    fig.text(.05,.035,"Diagnostic central values only. Bins 7 and 18 have lower objective values in failed trials and require particular caution.",fontsize=12)
    fig.savefig(out/"mixture.png",dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path(__file__).parent/"output/carbon_subtracted")
    main(parser.parse_args().folder)
