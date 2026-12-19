"""Rebuild cumulative pages from saved stage results, without repeating fits."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

LIMITS = {"UU": (-1,1), "LL": (-1,1), "LU": (-.4,.4), "UL": (-.4,.4)}


SERIES = [
    ("hydrogen", r"$\mathrm{H}_2$", "#0072B2", "o"),
    ("carbon", "C", "#D55E00", "s"),
    ("ammonia", r"$\mathrm{NH}_3$", "#009E73", "^"),
    ("nh3_c", r"$p$ from $\mathrm{NH}_3+\mathrm{C}$", "#CC79A7", "D"),
    ("all_three", r"$p$ from all targets", "#252525", "v")]


def stage_one(data, out):
    rows = sorted(data["bins"], key=lambda r:r["bin_number"])
    if [r["bin_number"] for r in rows] != list(range(1,25)):
        raise ValueError("Expected bins 1 through 24")
    fits = [[r["fits"][s[0]] for s in SERIES] for r in rows]
    def column(k):
        return np.array([[f[k]["A"] for f in group] for group in fits], float)
    values, errors = column("values"), column("errors")
    if not all(f["valid"] and f["accurate_covariance"] for group in fits for f in group) or not (
            np.isfinite(values).all() and np.isfinite(errors).all() and (errors > 0).all()):
        raise ValueError("Review failed fits or missing uncertainties before reporting.")
    means = values.mean(axis=1)
    if np.any(means == 0):
        raise ValueError("Zero mean. Ratios are undefined.")
    ratios = values/means[:,None]
    np.savetxt(out/"stage_01_ratios.csv",np.column_stack((np.arange(1,25),means,ratios)),
               delimiter=",",header="bin_number,mean,"+",".join(s[0] for s in SERIES),comments="")
    x = np.array([r["tprime"] for r in rows])
    fig = plt.figure(figsize=(10.2,8.35))
    grid = fig.add_gridspec(2,2,left=.092,right=.982,bottom=.078,top=.914,
                            hspace=.35,wspace=.24)
    edges = [.10,.25,.35,.45,.60]
    for j in range(4):
        sub = grid[j//2,j%2].subgridspec(2,1,height_ratios=[2.5,1],hspace=.085)
        top = fig.add_subplot(sub[0])
        low = fig.add_subplot(sub[1],sharex=top)
        for ax,ref in [(top,0),(low,1)]:
            ax.set_xlim(0,1.2)
            ax.set_xticks(np.linspace(0,1.2,7))
            ax.tick_params(direction="in",top=True,right=True,labelsize=10,length=3)
            ax.grid(color=".91",linewidth=.55)
            ax.set_axisbelow(True)
            ax.axhline(ref,color=".47",lw=.85,zorder=1)
        top.tick_params(labelbottom=False)
        top.set_ylim(*LIMITS["LU"])
        top.set_yticks(np.arange(-4,5)*.1)
        top.set_title("$"+rf"{edges[j]:.2f}\leq x_B < {edges[j+1]:.2f}$",fontsize=13,pad=6)
        top.set_ylabel(r"$F_{LU}^{\sin\phi}/F_{UU}$" if data["depol"] else r"$A_{LU}^{\sin\phi}$",fontsize=13)
        low.set(ylim=(0,2.1),yticks=[0,.5,1,1.5,2])
        low.set_ylabel(r"$R/\overline{R}$",fontsize=12)
        low.set_xlabel(r"$-t^{\prime}\ (\mathrm{GeV}^2)$",fontsize=12,labelpad=2)
        ix = np.arange(6*j,6*j+6)
        for k,(_,_,color,marker) in enumerate(SERIES):
            xx = x[ix]+(k-2)*.018
            top.errorbar(xx, values[ix,k], yerr=errors[ix,k], fmt=marker,ms=5.1,
                         capsize=2, color=color, lw=1.1, mew=.85)
            yy = ratios[ix,k]
            inside = (yy>=0)&(yy<=2.1)
            low.plot(xx[inside], yy[inside], marker, ms=4.8, color=color)
            for u,v in zip(xx[~inside],yy[~inside]):
                y = 1.84 if v>0 else .26
                low.plot(u,y,"^" if v>0 else "v",ms=6,color=color)
                low.annotate(f"{v:.2f}",(u,y),xytext=(-5,0),textcoords="offset points",
                             ha="right",va="center",color=color,fontsize=9,weight="bold")
    fig.legend(handles=[Line2D([],[],color=c,marker=m,ls="",ms=6,label=l)
                        for _,l,c,m in SERIES],loc="upper center",ncol=5,
               frameon=False,fontsize=12,handletextpad=.1,columnspacing=1.35)
    fig.savefig(out/"stage_01.png",dpi=320)
    plt.close(fig)
    pull = (values[:,0]-values[:,3])/np.hypot(errors[:,0],errors[:,3])
    return note(data, pull, np.median(errors[:,3]/errors[:,0]))


def note(data, pull, precision):
    symbol = r"F_{LU}^{\sin\phi}/F_{UU}" if data["depol"] else r"A_{LU}^{\sin\phi}"
    factor = r"\mathrm{DepW}_i/\mathrm{DepA}_i" if data["depol"] else "1"
    exposure = "calibrated" if data.get("calibration") else "equal"
    title = "Synthetic validation only" if data.get("demo") else "Beam-spin dependence in exclusive charged-pion production"
    return rf"""
\section{{{title}}}
The free-proton coefficient $R={symbol}$ was extracted independently from
hydrogen data (RGA) and from a simultaneous fit to ammonia and carbon data (RGC).
All samples were taken with the inbending torus polarity. In each $(x_B,-t')$ bin,
the unbinned likelihood for the observed helicity $h_i=\pm1$ was constructed from
\[
 P_i(h_i)=\frac{{Q_{{h_i}}(1+h_i P_{{b,i}} D_i R\sin\phi_i)}}
 {{\sum_{{h=\pm1}} Q_h(1+h P_{{b,i}} D_i R\sin\phi_i)}},\qquad
 D_i={factor}.
\]
Here $P_{{b,i}}$ denotes the beam polarization and $Q_h$ the helicity-dependent run
exposure. The fit used measured RGC charges and {exposure} RGA exposures.
Only the beam-helicity sine term was retained. The unpolarized cosine harmonics
and target-spin terms were omitted.

For period $p$, the ammonia coefficient was modeled as
$R_{{\mathrm{{NH}}_3,p}}=f_p R_H+(1-f_p)R_C$, with carbon representing the nuclear
background. The measured dilution factors $f_p$ entered with Gaussian statistical
uncertainties. The fit was repeated with hydrogen included, sharing $R_H$ across samples.
\begin{{center}}
\includegraphics[width=.94\linewidth]{{stage_01.png}}
\captionof{{figure}}{{Single-target coefficients and free-proton estimates from the two simultaneous fits.
Upper panels show statistical uncertainties. Points are offset horizontally about the ammonia
bin means. Lower panels show each estimate divided by the arithmetic mean of the five
central values in that bin. This mean is a visual reference only. The estimates share events,
so no independent ratio errors are assigned. Labels at the boundaries give off-scale values.}}
\end{{center}}
The hydrogen and ammonia--carbon determinations give
\(\chi^2={pull@pull:.2f}\) for 24 bins using their statistical uncertainties in quadrature.
The largest absolute standardized difference is \({max(abs(pull)):.2f}\) (bin {np.argmax(abs(pull))+1}).
The median uncertainty ratio
\(\delta R_H^{{\mathrm{{NH}}_3+\mathrm{{C}}}}/\delta R_H^{{\mathrm{{H}}_2}}={precision:.1f}\)
shows that the ammonia--carbon uncertainty limits the sensitivity of this test.
"""


def write_report(folder):
    from pathlib import Path
    import subprocess
    import tempfile
    folder = Path(folder).resolve()
    out = folder/"analysis_note"
    out.mkdir(exist_ok=True)
    sections = []
    for stem, render in [("stage_01",stage_one)]:
        sections.append(render(json.loads((folder/(stem+".json")).read_text()),out))
    tex = r"""\documentclass[10pt,letterpaper]{article}
\usepackage[margin=.74in]{geometry}
\usepackage{amsmath,graphicx,newtxtext,newtxmath}
\usepackage[font=small,labelfont=bf]{caption}
\setlength{\parindent}{0pt}
\setlength{\parskip}{4pt}
\begin{document}
""" + "\n\\clearpage\n".join(sections) + "\n\\end{document}\n"
    (out/"bsa_study.tex").write_text(tex)
    with tempfile.TemporaryDirectory() as tmp:
        proc = subprocess.run(["pdflatex","-interaction=nonstopmode","-halt-on-error",
                               "-output-directory",tmp,"bsa_study.tex"],cwd=out,
                              stdout=subprocess.PIPE,text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout[-1500:])
        (out/"bsa_study.pdf").write_bytes((Path(tmp)/"bsa_study.pdf").read_bytes())
    print(out/"bsa_study.pdf")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", help="Local directory containing stage_01.json")
    write_report(parser.parse_args().folder)
