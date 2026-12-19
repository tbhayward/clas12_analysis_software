"""Rebuild cumulative pages from saved stage results, without repeating fits."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

STYLES = [
    ("hydrogen", "H₂ alone", "#134c82", "o"),
    ("carbon", "C alone", "#88808b", "s"),
    ("ammonia", "NH₃ alone", "#b65100", "^"),
    ("nh3_c", "Proton from NH₃ + C", "#018372", "D"),
    ("all_three", "Proton from all three", "#84318a", "v")]
LIMITS = {"UU": (-1,1), "LL": (-1,1), "LU": (-.4,.4), "UL": (-.4,.4)}


def stage_one(data):
    fig = plt.figure(figsize=(8.5,11), facecolor="white")
    navy = "#17334e"
    def text(y, string, size=10, bold=False, color=navy):
        fig.text(.075, y, string, fontsize=size, weight="bold" if bold else "normal",
                 color=color, va="top", linespacing=1.5)
    dep = data["depol"]
    demo = data.get("demo", False)
    text(.956, "SYNTHETIC TEST   /   NO EXPERIMENTAL RESULTS" if demo else
         "EXCLUSIVE π⁺     /     FREE PROTON STUDY                                          01", 10, True, "#00796d")
    text(.918, "One sine harmonic across three targets", 20, True)
    text(.87, "Can ammonia and carbon reproduce the hydrogen LU ratio?" if dep else
         "Can ammonia and carbon reproduce the hydrogen beam asymmetry?", 12, True)
    expr = r"$A\,(DepW/DepA)\,\sin\phi$" if dep else r"$A\,\sin\phi$"
    text(.836, "Each fit uses the same helicity model with beam asymmetry "+expr+".\n"
         "The first three fits measure individual targets. The last two estimate the free-proton\n"
         "coefficient using ammonia and carbon, first without and then with hydrogen data.")
    handles = [Line2D([],[],color=c,marker=m,ls="",ms=5,label=l) for _,l,c,m in STYLES]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52,.766),
               ncol=3, fontsize=9, frameon=False, columnspacing=1.4, handletextpad=.3)
    grid = fig.subplots(2,2,sharex=True,sharey=True)
    fig.subplots_adjust(left=.113,right=.944,top=.681,bottom=.318,hspace=.37,wspace=.13)
    edges = [.1,.25,.35,.45,.6]
    flagged, clipped = [], 0
    for j, ax in enumerate(grid.flat):
        ax.set_title(rf"${edges[j]:.2f} < x_B < {edges[j+1]:.2f}$",fontsize=10,color=navy)
        ax.set(xlim=(0,1.2), ylim=LIMITS["LU"], xticks=np.linspace(0,1.2,7),
               yticks=np.linspace(-.4,.4,5))
        ax.tick_params(labelsize=8, colors=navy)
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y", color="#dce5eb",lw=.6)
        ax.axhline(0,color="#708595",lw=.7)
        if j%2==0:
            ax.set_ylabel(r"$F_{LU}^{\sin\phi}/F_{UU}$" if dep else r"$A_{LU}^{\sin\phi}$")
        if j>=2:
            ax.set_xlabel(r"$-t'\ (\mathrm{GeV}^2)$",fontsize=9)
        for row in data["bins"][j*6:j*6+6]:
            for i,(k,_,color,marker) in enumerate(STYLES):
                fit = row["fits"][k]
                val,err = fit["values"]["A"],fit["errors"]["A"]
                good = fit["valid"] and fit["accurate_covariance"] and val is not None and err is not None
                if not good:
                    flagged.append((row["bin_number"],k))
                if val is None:
                    continue
                clipped += int(abs(val)+(err if good else 0) > .4)
                ax.errorbar(row["tprime"]+.021*(i-2), val, yerr=err if good else None,
                            fmt=marker if good else "x", color=color, ms=4, lw=.9, capsize=1.5)
    text(.259, "The five estimates share events. Horizontal offsets separate points at the NH₃ bin means.", 9)
    text(.234, f"Statistical errors only. Flagged fits (× when finite): {len(flagged)}. Points or bars outside the y range: {clipped}.",9)
    pulls = []
    for row in data["bins"]:
        pair = [row["fits"][name] for name in ("hydrogen","nh3_c")]
        if all(f["valid"] and f["accurate_covariance"] and f["values"]["A"] is not None
               and f["errors"]["A"] is not None for f in pair):
            sigma = np.hypot(*(f["errors"]["A"] for f in pair))
            if sigma > 0:
                pulls.append((pair[0]["values"]["A"]-pair[1]["values"]["A"])/sigma)
    if pulls:
        text(.211, f"H₂ vs proton from NH₃ + C    •    Statistical χ² = {np.dot(pulls,pulls):.2f} across {len(pulls)} usable bins", 9, True)
    text(.18, r"Free-proton ratio  $A=F_{LU}^{\sin\phi}/F_{UU}$" if dep else
         "How the proton coefficient is extracted",12,True)
    text(.149, r"Each period uses $A_{NH_3}=f A_H+(1-f)A_C$. The simultaneous fits share one carbon"+ "\n"
         "coefficient and use the measured dilution factors with their statistical uncertainties.\n"
         "The model omits target-spin terms and both UU cosine harmonics. Residual target\n"
         "polarization can therefore affect the ammonia result.",9.5)
    if demo:
        text(.062, "Illustrative inputs only. The experimental run replaces this page with fitted data.",9,True)
    else:
        text(.062, "RGA inbending with "+("calibrated" if data["calibration"] else "equal")+
             " helicity exposures. RGC uses measured run charges.",9,True)
    return fig


def write_report(out):
    # Register later sections in order. Regeneration always includes prior stages.
    pages = []
    for stem, render in [("stage_01", stage_one)]:
        fig = render(json.loads((out/(stem+".json")).read_text()))
        png = out/(stem+".png")
        fig.savefig(png, dpi=220)
        pages.append((png,fig))
    target = out/"bsa_study.pdf"
    try:
        from reportlab.pdfgen.canvas import Canvas
    except ImportError:
        from matplotlib.backends.backend_pdf import PdfPages
        with PdfPages(target) as pdf:
            for _,fig in pages:
                pdf.savefig(fig)
    else:
        doc = Canvas(str(target), pagesize=(612,792))
        for png,_ in pages:
            doc.drawImage(str(png),0,0,width=612,height=792)
            doc.showPage()
        doc.save()
    plt.close("all")
