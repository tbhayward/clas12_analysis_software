"""Five independent or simultaneous single-harmonic beam-spin fits."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from iminuit import Minuit

HERE = Path(__file__).resolve().parent
MODELS = ("hydrogen", "carbon", "ammonia", "nh3_c", "all_three")


def likelihood(h, basis, imbalance):
    """Condition on run and kinematics. Drop the parameter-independent charge term."""
    observed = h*basis
    norm = imbalance*basis
    if not len(h) or not np.isfinite(observed+norm).all() or not np.isin(h, [-1, 1]).all():
        raise ValueError("Invalid or empty helicity sample")

    def nll(amplitude):
        num, den = amplitude*observed, amplitude*norm
        if np.any(num <= -1) or np.any(den <= -1):
            return np.inf
        return float(np.log1p(den).sum()-np.log1p(num).sum())
    return nll


def minimize(fn, names, start, fixed=()):
    m = Minuit(fn, *start, name=names)
    m.errordef = Minuit.LIKELIHOOD
    for name in fixed:
        m.fixed[name] = True
    m.migrad()
    m.hesse()
    return dict(values=m.values.to_dict(), errors=m.errors.to_dict(), order=list(names),
                valid=m.valid, accurate_covariance=m.accurate, edm=m.fmin.edm,
                covariance=None if m.covariance is None else np.asarray(m.covariance).tolist())


def five_fits(hydrogen, carbon, ammonia, auxiliary):
    def single(terms):
        return minimize(lambda a: sum(term(a) for term in terms), ("A",), [0.])

    results = dict(hydrogen=single([hydrogen]), carbon=single(carbon), ammonia=single(ammonia))
    periods = tuple(auxiliary)
    names = ["A", "A_C"] + ["f_"+p for p in periods]
    centers = [auxiliary[p][0] for p in periods]
    errors = [auxiliary[p][1] for p in periods]
    fixed = [name for name, sigma in zip(names[2:], errors) if sigma == 0]
    c0 = results["carbon"]["values"]["A"]
    for key in ("nh3_c", "all_three"):
        def objective(a, c, *fs):
            total = hydrogen(a) if key == "all_three" else 0.
            total += sum(term(c) for term in carbon)
            for term, f, center, sigma in zip(ammonia, fs, centers, errors):
                total += term(f*a+(1-f)*c)
                if sigma:
                    total += .5*((f-center)/sigma)**2
            return total
        results[key] = minimize(objective, names, [0., c0, *centers], fixed)
    return results


def rgc_terms(sample, periods, beam, depol):
    events, states = sample
    terms, counts = [], {}
    for i, p in enumerate(periods):
        mask = events["period_index"] == i
        state = states[p]
        ix = np.searchsorted(state["run"], events["runnum"][mask])
        if not np.array_equal(state["run"][ix], events["runnum"][mask]):
            raise ValueError(f"Unknown run in {p}")
        qp, qm = state["q_plus"][ix], state["q_minus"][ix]
        basis = beam[p]*np.sin(events["phi"][mask])
        if depol:
            basis *= events["rW"][mask]
        terms.append(likelihood(events["helicity"][mask], basis, (qp-qm)/(qp+qm)))
        counts[p] = int(mask.sum())
    return terms, counts


def hydrogen_term(inputs, b, depol):
    files, records, sample = inputs
    sys.path.insert(0, str(HERE.parents[1]/"sigmaL_sigmaT"))
    from piplus_feasibility import exposure
    terms, counts = [], {}
    for p, paths in files.items():
        counts[p] = 0
        for path in paths:
            chunk = np.load(path, mmap_mode="r")
            rows = chunk[chunk["bin"] == b]
            if not len(rows):
                continue
            if not depol:
                rows["lu"] = np.sin(rows["phi"])
            basis, imbalance = exposure(rows, p, records)
            terms.append(likelihood(rows["helicity"], basis, imbalance))
            counts[p] += len(rows)
    if not terms:
        raise ValueError(f"No RGA events in bin {b}")
    return lambda a: sum(term(a) for term in terms), counts


def worker(b, nh3, carbon, rga, auxiliary, beam, depol):
    periods = tuple(auxiliary)
    ammonia_terms, na = rgc_terms(nh3, periods, beam, depol)
    carbon_terms, nc = rgc_terms(carbon, periods, beam, depol)
    hydrogen, nh = hydrogen_term(rga, b, depol)
    fits = five_fits(hydrogen, carbon_terms, ammonia_terms, auxiliary)
    return dict(bin_number=b, tprime=float(nh3[0]["minus_tprime"].mean()),
                counts=dict(NH3=na, C=nc, H2=nh), dilution=auxiliary, fits=fits)


def subset(sample, b):
    events, states = sample
    mask = events["bin_number"] == b
    keys = ("period_index", "runnum", "phi", "rW", "helicity", "minus_tprime")
    return {k: events[k][mask] for k in keys}, states


def run(args, out):
    import extract_structure_function_ratios as prod
    import extract_structure_function_ratios_carbon_subtracted as companion
    cut = (HERE/prod.DEFAULT_CUT_JSON).resolve()
    src = prod.find_default_dilution_json((HERE/prod.DEFAULT_DILUTION_DIR).resolve())
    prod.validate_dilution_cut_source(src, cut)
    cuts = prod.load_channel_cuts(cut, cut_label="nominal")
    dilution = prod.load_dilution_factors(src, cut_label="nominal")
    bins = range(1, prod.NUMBER_OF_BINS+1)
    rga, identity = companion.rga_inputs(args.rga_dir.resolve(), args.calibration, bins, "inbending")

    def sample(target, records):
        paths = {p: prod.PAPER_VERSIONS_DIR/f"rgc_{p}_inb_{target}_epi+_mom_corrections.root"
                 for p in prod.PERIODS}
        cache = HERE/"output/carbon_subtracted"/f"{target}.npz"
        tree = prod.DEFAULT_TREE_NAME
        if not prod._event_cache_path(cache).exists():
            prod.build_event_cache(paths, tree, prod.DEFAULT_CHUNK_SIZE, records, cuts, cache)
        prod.validate_event_cache(cache, cuts, prod._cache_identity(paths, tree, records))
        return prod.load_event_cache(cache), prod.run_state_arrays(records)

    info = HERE/prod.DEFAULT_RUN_INFO_CSV
    ammonia = sample("NH3", prod.parse_run_info_csv(info))
    carbon = sample("C", companion.carbon_records(info))
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {}
        for b in bins:
            aux = {p: (dilution[p,b].value, dilution[p,b].stat_uncertainty) for p in prod.PERIODS}
            jobs[pool.submit(worker, b, subset(ammonia,b), subset(carbon,b), rga,
                             aux, prod.BEAM_POLARIZATION, args.depol)] = b
        for job in as_completed(jobs):
            b = jobs[job]
            results[b] = job.result()
            print(f"[{len(results)}/24] finished bin {b}", flush=True)
    return dict(bins=[results[b] for b in bins], depol=args.depol,
                calibration=bool(args.calibration), rga=identity, cuts=str(cut), dilution=str(src))


LIMITS = {"UU": (-1,1), "LL": (-1,1), "LU": (-.4,.4), "UL": (-.4,.4)}


SERIES = [
    ("hydrogen", r"$\mathrm{H}_2$", "#0072B2", "o"),
    ("carbon", "C", "#D55E00", "s"),
    ("ammonia", r"$\mathrm{NH}_3$", "#009E73", "^"),
    ("nh3_c", r"$p$ from $\mathrm{NH}_3+\mathrm{C}$", "#CC79A7", "D"),
    ("all_three", r"$p$ from all targets", "#252525", "v")]


def plot_comparison(data, out):
    rows = sorted(data["bins"], key=lambda r:r["bin_number"])
    if [r["bin_number"] for r in rows] != list(range(1,25)):
        raise ValueError("Expected bins 1 through 24")
    fits = [[r["fits"][s[0]] for s in SERIES] for r in rows]
    def column(k):
        return np.array([[f[k]["A"] for f in group] for group in fits], float)
    values, errors = column("values"), column("errors")
    if not all(f["valid"] and f["accurate_covariance"] for group in fits for f in group) or not (
            np.isfinite(values).all() and np.isfinite(errors).all() and (errors > 0).all()):
        raise ValueError("Review failed fits or missing uncertainties before plotting.")
    means = values.mean(axis=1)
    if np.any(means == 0):
        raise ValueError("Zero mean. Ratios are undefined.")
    ratios = values/means[:,None]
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
    fig.savefig(out/"comparison.png",dpi=320)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1,11), default=8)
    parser.add_argument("--rga-dir", type=Path, default=Path("/scratch/thayward/piplus_feasibility/note"))
    parser.add_argument("--calibration", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--depol", action="store_true", help="Fit the LU ratio with event-level DepW/DepA (default)")
    mode.add_argument("--direct-bsa", dest="depol", action="store_false",
                      help="Fit the direct sine amplitude without DepW/DepA")
    parser.set_defaults(depol=True)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    out = args.output_dir or HERE/"output"/"fit_comparison"/("stage_01" if args.depol else "stage_01_direct_bsa")
    out.mkdir(parents=True, exist_ok=True)
    import extract_structure_function_ratios as prod
    payload = run(args, out)
    prod.write_json(out/"results.json", payload)
    rows = []
    for r in payload["bins"]:
        for model, fit in r["fits"].items():
            rows.append(dict(bin_number=r["bin_number"], mean_minus_tprime=r["tprime"], model=model,
                             observable="lu1" if payload["depol"] else "direct_bsa",
                             amplitude=fit["values"]["A"], stat=fit["errors"]["A"],
                             valid=fit["valid"], accurate_covariance=fit["accurate_covariance"]))
    pd.DataFrame(rows).to_csv(out/"results.csv", index=False)
    plot_comparison(payload, out)
    print(f"Results and comparison figure saved in {out}")


if __name__ == "__main__":
    main()
