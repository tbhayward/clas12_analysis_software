"""Five beam-spin fits with optional unpolarized cosine modulations."""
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


RATIOS = ("u1", "u2", "lu1")


def uu_likelihood(h, basis, imbalance, uu1, uu2):
    """Same run-conditional probability, now with both UU cosine terms."""
    observed = h*basis
    norm = imbalance*basis
    if not len(h) or not np.isfinite(observed+norm+uu1+uu2).all() or not np.isin(h, [-1, 1]).all():
        raise ValueError("Invalid or empty helicity sample")
    charge = (1+h*imbalance)/2

    def nll(u1, u2, lu1):
        uu = 1 + u1*uu1 + u2*uu2
        num = uu + lu1*observed
        den = uu + lu1*norm
        # Check the measured helicity probability, as in the production fit.
        if np.any(num <= 0) or np.any(den <= 0) or np.any(charge*num > den*(1+1e-10)):
            return np.inf
        return float(np.log(den).sum()-np.log(num).sum())
    return nll


def recovery_attempt(fn, names, start, fixed=()):
    """One unbounded start. Record both sides of any numerical recovery."""
    m = Minuit(fn, *start, name=names)
    m.errordef = Minuit.LIKELIHOOD
    for name in fixed:
        m.fixed[name] = True
    history = []

    def record(method):
        history.append(dict(method=method, values=m.values.to_dict(), nll=m.fval,
                            valid=m.valid, edm=m.fmin.edm, nfcn=m.nfcn,
                            at_call_limit=m.fmin.has_reached_call_limit))

    m.migrad(ncall=12000, iterate=1)
    record("migrad")
    if m.valid:
        m.hesse()
        record("hesse")
    if not (m.valid and m.accurate):
        if not np.isfinite(m.fval) or not np.isfinite(list(m.values)).all():
            m.values[:] = start
        m.simplex(ncall=8000)
        record("simplex")
        m.strategy = 2
        m.migrad(ncall=30000)
        record("migrad_strategy_2")
        m.hesse()
        record("hesse")
    return dict(start=dict(zip(names,start)), values=m.values.to_dict(), errors=m.errors.to_dict(),
                order=list(names), valid=m.valid, accurate_covariance=m.accurate,
                minimum_nll=m.fval, edm=m.fmin.edm, edm_goal=m.fmin.edm_goal,
                nfcn=m.nfcn, history=history, hesse_failed=m.fmin.hesse_failed,
                covariance=None if m.covariance is None else np.asarray(m.covariance).tolist(),
                correlation=None if m.covariance is None else np.asarray(m.covariance.correlation()).tolist())


def recover(fn, names, original, fixed=(), seed=None):
    # Refit the nested Stage 1 model on precisely the same events. Its NLL is
    # directly comparable because both stages drop the same exposure constant.
    cosines = [n for n in names if n.startswith(("u1", "u2"))]
    nested = recovery_attempt(fn, names, original if seed is None else seed, list(fixed)+cosines)
    base = nested["values"]
    if not np.isfinite(nested["minimum_nll"]):
        base = dict(zip(names, original))
    starts = [original]
    for i,(x,y) in enumerate(((0.,0.),(.2,.2),(.2,-.2),(-.2,.2),(-.2,-.2))):
        # Probe both common and opposing changes to the two components.
        sign = -1 if i in (2,3) else 1
        start = dict(base, u1=x, u2=y, u1_C=sign*x, u2_C=sign*y)
        starts.append([start[k] for k in names])
    trials = [recovery_attempt(fn, names, start, fixed) for start in starts]
    def rank(t):
        val = t["minimum_nll"]
        if not np.isfinite(val):
            return (3, np.inf)
        return (0 if t["valid"] and t["accurate_covariance"] else 1 if t["valid"] else 2, val)
    best = min(trials, key=rank)
    value = best["minimum_nll"]
    delta = nested["minimum_nll"] - value
    flags = []
    if rank(best)[0] != 0:
        flags.append("fit_or_covariance")
    if not nested["valid"] or not np.isfinite(delta):
        flags.append("invalid_baseline")
    elif delta < -1.e-3:
        flags.append("above_stage_1")
    if any(t["minimum_nll"] < value-.001 for t in trials):
        flags.append("lower_unreliable_minimum")
    if any(rank(t)[0] == 0 and t["minimum_nll"] > value+.01 for t in trials):
        flags.append("different_minima")
    return dict(best, nested=nested, trials=trials, warnings=flags, nll_improvement=delta,
                selected_start=next(i for i,t in enumerate(trials) if t is best))


def five_uu_fits(hydrogen, carbon, ammonia, auxiliary, recovery=False):
    optimizer = recover if recovery else minimize
    def single(terms):
        return optimizer(lambda *v: sum(term(*v) for term in terms), RATIOS, [0., 0., .05])

    results = dict(hydrogen=single([hydrogen]), carbon=single(carbon), ammonia=single(ammonia))
    names = RATIOS + tuple(k+"_C" for k in RATIOS) + tuple("f_"+p for p in auxiliary)
    centers, errors = zip(*auxiliary.values())
    fixed = [k for k, sigma in zip(names[6:], errors) if sigma == 0]
    for key in ("nh3_c", "all_three"):
        def objective(*params):
            h, c, fs = params[:3], params[3:6], params[6:]
            total = hydrogen(*h) if key == "all_three" else 0.
            total += sum(term(*c) for term in carbon)
            for term, f, center, sigma in zip(ammonia, fs, centers, errors):
                total += term(*(f*x+(1-f)*y for x,y in zip(h,c)))
                if sigma:
                    total += .5*((f-center)/sigma)**2
            return total
        original = [0., 0., .05]*2 + list(centers)
        if recovery:
            seed = original.copy()
            for ix, target in ((2, "hydrogen"), (5, "carbon")):
                baseline = results[target]["nested"]
                if baseline["valid"]:
                    seed[ix] = baseline["values"]["lu1"]
            results[key] = recover(objective, names, original, fixed, seed)
        else:
            results[key] = minimize(objective, names, original, fixed)
    return results


def rgc_terms(sample, periods, beam, depol, stage=1):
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
        inputs = events["helicity"][mask], basis, (qp-qm)/(qp+qm)
        if stage != 1:
            phi = events["phi"][mask]
            terms.append(uu_likelihood(*inputs, events["rV"][mask]*np.cos(phi),
                                       events["rB"][mask]*np.cos(2*phi)))
        else:
            terms.append(likelihood(*inputs))
        counts[p] = int(mask.sum())
    return terms, counts


def hydrogen_term(inputs, b, depol, stage=1):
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
            if stage != 1:
                terms.append(uu_likelihood(rows["helicity"], basis, imbalance, rows["uu1"], rows["uu2"]))
            else:
                terms.append(likelihood(rows["helicity"], basis, imbalance))
            counts[p] += len(rows)
    if not terms:
        raise ValueError(f"No RGA events in bin {b}")
    return lambda *v: sum(term(*v) for term in terms), counts


def worker(b, nh3, carbon, rga, auxiliary, beam, depol, stage=1):
    periods = tuple(auxiliary)
    ammonia_terms, na = rgc_terms(nh3, periods, beam, depol, stage)
    carbon_terms, nc = rgc_terms(carbon, periods, beam, depol, stage)
    hydrogen, nh = hydrogen_term(rga, b, depol, stage)
    inputs = hydrogen, carbon_terms, ammonia_terms, auxiliary
    fits = five_fits(*inputs) if stage == 1 else five_uu_fits(*inputs, recovery=stage=="2b")
    return dict(bin_number=b, tprime=float(nh3[0]["minus_tprime"].mean()),
                counts=dict(NH3=na, C=nc, H2=nh), dilution=auxiliary, fits=fits)


def subset(sample, b):
    events, states = sample
    mask = events["bin_number"] == b
    keys = ("period_index", "runnum", "phi", "rW", "rV", "rB", "helicity", "minus_tprime")
    return {k: events[k][mask] for k in keys}, states


PROFILE_BINS = (1, 5, 6, 12, 18, 19)


def scan_axis(fn, fit, key, nominal, grid):
    """Walk outwards from the optimum, also restarting each point independently."""
    center = fit["values"][key]
    points = []
    values = sorted(set([*map(float, grid), center, nominal, 0.]))
    for side in ([v for v in values if v >= center], [v for v in reversed(values) if v < center]):
        warm = fit["values"]
        for value in side:
            trials = []
            for seed in (warm, fit["nested"]["values"], fit["values"],
                         dict(u1=0., u2=.5 if key=="u1" else 0., lu1=0.)):
                start = [value if k == key else seed[k] for k in RATIOS]
                if any(list(t["start"].values()) == start for t in trials):
                    continue
                if not np.isfinite(fn(*start)):
                    continue
                trial = recovery_attempt(fn, RATIOS, start, (key,))
                trials.append(trial)
                if sum(t["valid"] and t["accurate_covariance"] for t in trials) >= 2:
                    break
            valid = [t for t in trials if t["valid"] and t["accurate_covariance"]
                     and np.isfinite(t["minimum_nll"])]
            point = dict(value=value, valid=False, trials=trials, two_delta_nll=None,
                         status="failed" if trials else "no_finite_start")
            if valid:
                best = min(valid, key=lambda t:t["minimum_nll"])
                nll = best["minimum_nll"]
                warm = best["values"]
                lower = any(t["minimum_nll"] < nll-.001 for t in trials)
                point.update(valid=not lower, status="lower_failed_trial" if lower else "ok",
                             minimum_nll=nll, values=warm,
                             different_minima=any(t["minimum_nll"] > nll+.01 for t in valid))
            points.append(point)
    return sorted(points, key=lambda p:p["value"])


def profile_fit(fn, nominal, grid):
    fit = recover(fn, RATIOS, [0.,0.,.05])
    scans = {k: scan_axis(fn, fit, k, nominal[k], grid) for k in RATIOS[:2]}
    # A constrained point below the global minimum is a new starting point,
    # never a reason to clip a negative likelihood difference to zero.
    feasible = [p for scan in scans.values() for p in scan if "minimum_nll" in p]
    best = fit
    retry = None
    if feasible:
        low = min(feasible, key=lambda p:p["minimum_nll"])
        if low["minimum_nll"] < fit["minimum_nll"]-.001:
            retry = recovery_attempt(fn, RATIOS, [low["values"][k] for k in RATIOS])
            if retry["valid"] and retry["accurate_covariance"] and retry["minimum_nll"] < fit["minimum_nll"]:
                best = retry
    reliable = (best["valid"] and best["accurate_covariance"] and np.isfinite(best["minimum_nll"])
                and not any(p["minimum_nll"] < best["minimum_nll"]-.001 for p in feasible)
                and not any(t["minimum_nll"] < best["minimum_nll"]-.001 for t in fit["trials"])
                and fit["nested"]["minimum_nll"] >= best["minimum_nll"]-.001)
    for point in feasible:
        if reliable and point["valid"]:
            point["two_delta_nll"] = 2*(point["minimum_nll"]-best["minimum_nll"])
    return dict(initial_fit=fit, retry=retry, reference_valid=bool(reliable),
                minimum_nll=best["minimum_nll"], values=best["values"], errors=best["errors"],
                nominal=nominal, profiles=scans)


def profile_worker(b, model, sample, nominal, npoints):
    if model == "hydrogen":
        fn, counts = hydrogen_term(sample, b, True, 2)
    else:
        import extract_structure_function_ratios as prod
        terms, counts = rgc_terms(sample, prod.PERIODS, prod.BEAM_POLARIZATION, True, 2)
        def fn(*v):
            return sum(term(*v) for term in terms)
    result = profile_fit(fn, nominal, np.linspace(-1.,1.,npoints))
    return dict(result, bin_number=b, model=model, counts=counts)


def run_profiles(args, out, ammonia, rga, bins):
    # Exported from unpolarized_validation/checkpoints/bin_XX.json. Empty
    # likelihood fields are invalid points, retained as gaps in each curve.
    ref = pd.read_csv(HERE/"approved_uu_profiles.csv", float_precision="round_trip")
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = []
        for b in bins:
            nominal = {k:float(ref.loc[(ref.bin_number==b)&(ref.parameter==k),"nominal"].iloc[0])
                       for k in RATIOS[:2]}
            for model, sample in (("hydrogen",rga), ("ammonia",subset(ammonia,b))):
                jobs.append(pool.submit(profile_worker,b,model,sample,nominal,args.profile_points))
        for job in as_completed(jobs):
            r = job.result()
            results.append(r)
            import extract_structure_function_ratios as prod
            prod.write_json(out/f"bin_{r['bin_number']:02d}_{r['model']}.json",r)
            print(f"[{len(results)}/{len(jobs)}] {r['model']} bin {r['bin_number']} "
                  f"reference valid={r['reference_valid']}",flush=True)
    return dict(stage="2c", scans=sorted(results,key=lambda r:(r["bin_number"],r["model"])),
                approved=ref.to_dict("records"))


def profile_outputs(payload, out):
    ref = pd.DataFrame(payload["approved"])
    rows = []
    for r in payload["scans"]:
        for k,points in r["profiles"].items():
            for p in points:
                rows.append(dict(bin_number=r["bin_number"],model=r["model"],parameter=k,
                                 value=p["value"],two_delta_nll=p["two_delta_nll"],
                                 status=p["status"],reference_valid=r["reference_valid"],
                                 at_nominal=p["value"]==r["nominal"][k],at_zero=p["value"]==0.,
                                 best_fit=r["values"][k],hesse_error=r["errors"][k],
                                 **p.get("values",{})))
    df = pd.DataFrame(rows)
    df.to_csv(out/"results.csv",index=False)
    df[df.at_nominal|df.at_zero].to_csv(out/"profile_checks.csv", index=False)
    for k, label in zip(RATIOS, (r"$F_{UU}^{\cos\phi}/F_{UU}$",r"$F_{UU}^{\cos 2\phi}/F_{UU}$")):
        fig, axes = plt.subplots(2,3,figsize=(13,7),sharex=True,sharey=True)
        for b,ax in zip(PROFILE_BINS,axes.flat):
            old = ref[(ref.bin_number==b)&(ref.parameter==k)]
            ax.set_title(f"Bin {b}")
            ax.axvline(old.nominal.iloc[0],color=".5",ls=":",lw=1)
            for y in (1.,3.84):
                ax.axhline(y,color=".68",lw=.9,ls="--")
            for model,name,color in (("hydrogen","RGA H₂","#0072B2"),("ammonia","RGC NH₃","#D55E00"),
                                     ("nominal","Approved RGC (seven ratios)","black")):
                s = old if model=="nominal" else df[(df.bin_number==b)&(df.parameter==k)&(df.model==model)]
                ax.plot(s.value,s.two_delta_nll,".-",color=color,label=name,lw=1.3,ms=3)
            ax.set(xlim=(-1,1),ylim=(-.15,10))
            ax.tick_params(direction="in",top=True,right=True)
        fig.legend(*axes.flat[0].get_legend_handles_labels(),ncol=3,loc="upper center",frameon=False)
        fig.supxlabel(label)
        fig.supylabel(r"$2\Delta\mathrm{NLL}$")
        fig.tight_layout(rect=(.02,.035,1,.93))
        fig.savefig(out/f"profile_{k}.png",dpi=200)
        plt.close(fig)


def run(args, out):
    import extract_structure_function_ratios as prod
    import extract_structure_function_ratios_carbon_subtracted as companion
    cut = (HERE/prod.DEFAULT_CUT_JSON).resolve()
    src = prod.find_default_dilution_json((HERE/prod.DEFAULT_DILUTION_DIR).resolve())
    prod.validate_dilution_cut_source(src, cut)
    cuts = prod.load_channel_cuts(cut, cut_label="nominal")
    dilution = prod.load_dilution_factors(src, cut_label="nominal")
    bins = PROFILE_BINS if args.stage == "2c" else range(1, prod.NUMBER_OF_BINS+1)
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
    if args.stage == "2c":
        return dict(run_profiles(args,out,ammonia,rga,bins), rga=identity, cuts=str(cut))
    carbon = sample("C", companion.carbon_records(info))
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {}
        for b in bins:
            aux = {p: (dilution[p,b].value, dilution[p,b].stat_uncertainty) for p in prod.PERIODS}
            jobs[pool.submit(worker, b, subset(ammonia,b), subset(carbon,b), rga,
                             aux, prod.BEAM_POLARIZATION, args.depol, args.stage)] = b
        for job in as_completed(jobs):
            b = jobs[job]
            results[b] = job.result()
            if args.stage == "2b":
                prod.write_json(out/f"bin_{b:02d}.json", results[b])
                for model, fit in results[b]["fits"].items():
                    if fit["warnings"]:
                        print(f"Bin {b} {model}: {fit['warnings']}", flush=True)
            print(f"[{len(results)}/24] finished bin {b}", flush=True)
    return dict(stage=args.stage, bins=[results[b] for b in bins], depol=args.depol,
                calibration=bool(args.calibration), rga=identity, cuts=str(cut), dilution=str(src))


LIMITS = {"UU": (-1,1), "LL": (-1,1), "LU": (-.4,.4), "UL": (-.4,.4)}


SERIES = [
    ("hydrogen", r"$\mathrm{H}_2$", "#0072B2", "o"),
    ("carbon", "C", "#D55E00", "s"),
    ("ammonia", r"$\mathrm{NH}_3$", "#009E73", "^"),
    ("nh3_c", r"$p$ from $\mathrm{NH}_3+\mathrm{C}$", "#CC79A7", "D"),
    ("all_three", r"$p$ from all targets", "#252525", "v")]


def plot_comparison(data, out, parameter="A"):
    rows = sorted(data["bins"], key=lambda r:r["bin_number"])
    if [r["bin_number"] for r in rows] != list(range(1,25)):
        raise ValueError("Expected bins 1 through 24")
    fits = [[r["fits"][s[0]] for s in SERIES] for r in rows]
    def column(k):
        return np.array([[f[k][parameter] for f in group] for group in fits], float)
    values, errors = column("values"), column("errors")
    good = np.array([[f["valid"] and f["accurate_covariance"] for f in group] for group in fits])
    if data.get("stage") == "2b":
        good &= np.array([[not set(f["warnings"]).intersection(
            {"above_stage_1","lower_unreliable_minimum","invalid_baseline"}) for f in group] for group in fits])
    good &= np.isfinite(values) & np.isfinite(errors) & (errors > 0)
    means = values.mean(axis=1)
    ratios = np.full_like(values, np.nan)
    usable = good.all(axis=1) & (means != 0)
    ratios[usable] = values[usable]/means[usable,None]
    uu = parameter in ("u1", "u2")
    ymax = LIMITS["UU" if uu else "LU"][1]
    label = {"u1": r"$F_{UU}^{\cos\phi}/F_{UU}$", "u2": r"$F_{UU}^{\cos 2\phi}/F_{UU}$",
             "lu1": r"$F_{LU}^{\sin\phi}/F_{UU}$", "A": r"$F_{LU}^{\sin\phi}/F_{UU}$"
             if data["depol"] else r"$A_{LU}^{\sin\phi}$"}[parameter]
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
        top.set_ylim(-ymax,ymax)
        top.set_yticks(np.linspace(-ymax,ymax,11 if uu else 9))
        top.set_title("$"+rf"{edges[j]:.2f}\leq x_B < {edges[j+1]:.2f}$",fontsize=13,pad=6)
        top.set_ylabel(label, fontsize=13)
        lo, hi = (-2,4) if uu else (0,2.1)
        low.set(ylim=(lo,hi),yticks=[-2,0,1,2,4] if uu else [0,.5,1,1.5,2])
        low.set_ylabel(r"$R/\overline{R}$",fontsize=12)
        low.set_xlabel(r"$-t^{\prime}\ (\mathrm{GeV}^2)$",fontsize=12,labelpad=2)
        ix = np.arange(6*j,6*j+6)
        for k,(_,_,color,marker) in enumerate(SERIES):
            xx = x[ix]+(k-2)*.018
            ok = good[ix,k]
            top.plot(xx[~ok], values[ix,k][~ok], "x", color=color, ms=6)
            top.errorbar(xx[ok], values[ix,k][ok], yerr=errors[ix,k][ok], fmt=marker,ms=5.1,
                         capsize=2, color=color, lw=1.1, mew=.85)
            yy = ratios[ix,k]
            inside = (yy>=lo)&(yy<=hi)
            low.plot(xx[inside], yy[inside], marker, ms=4.8, color=color)
            for u,v in zip(xx[~inside],yy[~inside]):
                if not np.isfinite(v):
                    continue
                y = hi-.12*(hi-lo) if v>hi else lo+.12*(hi-lo)
                low.plot(u,y,"^" if v>hi else "v",ms=6,color=color)
                low.annotate(f"{v:.2f}",(u,y),xytext=(-5,0),textcoords="offset points",
                             ha="right",va="center",color=color,fontsize=9,weight="bold")
    fig.legend(handles=[Line2D([],[],color=c,marker=m,ls="",ms=6,label=l)
                        for _,l,c,m in SERIES],loc="upper center",ncol=5,
               frameon=False,fontsize=12,handletextpad=.1,columnspacing=1.35)
    if not good.all():
        fig.text(.5,.004,"× indicates a flagged fit. Ratios omitted where any fit is flagged.",ha="center",fontsize=9)
    filename = "comparison.png" if parameter == "A" else f"comparison_{parameter}.png"
    fig.savefig(out/filename,dpi=320)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("1","2","2b","2c"), default="2b",
                        help="1: LU only. 2: LU and both UU terms. 2b (default): same fit with recovery. 2c: UU profiles.")
    parser.add_argument("--profile-points", type=int, default=81)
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
    if args.profile_points < 3:
        parser.error("Use at least three grid points")
    if args.stage in ("1","2"):
        args.stage = int(args.stage)
    if not args.depol and args.stage != 1:
        parser.error("--direct-bsa requires --stage 1")
    folder = "stage_0"+args.stage if isinstance(args.stage,str) else f"stage_{args.stage:02d}"
    if not args.depol:
        folder = "stage_01_direct_bsa"
    out = args.output_dir or HERE/"output"/"fit_comparison"/folder
    out.mkdir(parents=True, exist_ok=True)
    import extract_structure_function_ratios as prod
    payload = run(args, out)
    prod.write_json(out/"results.json", payload)
    if args.stage == "2c":
        profile_outputs(payload,out)
        print(f"Profile results saved in {out}")
        return
    rows = []
    for r in payload["bins"]:
        for model, fit in r["fits"].items():
            for k in (RATIOS if args.stage != 1 else ("A",)):
                rows.append(dict(bin_number=r["bin_number"], mean_minus_tprime=r["tprime"], model=model,
                                 observable=k if k != "A" else ("lu1" if args.depol else "direct_bsa"),
                                 amplitude=fit["values"][k], stat=fit["errors"][k],
                                 valid=fit["valid"], accurate_covariance=fit["accurate_covariance"]))
                if args.stage == "2b":
                    rows[-1].update(nll=fit["minimum_nll"], stage_1_nll=fit["nested"]["minimum_nll"],
                                    improvement=fit["nll_improvement"], warnings=",".join(fit["warnings"]))
    pd.DataFrame(rows).to_csv(out/"results.csv", index=False)
    for k in (RATIOS if args.stage != 1 else ("A",)):
        plot_comparison(payload, out, k)
    print(f"Results and comparison figure saved in {out}")


if __name__ == "__main__":
    main()
