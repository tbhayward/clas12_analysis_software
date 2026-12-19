"""Five independent or simultaneous single-harmonic beam-spin fits."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys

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


def main():
    import json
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
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    out = args.output_dir or HERE/"output"/("bsa_depol" if args.depol else "bsa_study")
    out.mkdir(parents=True, exist_ok=True)
    path = out/"stage_01.json"
    if args.report_only:
        payload = json.loads(path.read_text())
    else:
        import extract_structure_function_ratios as prod
        payload = run(args, out)
        prod.write_json(path, payload)
    rows = []
    for r in payload["bins"]:
        for model, fit in r["fits"].items():
            rows.append(dict(bin_number=r["bin_number"], mean_minus_tprime=r["tprime"], model=model,
                             observable="lu1" if payload["depol"] else "direct_bsa",
                             amplitude=fit["values"]["A"], stat=fit["errors"]["A"],
                             valid=fit["valid"], accurate_covariance=fit["accurate_covariance"]))
    pd.DataFrame(rows).to_csv(out/"stage_01.csv", index=False)
    if args.report_only:
        from bsa_report import write_report
        write_report(out)
    else:
        print(f"Results saved in {out}. Run bsa_report.py on the local copy.")


if __name__ == "__main__":
    main()
