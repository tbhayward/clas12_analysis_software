"""Compare nominal, NH3 + carbon (joint), RGA alone and all samples (combined). No signed events or MC.

Within each bin the nominal integrated dilution is used as the fraction
of the phi-independent UU coefficient. This is a model assumption, not
an acceptance correction. Carbon represents all unpolarized backgrounds.
The auxiliary dilution constraints are treated as independent as in production.
Hesse errors are conditional on these assumptions. Differences from nominal
are correlated and should not be assigned independent-error pulls.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from iminuit import Minuit

import extract_structure_function_ratios as prod

HERE = Path(__file__).resolve().parent
H = prod.PHYSICS_PARAMETERS
C = tuple("carbon_" + k for k in H[:3])
F = tuple("f_" + p for p in prod.PERIODS)
NAMES = H + C + F


def carbon_records(path):
    records = {}
    period = None
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith("#"):
            fields = line[1:].split()
            period = (fields[1].lower() if len(fields) >= 3 and fields[0] == "RGC"
                      and fields[2] == "C" else None)
        elif line and period in prod.PERIODS:
            fields = line.split(",")
            run = int(fields[0])
            qp, qm = map(float, fields[2:4])
            if (run in records or not np.isfinite([qp, qm]).all()
                    or min(qp, qm) < 0 or (qp == 0) != (qm == 0)):
                raise ValueError(f"Invalid or duplicate carbon run {run}")
            records[run] = prod.RunRecord(period, run, qp, qm, 0., 0.)
    if {r.period for r in records.values() if r.charge_plus > 0} != set(prod.PERIODS):
        raise ValueError("Missing carbon exposures")
    return records


def mix(h, c, f):
    # make_bin_nll already supplies the factor f on UL and LL.
    return tuple(f*x + (1-f)*y for x, y in zip(h[:3], c)) + tuple(h[3:])


LT = HERE.parents[1] / "sigmaL_sigmaT"


RGA_OUTPUTS = {"all": "carbon_rga", "inbending": "carbon_rga_inbending",
               "out-q2": "carbon_rga_out_q2gt1p5"}


def rga_inputs(folder, calibration, bins, sample):
    """Fingerprint the selected note bins, excluding RGK."""
    import sys
    sys.path.insert(0, str(LT))
    import piplus_feasibility as lt
    records = lt.calibration(calibration)
    counts = np.zeros(prod.NUMBER_OF_BINS, dtype=int)
    files = {}
    identity = dict(sample=sample, selection_code=prod.sha256_file(LT/"piplus_feasibility.py"),
                    calibration=prod.sha256_file(calibration) if calibration else "equal exposure")
    for p in lt.PERIODS:
        if not p.startswith("rga_") or (sample == "inbending" and "_inb_" not in p):
            continue
        path = folder/p/"selection.json"
        meta = json.loads(path.read_text())
        if meta.get("source", {}).get("t_definition") != "mesonic_pi_plus_v1":
            raise ValueError(f"{path}: rebuild RGA selection with mesonic t using piplus_feasibility.py --select")
        if meta["binning"] != "note" or meta["entry_limit"] is not None:
            raise ValueError(f"Need full note selection for {p}")
        counts += np.asarray(meta["selected_counts"], dtype=int)
        files[p] = [path.parent/name for name in meta["selected_chunks"]]
        identity[p] = [prod.sha256_file(path), [(str(v), v.stat().st_size, v.stat().st_mtime_ns)
                                               for v in files[p]]]
    print(f"RGA {sample}: {list(files)}, counts before optional Q² cut:", counts.tolist(), flush=True)
    empty = [b for b in bins if not counts[b-1]]
    if empty:
        raise ValueError(f"No RGA events in bins {empty}. Inspect selection.json peak fits before fitting.")
    return (files, records, sample), identity


def hydrogen_term(inputs, b):
    import sys
    if str(LT) not in sys.path:
        sys.path.insert(0, str(LT))
    from piplus_feasibility import exposure
    files, records, sample = inputs
    blocks, summary = [], {}
    for period, paths in files.items():
        pieces = []
        for path in paths:
            chunk = np.load(path, mmap_mode="r")
            mask = chunk["bin"] == b
            if sample == "out-q2" and "_out_" in period:
                mask &= chunk["Q2"] > 1.5
            pieces.append(chunk[mask])
        if not pieces or not sum(map(len, pieces)):
            summary[period] = {"count": 0}
            continue
        rows = np.concatenate(pieces)
        lu, imbalance = exposure(rows, period, records)
        summary[period] = dict(count=len(rows), mean_Q2=rows["Q2"].mean(),
                               mean_epsilon=rows["epsilon"].mean())
        blocks.append(np.stack((rows["uu1"], rows["uu2"], lu, imbalance, rows["helicity"])))
    if not blocks:
        raise ValueError(f"No RGA events in bin {b}")
    v, d, w, imbalance, helicity = np.concatenate(blocks, axis=1)
    charge = (1 + helicity*imbalance)/2

    def nll(u1, u2, lu1):
        # Same observed-event probability as production, conditional on RGA run.
        uu, beam = 1 + v*u1 + d*u2, w*lu1
        factor, denom = uu + helicity*beam, uu + imbalance*beam
        if np.any(factor <= prod.CROSS_SECTION_FLOOR) or np.any(denom <= prod.CROSS_SECTION_FLOOR):
            return prod.INVALID_NLL
        prob = charge * factor / denom
        if np.any(~np.isfinite(prob)) or np.any(prob <= 0) or np.any(prob > 1+1e-10):
            return prod.INVALID_NLL
        return -float(np.log(np.maximum(prob, prod.PROBABILITY_FLOOR)).sum())
    return nll, summary


def fit_hydrogen(term):
    trials = []
    for initial in (prod.PARAMETER_INITIAL_VALUES, dict.fromkeys(H[:3], 0.)):
        m = Minuit(term, **{k: initial[k] for k in H[:3]})
        m.errordef = Minuit.LIKELIHOOD
        for k in H[:3]:
            m.limits[k] = prod.PARAMETER_LIMITS[k]
        m.migrad()
        m.hesse()
        trials.append(prod.minuit_result_payload(m))
    return min(trials, key=lambda t: (not t["valid"], t["minimum_nll"]))


def joint_objective(nh3, carbon, dilution, b):
    # One production call per period ensures each Gaussian penalty occurs once.
    ammonia = [prod.make_bin_nll(*nh3, dilution, b, "nominal", active_periods=(p,))[0]
               for p in prod.PERIODS]
    control, _ = prod.make_bin_nll(*carbon, prod._unit_dilutions(), b, "nominal")
    def nll(*params):
        h, c, fs = params[:7], params[7:10], params[10:]
        total = control(*c, 0., 0., 0., 0., 1., 1., 1.)
        for term, f in zip(ammonia, fs):
            total += term(*mix(h, c, f), *fs)
        return total
    return nll


def fit_bin(nh3, carbon, dilution, b):
    nominal = prod.fit_one_variant(*nh3, dilution, b, "nominal")
    objective = joint_objective(nh3, carbon, dilution, b)
    aux = [dilution[p, b] for p in prod.PERIODS]
    fs = [r.value for r in aux]
    seed = [nominal["values"][k] for k in H]
    return fit_joint(objective, aux, fs, seed, nominal, b)


def fit_joint(objective, aux, fs, seed, nominal, b):
    starts = [seed + seed[:3], [0.]*10, [0.]*7 + [0.2, -0.15, 0.05]]
    trials = []
    for start in starts:
        if not objective(*start, *fs) < prod.INVALID_NLL:
            continue
        m = Minuit(objective, *start, *fs, name=NAMES)
        m.errordef = Minuit.LIKELIHOOD
        for key in H:
            m.limits[key] = prod.PARAMETER_LIMITS[key]
        for key, r in zip(F, aux):
            width = max(8*r.stat_uncertainty, .2*r.value, .02)
            m.limits[key] = max(1e-6, r.value-width), r.value+width
            m.fixed[key] = r.stat_uncertainty == 0
        m.migrad(ncall=12000)
        m.hesse()
        trials.append(prod.minuit_result_payload(m))
    best = min(trials, key=lambda t: (not t["valid"], t["minimum_nll"]))
    warnings = []
    for label, fit in (("nominal", nominal), ("joint", best)):
        if not (fit["valid"] and fit["accurate_covariance"] and fit["positive_definite_covariance"]):
            warnings.append(label + "_fit_or_covariance")
        if fit["parameters_at_limit"]:
            warnings.append(label + "_at_limit")
    if any(t["minimum_nll"] < best["minimum_nll"] - .01 for t in trials):
        warnings.append("lower_failed_minimum")
    if any(t["valid"] and t["minimum_nll"] > best["minimum_nll"] + .01 for t in trials):
        warnings.append("different_local_minima")
    if best["correlation"] is not None:
        corr = np.asarray(best["correlation"])
        if np.max(abs(corr[:7, 7:10])) > .95:
            warnings.append("strong_H_C_correlation")
    return dict(bin_number=b, nominal=nominal, joint=best, trials=trials, warnings=warnings)


def comparison(result):
    base, joint = result["nominal"], result["joint"]
    for k in NAMES:
        row = dict(bin_number=result["bin_number"], parameter=k,
                   joint=joint["values"][k], joint_error=joint["errors"][k],
                   warnings=",".join(result["warnings"]))
        if k in base["values"]:
            row.update(nominal=base["values"][k], nominal_error=base["errors"][k],
                       shift=row["joint"]-base["values"][k])
        for label in ("rga", "combined"):
            if label in result and k in result[label]["values"]:
                fit = result[label]
                row[label] = fit["values"][k]
                row[label+"_error"] = fit["errors"][k]
                if k in base["values"]:
                    row[label+"_shift"] = row[label] - row["nominal"]
                row[label+"_valid"] = fit["valid"]
                row[label+"_accurate_covariance"] = fit["accurate_covariance"]
        if "combined" in result:
            row["combined_warnings"] = ",".join(result["combined_warnings"])
        yield row


def bin_sample(sample, b):
    events, states = sample
    mask = events["bin_number"] == b
    return {k: v[mask] for k, v in events.items()}, states


def fit_worker(ammonia, carbon, dilution, b, rga=None):
    print(f"Fitting bin {b} (pid {os.getpid()})", flush=True)
    result = fit_bin(ammonia, carbon, dilution, b)
    if rga is None:
        return result
    term, summary = hydrogen_term(rga, b)
    hydrogen = fit_hydrogen(term)
    objective = joint_objective(ammonia, carbon, dilution, b)

    def combined(*params):
        return objective(*params) + term(*params[:3])

    aux = [dilution[p, b] for p in prod.PERIODS]
    base = result["nominal"]
    seed = [base["values"][k] for k in H]
    full = fit_joint(combined, aux, [r.value for r in aux], seed, base, b)
    result.update(rga_sample=rga[2], rga=hydrogen, rga_periods=summary, combined=full["joint"],
                  combined_trials=full["trials"], combined_warnings=full["warnings"])
    return result


def read_checkpoint(path, expected):
    if not path.exists():
        return None
    try:
        result = json.loads(path.read_text())
        for key, value in expected.items():
            if result.get(key) != value:
                return None
        # Reject truncated or incomplete fits, but preserve completed fits with warnings.
        for label in ("nominal", "joint"):
            fit = result[label]
            for name in (H + F if label == "nominal" else NAMES):
                fit["values"][name]
                fit["errors"][name]
        if expected.get("with_rga"):
            for label, names in (("combined", NAMES), ("rga", H[:3])):
                for k in names:
                    result[label]["values"][k]
                    result[label]["errors"][k]
        list(comparison(result))
        return result
    except (ValueError, KeyError, TypeError, AttributeError):
        return None


def plot_comparison(results, out):
    """Use nominal bin coordinates for every fit with small offsets for visibility."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    styles = [("nominal", "Nominal RGC", "#153954", "o"),
              ("rga", "RGA alone", "#a74b00", "s"),
              ("joint", "NH₃ + C", "#8554ab", "^"),
              ("combined", "NH₃ + C + RGA", "#008477", "D")]
    fig, axes = plt.subplots(7, 4, figsize=(16, 18), sharex=True, sharey="row")
    for i, key in enumerate(H):
        for j, (low, high) in enumerate(prod.XB_BINS):
            ax = axes[i, j]
            ax.axhline(0, color=".75", lw=.8)
            ax.set_xlim(0, 1.3)
            if not j:
                ax.set_ylabel(prod.PARAMETER_LABELS[key], fontsize=14)
            if not i:
                ax.set_title(rf"${low:.2f} < x_B < {high:.2f}$")
            for b in range(6*j+1, 6*j+7):
                if b not in results:
                    continue
                row = results[b]
                for index, (model, _, color, marker) in enumerate(styles):
                    fit = row[model]
                    value = fit["values"].get(key)
                    if value is None:
                        continue
                    good = (fit["valid"] and fit["accurate_covariance"] and
                            fit["positive_definite_covariance"] and not fit["parameters_at_limit"])
                    x = row["nominal"]["metadata"]["mean_minus_tprime_gev2"]
                    ax.errorbar(x+.024*(index-1.5), value, yerr=fit["errors"][key] if good else None,
                                color=color, fmt=marker if good else "x", ms=5, lw=1, capsize=2)
    handles = [Line2D([], [], color=c, marker=m, ls="", label=l) for _, l, c, m in styles]
    handles.append(Line2D([], [], color=".4", marker="x", ls="", label="Fit or covariance flagged"))
    fig.legend(handles=handles, loc="upper center", ncol=5, fontsize=13)
    fig.supxlabel(r"Nominal mean $-t'$ (GeV$^2$)    •    horizontal offsets for clarity")
    fig.tight_layout(rect=(0,.025,1,.97))
    fig.savefig(out/"four_fit_comparison.png", dpi=170)
    plt.close(fig)


def run_bins(args, out, ammonia, carbon, dilution, source, cut, signature, rga=None):
    out.mkdir(parents=True, exist_ok=True)
    results, pending = {}, {}
    for b in args.bins:
        counts = {
            label: {p: int(np.sum((events["bin_number"] == b) &
                                  (events["period_index"] == prod.PERIOD_INDEX[p])))
                    for p in prod.PERIODS}
            for label, (events, _) in (("NH3", ammonia), ("C", carbon))}
        expected = dict(bin_number=b, with_rga=rga is not None, counts=counts, signature=signature,
                        dilution_source=str(source), cut_source=str(cut))
        saved = None if args.refit else read_checkpoint(
            out/f"bin_{b:02d}.json", expected)
        if saved is None:
            pending[b] = expected
        else:
            results[b] = saved
            print(f"Resumed bin {b}, warnings: {saved['warnings']}", flush=True)

    def save(b, result):
        result.update(pending[b])
        path = out/f"bin_{b:02d}.json"
        tmp = path.with_suffix(f".{os.getpid()}.tmp")
        prod.write_json(tmp, result)
        tmp.replace(path)
        if "combined" in result:
            print(f"Bin {b} combined warnings: {result['combined_warnings']}", flush=True)
        results[b] = result
        print(f"[{len(results)}/{len(args.bins)}] Saved bin {b}, warnings: "
              f"{result['warnings']}", flush=True)

    workers = min(args.workers, len(pending))
    print(f"{len(pending)} bins pending, {workers} fit workers", flush=True)
    if workers == 1:
        for b in pending:
            save(b, fit_worker(bin_sample(ammonia, b), bin_sample(carbon, b), dilution, b, rga))
    elif workers:
        # Send only each bin's events, keeping the full caches in the parent.
        failures = {}
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = {pool.submit(fit_worker, bin_sample(ammonia, b), bin_sample(carbon, b),
                                dilution, b, rga): b for b in pending}
            for job in as_completed(jobs):
                b = jobs[job]
                try:
                    save(b, job.result())
                except Exception as exc:
                    failures[b] = exc
                    print(f"Bin {b} failed: {exc}", flush=True)
        if failures:
            raise RuntimeError(f"Failed bins: {sorted(failures)}") from next(iter(failures.values()))

    rows = [row for b in sorted(results) for row in comparison(results[b])]
    tmp = out/f"comparison.{os.getpid()}.tmp"
    pd.DataFrame(rows).to_csv(tmp, index=False)
    tmp.replace(out/"comparison.csv")
    if rga is not None:
        kinematics = []
        for b, result in sorted(results.items()):
            meta = result["nominal"]["metadata"]
            periods = [p for p in result["rga_periods"].values() if p["count"]]
            weights = [p["count"] for p in periods]
            kinematics.append(dict(
                bin_number=b, sample=result["rga_sample"], rga_count=sum(weights),
                rgc_Q2=meta["mean_Q2_gev2"], rgc_epsilon=meta["mean_epsilon"],
                rga_Q2=np.average([p["mean_Q2"] for p in periods], weights=weights),
                rga_epsilon=np.average([p["mean_epsilon"] for p in periods], weights=weights)))
        pd.DataFrame(kinematics).to_csv(out/"kinematics.csv", index=False)
        plot_comparison(results, out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 11), default=8,
                        help="Parallel bin fits (default 8, maximum 10)")
    parser.add_argument("--refit", action="store_true")
    parser.add_argument("--rgc-only", action="store_true", help="Skip both RGA fits")
    parser.add_argument("--rga-dir", type=Path, default=LT/"output/piplus_feasibility/note")
    parser.add_argument("--calibration", type=Path, help="RGA run polarization and charge CSV")
    parser.add_argument("--bins", type=prod.parse_bin_list, default=range(1, prod.NUMBER_OF_BINS+1))
    parser.add_argument("--run-info-csv", type=Path, default=HERE/prod.DEFAULT_RUN_INFO_CSV)
    parser.add_argument("--cut-json", type=Path, default=HERE/prod.DEFAULT_CUT_JSON)
    parser.add_argument("--dilution-json", type=Path)
    parser.add_argument("--input", type=prod.parse_input_override, action="append", default=[])
    parser.add_argument("--carbon-input", type=prod.parse_input_override, action="append", default=[])
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--rga-sample", choices=RGA_OUTPUTS, default="all",
                        help="inbending selects three inbending periods. out-q2 uses all five, "
                             "requiring Q² > 1.5 GeV² only for outbending.")
    args = parser.parse_args()
    if args.rgc_only and args.rga_sample != "all":
        parser.error("--rgc-only excludes RGA sample variations")
    out = (args.output_dir or HERE/"output"/RGA_OUTPUTS[args.rga_sample]).resolve()
    print(f"Output directory: {out}", flush=True)
    production = (HERE/"output/asymmetry_extraction").resolve()
    if out == production or production in out.parents:
        parser.error("Choose a directory outside production results")
    cut = args.cut_json.resolve()
    source = (args.dilution_json or prod.find_default_dilution_json(
        (HERE/prod.DEFAULT_DILUTION_DIR).resolve())).resolve()
    prod.validate_dilution_cut_source(source, cut)
    cuts = prod.load_channel_cuts(cut, cut_label="nominal")
    dilution = prod.load_dilution_factors(source, cut_label="nominal")

    identities = {}
    rga = None
    if not args.rgc_only:
        rga, identities["RGA"] = rga_inputs(args.rga_dir.resolve(), args.calibration, args.bins, args.rga_sample)
        print("RGA exposure:", args.calibration or "equal helicity charges", flush=True)

    def sample(target, records, overrides):
        paths = {p: prod.PAPER_VERSIONS_DIR/f"rgc_{p}_inb_{target}_epi+_mom_corrections.root"
                 for p in prod.PERIODS}
        paths.update(overrides)
        cache = HERE/"output/carbon_subtracted"/f"{target}.npz" if not overrides else out/f"{target}.npz"
        tree = prod.DEFAULT_TREE_NAME
        identity = prod._cache_identity(paths, tree, records)
        identities[target] = identity
        if not prod._event_cache_path(cache).exists():
            prod.build_event_cache(paths, tree, prod.DEFAULT_CHUNK_SIZE, records, cuts, cache)
        prod.validate_event_cache(cache, cuts, identity)
        return prod.load_event_cache(cache), prod.run_state_arrays(records)

    ammonia = sample("NH3", prod.parse_run_info_csv(args.run_info_csv), args.input)
    carbon = sample("C", carbon_records(args.run_info_csv), args.carbon_input)
    provenance = dict(inputs=identities, cuts=prod.sha256_file(cut),
                      dilution=prod.sha256_file(source), code=prod.sha256_file(Path(__file__)))
    signature = hashlib.sha256(json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    run_bins(args, out, ammonia, carbon, dilution, source, cut, signature, rga)


if __name__ == "__main__":
    main()
