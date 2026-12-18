"""Independent NH3 + carbon conditional fit. No signed events or MC.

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


def component_guard(events, states, b, carbon_only=False):
    """Require both pure components positive on sampled kinematics for both
    helicities. Linearity in Pt means only its endpoints need testing."""
    blocks = []
    for p in prod.PERIODS:
        mask = (events["bin_number"] == b) & (events["period_index"] == prod.PERIOD_INDEX[p])
        if not mask.any():
            raise ValueError(f"No events in {p}, bin {b}")
        phi = events["phi"][mask]
        v, rb, rc, w = (events[k][mask] for k in ("rV", "rB", "rC", "rW"))
        pt = states[p]["pt"]
        blocks.append((v*np.cos(phi), rb*np.cos(2*phi), w*np.sin(phi),
                       v*np.sin(phi), rb*np.sin(2*phi), rc, w*np.cos(phi),
                       prod.BEAM_POLARIZATION[p], (pt.min(), pt.max())))

    def valid(h, c):
        for a, d, e, g, j, k, l, pb, endpoints in blocks:
            if np.any(1+a*c[0]+d*c[1]-abs(pb*e*c[2]) <= prod.CROSS_SECTION_FLOOR):
                return False
            if carbon_only:
                continue
            u, beam = 1+a*h[0]+d*h[1], e*h[2]
            target, double = g*h[3]+j*h[4], k*h[5]+l*h[6]
            for pt in endpoints:
                if np.any(u+pt*target-abs(pb*(beam+pt*double)) <= prod.CROSS_SECTION_FLOOR):
                    return False
        return True
    return valid


def joint_objective(nh3, carbon, dilution, b):
    # One production call per period ensures each Gaussian penalty occurs once.
    ammonia = [prod.make_bin_nll(*nh3, dilution, b, "nominal", active_periods=(p,))[0]
               for p in prod.PERIODS]
    control, _ = prod.make_bin_nll(*carbon, prod._unit_dilutions(), b, "nominal")
    valid = component_guard(*nh3, b)
    valid_c = component_guard(*carbon, b, carbon_only=True)

    def nll(*params):
        h, c, fs = params[:7], params[7:10], params[10:]
        if not valid(h, c) or not valid_c(h, c):
            return prod.INVALID_NLL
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
    if not all(0 < f <= 1 for f in fs):
        raise ValueError(f"Unphysical nominal dilution in bin {b}: {fs}")
    seed = [nominal["values"][k] for k in H]
    starts = [seed + seed[:3], [0.]*10, [0.]*7 + [0.2, -0.15, 0.05]]
    trials = []
    for start in starts:
        if not objective(*start, *fs) < prod.INVALID_NLL:
            continue
        m = Minuit(objective, *start, *fs, name=NAMES)
        m.errordef = Minuit.LIKELIHOOD
        for key in H+C:
            m.limits[key] = prod.PARAMETER_LIMITS[key.removeprefix("carbon_")]
        for key, r in zip(F, aux):
            width = max(8*r.stat_uncertainty, .2*r.value, .02)
            m.limits[key] = max(1e-6, r.value-width), min(1., r.value+width)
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
        yield row


def bin_sample(sample, b):
    events, states = sample
    mask = events["bin_number"] == b
    return {k: v[mask] for k, v in events.items()}, states


def fit_worker(ammonia, carbon, dilution, b):
    print(f"Fitting bin {b} (pid {os.getpid()})", flush=True)
    return fit_bin(ammonia, carbon, dilution, b)


def read_checkpoint(path, expected, reuse_legacy=False):
    if not path.exists():
        return None
    try:
        result = json.loads(path.read_text())
        legacy = "signature" not in result and reuse_legacy
        for key, value in expected.items():
            if legacy and key == "signature":
                continue
            if result.get(key) != value:
                return None
        # Reject truncated or incomplete fits, but preserve completed fits with warnings.
        for label in ("nominal", "joint"):
            fit = result[label]
            for name in (H + F if label == "nominal" else NAMES):
                fit["values"][name]
                fit["errors"][name]
        list(comparison(result))
        if legacy:
            print(f"Using unsigned legacy result {path.name} by request", flush=True)
        return result
    except (ValueError, KeyError, TypeError, AttributeError):
        return None


def run_bins(args, out, ammonia, carbon, dilution, source, cut, signature):
    out.mkdir(parents=True, exist_ok=True)
    results, pending = {}, {}
    for b in args.bins:
        counts = {
            label: {p: int(np.sum((events["bin_number"] == b) &
                                  (events["period_index"] == prod.PERIOD_INDEX[p])))
                    for p in prod.PERIODS}
            for label, (events, _) in (("NH3", ammonia), ("C", carbon))}
        expected = dict(bin_number=b, counts=counts, signature=signature,
                        dilution_source=str(source), cut_source=str(cut))
        saved = None if args.refit else read_checkpoint(
            out/f"bin_{b:02d}.json", expected, args.reuse_legacy)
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
        results[b] = result
        print(f"[{len(results)}/{len(args.bins)}] Saved bin {b}, warnings: "
              f"{result['warnings']}", flush=True)

    workers = min(args.workers, len(pending))
    print(f"{len(pending)} bins pending, {workers} fit workers", flush=True)
    if workers == 1:
        for b in pending:
            save(b, fit_worker(bin_sample(ammonia, b), bin_sample(carbon, b), dilution, b))
    elif workers:
        # Send only each bin's events, keeping the full caches in the parent.
        failures = {}
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = {pool.submit(fit_worker, bin_sample(ammonia, b), bin_sample(carbon, b),
                                dilution, b): b for b in pending}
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 11), default=8,
                        help="Parallel bin fits (default 8, maximum 10)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--refit", action="store_true", help="Ignore existing fit checkpoints")
    mode.add_argument("--reuse-legacy", action="store_true",
                      help="Trust pre-parallel results with matching paths and counts only")
    parser.add_argument("--bins", type=prod.parse_bin_list, default=range(1, prod.NUMBER_OF_BINS+1))
    parser.add_argument("--run-info-csv", type=Path, default=HERE/prod.DEFAULT_RUN_INFO_CSV)
    parser.add_argument("--cut-json", type=Path, default=HERE/prod.DEFAULT_CUT_JSON)
    parser.add_argument("--dilution-json", type=Path)
    parser.add_argument("--input", type=prod.parse_input_override, action="append", default=[])
    parser.add_argument("--carbon-input", type=prod.parse_input_override, action="append", default=[])
    parser.add_argument("--output-dir", type=Path, default=HERE/"output/carbon_subtracted")
    args = parser.parse_args()
    out = args.output_dir.resolve()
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

    def sample(target, records, overrides):
        paths = {p: prod.PAPER_VERSIONS_DIR/f"rgc_{p}_inb_{target}_epi+_mom_corrections.root"
                 for p in prod.PERIODS}
        paths.update(overrides)
        cache = out/f"{target}.npz"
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
    run_bins(args, out, ammonia, carbon, dilution, source, cut, signature)


if __name__ == "__main__":
    main()
