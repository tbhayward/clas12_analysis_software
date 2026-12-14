"""Profile R with the joint hydrogen and RGC seven-response likelihood."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

from piplus_feasibility import PERIODS, calibration, calibration_metadata, exposure, np, plt, write_json

RGC = Path(__file__).resolve().parent.parent / "RGC_enpi+" / "asymmetry_extraction"
sys.path.insert(0, str(RGC))
import extract_structure_function_ratios as rgc
from iminuit import Minuit

RESPONSES = ("uu_cos_phi", "uu_cos_2phi", "lu_sin_phi",
             "ul_sin_phi", "ul_sin_2phi", "ll_constant", "ll_cos_phi")
INVALID = rgc.INVALID_NLL


def hydrogen_nll(base, design, helicity, imbalance, responses):
    uu = base + design[:, 0]*responses[0] + design[:, 1]*responses[1]
    lu = design[:, 2]*responses[2]
    if np.any(uu - np.abs(lu) <= rgc.CROSS_SECTION_FLOOR):
        return INVALID
    # endif
    ratio = lu / uu
    return float(np.sum(np.log1p(imbalance * ratio) - np.log1p(helicity * ratio)))


def rgc_term(u, events, states, dilution, bid, periods):
    base = 1-u+u*events["epsilon"]
    scaled = {**events, **{key: events[key] / base for key in ("rB", "rC", "rV", "rW")}}
    # Dividing the spin intensities by the common event factor preserves their
    # conditional probabilities and allows reuse of the production likelihood.
    likelihood, _ = rgc.make_bin_nll(scaled, states, dilution, bid, "nominal",
                                     active_periods=periods)
    supports = []
    phi = scaled["phi"]
    for period in periods:
        mask = scaled["period_index"] == rgc.PERIOD_INDEX[period]
        r_b, r_c, r_v, r_w = (scaled[key][mask] for key in ("rB", "rC", "rV", "rW"))
        angle = phi[mask]
        pb = rgc.BEAM_POLARIZATION[period]
        pt = states[period]["pt"]
        supports.append((period, pt.min(), pt.max(),
                         r_v*np.cos(angle), r_b*np.cos(2*angle), pb*r_w*np.sin(angle),
                         r_v*np.sin(angle), r_b*np.sin(2*angle), pb*r_c,
                         pb*r_w*np.cos(angle)))
    # endfor

    def evaluate(params):
        a, b, lu, ul1, ul2, ll0, ll1 = params[:7]
        factors = dict(zip(rgc.PERIODS, params[7:]))
        for period, pt_min, pt_max, cos1, cos2, sin_lu, sin1, sin2, const, cos_ll in supports:
            uu = 1+a*cos1+b*cos2
            beam = lu*sin_lu
            target = factors[period]*(ul1*sin1+ul2*sin2)
            double = factors[period]*(ll0*const+ll1*cos_ll)
            # At either helicity the factor is affine in signed target polarization.
            for pt in (pt_min, pt_max):
                if np.any(uu+pt*target-np.abs(beam+pt*double) <= rgc.CROSS_SECTION_FLOOR):
                    return INVALID
                # endif
            # endfor
        # endfor
        return float(likelihood(*params))

    return evaluate


def profile_bin(grid, h_data, events, states, dilution, bid):
    epsilon, design, helicity, imbalance = h_data
    periods = tuple(p for p in rgc.PERIODS if np.any(events["period_index"] == rgc.PERIOD_INDEX[p]))
    centers = [dilution[p, bid].value for p in rgc.PERIODS]
    start = [0.0]*7 + centers
    warm = start
    curve = []
    for u in grid:
        base = 1-u+u*epsilon
        target_nll = rgc_term(u, events, states, dilution, bid, periods)
        offset = target_nll(start)

        def objective(*params):
            h_nll = hydrogen_nll(base, design, helicity, imbalance, params)
            r_nll = target_nll(params)
            if max(h_nll, r_nll) >= INVALID:
                return INVALID
            # endif
            return h_nll + r_nll - offset

        fits = []
        for seed in (start, warm):
            if objective(*seed) >= INVALID:
                continue
            # endif
            fit = Minuit(objective, *seed, name=RESPONSES + tuple(f"dilution_{p}" for p in rgc.PERIODS))
            fit.errordef = Minuit.LIKELIHOOD
            fit.errors = [0.01]*10
            for index, period in enumerate(rgc.PERIODS, 7):
                fit.fixed[index] = period not in periods or dilution[period, bid].stat_uncertainty <= 0
                fit.limits[index] = (1e-8, 1)
            # endfor
            fit.migrad()
            if fit.valid and fit.fval < INVALID:
                fits.append(fit)
            # endif
        # endfor
        point = dict(u=float(u), ratio=float(u/(1-u)) if u < 1 else None, valid=bool(fits))
        if fits:
            best = min(fits, key=lambda fit: fit.fval)
            warm = list(best.values)
            best.hesse()
            covariance = best.covariance
            point.update(nll=float(best.fval), edm=float(best.fmin.edm),
                         hydrogen_nll=hydrogen_nll(base, design, helicity, imbalance, warm),
                         rgc_nll_relative_to_zero=target_nll(warm)-offset,
                         parameters=dict(best.values.to_dict()),
                         uu_covariance=(np.asarray(covariance)[:2, :2].tolist()
                                        if covariance is not None and best.accurate else None))
        # endif
        curve.append(point)
    # endfor
    valid = [point for point in curve if point["valid"]]
    if valid:
        minimum = min(point["nll"] for point in valid)
        for point in valid:
            point["delta_deviance"] = 2*(point["nll"]-minimum)
        # endfor
    # endif
    return curve


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calibration", type=Path, nargs="?",
                        help="Optional hydrogen CSV override. Default is 50/50 helicity exposure.")
    parser.add_argument("--output", type=Path, default=Path("output/piplus_feasibility"))
    parser.add_argument("--period", choices=PERIODS, action="append")
    parser.add_argument("--bin", type=int, choices=range(1, 25), action="append")
    parser.add_argument("--grid-points", type=int, default=21)
    parser.add_argument("--q2-range", type=float, nargs=2, metavar=("LOW", "HIGH"))
    parser.add_argument("--rgc-input", action="append", type=rgc.parse_input_override, default=[])
    parser.add_argument("--run-info", type=Path, default=RGC / rgc.DEFAULT_RUN_INFO_CSV)
    parser.add_argument("--cuts", type=Path, default=RGC / rgc.DEFAULT_CUT_JSON)
    parser.add_argument("--dilution", type=Path)
    args = parser.parse_args()
    if args.grid_points < 3 or (args.q2_range and not 0 < args.q2_range[0] < args.q2_range[1]):
        parser.error("Use at least three grid points and an increasing positive Q2 range.")
    # endif

    records = calibration(args.calibration)
    samples = {}
    for period in dict.fromkeys(args.period or PERIODS):
        folder = args.output / "note" / period
        meta = json.loads((folder / "selection.json").read_text())
        if meta["entry_limit"] is not None:
            parser.error(f"{period} selection is limited. Rerun selection with all entries.")
        # endif
        samples[period] = [np.load(folder/name, mmap_mode="r") for name in meta["selected_chunks"]]
        if any("uu1" not in chunk.dtype.names for chunk in samples[period]):
            parser.error(f"{period} selection predates the UU basis. Rerun --select.")
        # endif
    # endfor
    dilution_path = args.dilution or rgc.find_default_dilution_json(RGC / rgc.DEFAULT_DILUTION_DIR)
    rgc.validate_dilution_cut_source(dilution_path, args.cuts)
    dilution = rgc.load_dilution_factors(dilution_path)
    runs = rgc.parse_run_info_csv(args.run_info)
    states = rgc.run_state_arrays(runs)
    inputs = {**rgc.DEFAULT_INPUTS, **dict(args.rgc_input)}
    with tempfile.TemporaryDirectory(prefix="piplus-joint-") as work:
        request = Path(work)/"rgc.npz"
        cache = rgc._event_cache_path(request)
        try:
            rgc.build_event_cache(inputs, rgc.DEFAULT_TREE_NAME, rgc.DEFAULT_CHUNK_SIZE,
                                  runs, rgc.load_channel_cuts(args.cuts), request)
            target = rgc.load_event_cache(request)
        finally:
            cache.unlink(missing_ok=True)
            rgc._cache_metadata_path(cache).unlink(missing_ok=True)
        # endtry
    # endwith

    low, high = args.q2_range or (0, np.inf)
    results = {}
    for bid in dict.fromkeys(args.bin or range(1, 25)):
        mask = ((target["bin_number"] == bid) & (target["Q2"] >= low)
                & (target["Q2"] < high) & (target["epsilon"] > 0) & (target["epsilon"] <= 1))
        events = {key: values[mask] for key, values in target.items()}
        hydrogen = []
        counts = {}
        for period, chunks in samples.items():
            selected = [c[(c["bin"] == bid) & (c["Q2"] >= low) & (c["Q2"] < high)] for c in chunks]
            if not any(len(c) for c in selected):
                continue
            # endif
            data = np.concatenate(selected)
            lu, imbalance = exposure(data, period, records)
            hydrogen.append((data["epsilon"], np.column_stack((data["uu1"], data["uu2"], lu)),
                             data["helicity"], imbalance))
            counts[period] = len(data)
        # endfor
        if not hydrogen or not np.any(mask):
            continue
        # endif
        curve = profile_bin(np.linspace(0, 1, args.grid_points),
                            tuple(np.concatenate(parts) for parts in zip(*hydrogen)),
                            events, states, dilution, bid)
        results[bid] = dict(hydrogen_counts=counts, rgc_count=int(mask.sum()), profile=curve)
        print(f"Profiled bin {bid}: {sum(p['valid'] for p in curve)}/{len(curve)} valid points", flush=True)
    # endfor
    if not results:
        raise RuntimeError("No requested bin contains both hydrogen and RGC events.")
    # endif
    output = args.output / "note"
    write_json(output / "joint_profile.json",
               dict(q2_range=args.q2_range, cuts=str(args.cuts), dilution=str(dilution_path),
                    run_info=str(args.run_info), **calibration_metadata(args.calibration),
                    rgc_inputs={p: str(path) for p, path in inputs.items()}, bins=results))
    fig, axes = plt.subplots(4, 6, figsize=(18, 9), sharex=True)
    for bid, ax in enumerate(axes.flat, 1):
        if bid not in results:
            ax.set_visible(False)
            continue
        # endif
        curve = results[bid]["profile"]
        ax.plot([p["u"] for p in curve], [p.get("delta_deviance", np.nan) for p in curve])
        ax.set_title(f"Bin {bid}")
    # endfor
    fig.supxlabel(r"$u=R/(1+R)$")
    fig.supylabel(r"$2\Delta\mathrm{NLL}$")
    fig.tight_layout()
    fig.savefig(output / "joint_profile.png", dpi=130)
    plt.close(fig)
    if not any(p["valid"] for result in results.values() for p in result["profile"]):
        raise RuntimeError("No profile point converged. See joint_profile.json.")
    # endif


if __name__ == "__main__":
    main()
