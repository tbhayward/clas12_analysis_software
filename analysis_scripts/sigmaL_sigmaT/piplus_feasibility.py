#!/usr/bin/env python3
"""Hydrogen π+ inventory, missing-neutron selection and conditional LU profile."""
import argparse
import csv
import json
import os
from pathlib import Path
from collections import Counter

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
# endfor

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from channel_selection import MP, deviance, kallen, peak_model, write_json, plt

INPUT = Path("/volatile/clas12/thayward/pi+_sigmaL_sigmaT")
PERIODS = {
    "rga_fa18_inb_10604": 3801289,
    "rga_fa18_out_10604": 14950814,
    "rga_sp18_inb_10594": 5071147,
    "rga_sp18_out_10594": 3608076,
    "rga_sp19_inb_10200": 5793240,
    "rgk_sp24_out_6395": 129596,
    "rgk_sp24_out_8477": 4001918,
}
MN, MPI = 0.9395654133, 0.13957039
XB_FINE = [.10, .15, .20, .25, .35, .45, .60]
Q2_EDGES = [1, 1.5, 2, 2.5, 3, 4]
# Same order, boundaries and one-based IDs as RGC production bin_indices.
XB_NOTE = [.10, .25, .35, .45, .60]
TP_NOTE = [.05, .25, .45, .65, .85, 1.05, 1.25]
MASS_EDGES = np.linspace(.45, 1.35, 91)
ALIASES = {
    "runnum": ("runnum", "run", "run_number", "RunNumber"),
    "helicity": ("helicity", "hel", "beam_helicity"),
    "xB": ("xB", "x", "xb", "x_b"),
    "minus_tprime": ("tprime", "t_prime", "tp", "tPrime"),
    "t": ("t", "T", "mandelstam_t"),
    "tmin": ("tmin", "t_min"),
    "Mx2": ("Mx2", "mx2", "Mx2_epi", "Mx2_epip", "missing_mass_squared", "missing_mass2"),
    "phi": ("phi", "phi1", "phi_h", "trento_phi"),
    "W": ("W", "w", "invariant_mass_W"),
    "Q2": ("Q2", "q2"),
    "y": ("y", "inelasticity"),
    "DepA": ("DepA", "depA"),
    "DepB": ("DepB", "depB"),
    "DepV": ("DepV", "depV"),
    "DepW": ("DepW", "depW"),
    "fiducial_status": ("fiducial_status",),
    "detector": ("detector", "detector1"),
}
DTYPE = np.dtype([("runnum", "i8"), ("helicity", "i1"), ("bin", "i2"),
                  ("stratum", "i1")] + [(key, "f8") for key in
                  ("xB", "Q2", "minus_tprime", "Mx2", "phi", "epsilon", "lu", "uu1", "uu2")])
NBINS = {"note": 24, "q2": 30}


def exact_tmin(q2, w):
    s = w**2
    eg = (s - MP**2 - q2) / (2 * w)
    epi = (s + MPI**2 - MN**2) / (2 * w)
    return (-q2 + MPI**2 - 2 * eg * epi
            + np.sqrt(np.maximum(kallen(s, -q2, MP**2), 0)
                      * np.maximum(kallen(s, MPI**2, MN**2), 0)) / (2 * s))


def bin_numbers(xb, second, x_edges, second_edges):
    ix = np.searchsorted(x_edges, xb, side="right") - 1
    iy = np.searchsorted(second_edges, second, side="right") - 1
    ny = len(second_edges) - 1
    valid = (ix >= 0) & (ix < len(x_edges) - 1) & (iy >= 0) & (iy < ny)
    return np.where(valid, ix * ny + iy + 1, 0)


def mesonic_t(q2, w, mx2, pion_p):
    """(q - pion)^2 for a stationary proton, using the measured recoil mass.

    Mx2 = (P + q - pion)^2 and W^2 = (P + q)^2 imply
    t = Mx2 - W^2 - Q^2 + 2 MP E_pi, also for off-peak events.
    """
    return mx2 - w**2 - q2 + 2*MP*np.hypot(pion_p, MPI)


def selection_rows(a, mode, phi_units):
    with np.errstate(divide="ignore", invalid="ignore"):
        epsilon = a["DepB"] / a["DepA"]
        phi = np.deg2rad(a["phi"]) if phi_units == "degrees" else a["phi"]
        uu1 = a["DepV"] / a["DepA"] * np.cos(phi)
        uu2 = epsilon * np.cos(2 * phi)
        lu = a["DepW"] / a["DepA"] * np.sin(phi)
        if "pion_p" in a:
            t = mesonic_t(a["Q2"], a["W"], a["Mx2"], a["pion_p"])
            tp = exact_tmin(a["Q2"], a["W"]) - t
        elif a["minus_tprime"] is not None:
            tp = -a["minus_tprime"]
        elif mode == "note":
            tp = a["tmin"] - a["t"]
        else:
            tp = exact_tmin(a["Q2"], a["W"]) - a["t"]
        # endif
    # endwith
    if mode == "note":
        bins = bin_numbers(a["xB"], tp, XB_NOTE, TP_NOTE)
        strata = np.zeros(len(tp), dtype=int)
    else:
        bins = bin_numbers(a["xB"], a["Q2"], XB_FINE, Q2_EDGES)
        strata = np.searchsorted([.25, .65], tp, side="right")
    # endif

    good = ((a["fiducial_status"] == 111) & (a["detector"] == 1)
            & np.isin(a["helicity"], [-1, 1]) & (a["Q2"] >= 1)
            & (a["W"] > 2) & (a["y"] > 0) & (a["y"] <= .8)
            & (a["DepA"] > 0) & (epsilon > 0) & (epsilon <= 1) & (bins > 0))
    values = dict(a, bin=bins, stratum=strata, minus_tprime=tp, phi=phi,
                  epsilon=epsilon, lu=lu, uu1=uu1, uu2=uu2)
    for key in DTYPE.names:
        good &= np.isfinite(values[key])
    # endfor
    rows = np.empty(good.sum(), dtype=DTYPE)
    for key in DTYPE.names:
        rows[key] = values[key][good]
    # endfor
    return rows


def fit_mass(counts):
    n = int(counts.sum())
    if n < 100:
        return {"entries": n, "status": "low statistics"}
    # endif
    bounds = ([0, .75, .012, 0, -.99], [10*n, 1.02, .15, 10*n, .99])

    def residual(params):
        return deviance(counts, sum(peak_model(MASS_EDGES, params, "neutron")))

    fits = [least_squares(residual, [n*.6, MN**2, width, n*.4, 0],
                         bounds=bounds, max_nfev=1000) for width in (.025, .06, .11)]
    best = min((fit for fit in fits if fit.success), key=lambda fit: fit.cost, default=None)
    if best is None:
        return {"entries": n, "status": "fit failed"}
    # endif
    signal, mean, width, _, _ = best.x
    low, high = mean - 2*width, mean + 2*width
    usable = (signal > 20 and not np.any(best.active_mask[1:3])
              and MASS_EDGES[0] < low < high < MASS_EDGES[-1])
    return dict(entries=n, status="provisional" if usable else "unusable", mean=mean,
                width=width, window=[low, high], parameters=best.x.tolist(),
                deviance=2*best.cost)


def inspect_period(args, period):
    import uproot

    stem, energy = period.rsplit("_", 1)
    path = args.input_dir / f"{stem}_{energy}MeV_epi+.root"
    info = dict(path=str(path), energy_GeV=int(energy)/1000,
                handoff_text_lines=PERIODS[period],
                available_fraction="approximately 0.1" if period.startswith("rgk") else None)
    with uproot.open(path) as source:
        tree = source[args.tree]
        info["root_entries"] = tree.num_entries
        info["branches"] = tree.typenames()
        branches = {key: next((name for name in names if name in tree), None)
                    for key, names in ALIASES.items()}
        if period.startswith("rga_"):
            for key in ("minus_tprime", "t", "tmin"):
                branches.pop(key)
            branches["pion_p"] = next((name for name in ("p_p", "p1_p", "pi_p")
                                       if name in tree), None)
            info["t_definition"] = "mesonic_pi_plus_v1"
        info["mapped_branches"] = branches
        missing = set(key for key, name in branches.items() if name is None)
        if "pion_p" in branches:
            pass  # All mapped branches required. No stored t inputs.
        elif args.binning == "note" and branches["minus_tprime"] is not None:
            missing -= {"t", "tmin"}
        else:
            missing.discard("minus_tprime")
            if args.binning == "q2":
                missing.discard("tmin")
                branches["minus_tprime"] = None
            # endif
        # endif
        info["missing_for_selection"] = sorted(missing)
        runs, spin, detectors, fiducials = Counter(), Counter(), Counter(), Counter()
        directory = args.output / args.binning / period
        directory.mkdir(parents=True, exist_ok=True)
        if args.select:
            (directory / "selection.json").unlink(missing_ok=True)
        # endif
        if missing and args.select:
            write_json(directory / "inventory.json", info)
            raise ValueError(f"{path}: missing selection branches {sorted(missing)}")
        # endif
        keys = list(branches) if args.select else ["runnum", "helicity", "detector", "fiducial_status"]
        hist = np.zeros((NBINS[args.binning], len(MASS_EDGES)-1), dtype=int)
        preselected = Counter()
        phi_max = 0.0
        epsilon_residual_max = 0.0
        n_scanned = 0

        def chunks(selected_keys):
            names = sorted({branches[key] for key in selected_keys if branches[key] is not None})
            if names:
                for raw in tree.iterate(names, library="np", step_size="100 MB",
                                        entry_stop=args.max_entries):
                    yield {key: raw[branches[key]] if branches[key] else None
                           for key in selected_keys}
                # endfor
            # endif

        for a in chunks(keys):
            n_scanned += len(next(values for values in a.values() if values is not None))
            for field, counter in (("runnum", runs), ("helicity", spin),
                                   ("detector", detectors), ("fiducial_status", fiducials)):
                if a[field] is not None:
                    values, counts = np.unique(a[field], return_counts=True)
                    counter.update({str(v): int(n) for v, n in zip(values, counts)})
                # endif
            # endfor
            if args.select:
                finite_phi = a["phi"][np.isfinite(a["phi"])]
                if finite_phi.size:
                    phi_max = max(phi_max, float(np.max(np.abs(finite_phi))))
                # endif
                rows = selection_rows(a, args.binning, args.phi_units)
                if len(rows):
                    good = (a["Q2"] > 0) & (a["DepA"] > 0)
                    y = a["y"][good]
                    gamma_term = MP**2 * a["xB"][good]**2 * y**2 / a["Q2"][good]
                    eps_kinematic = (1-y-gamma_term) / (1-y+.5*y**2+gamma_term)
                    residual = np.abs(a["DepB"][good] / a["DepA"][good] - eps_kinematic)
                    finite = residual[np.isfinite(residual)]
                    if len(finite):
                        epsilon_residual_max = max(epsilon_residual_max, float(finite.max()))
                    # endif
                # endif
                for bid in np.unique(rows["bin"]):
                    masses = rows["Mx2"][rows["bin"] == bid]
                    hist[bid-1] += np.histogram(masses, MASS_EDGES)[0]
                    preselected[int(bid)] += len(masses)
                # endfor
            # endif
        # endfor
        info.update(scanned=n_scanned, runs=runs, helicities=spin,
                    detectors=detectors, fiducials=fiducials)
        if args.select:
            info.update(phi_units=args.phi_units, max_abs_phi=phi_max,
                        max_abs_epsilon_residual=epsilon_residual_max)
        # endif
        write_json(directory / "inventory.json", info)
        if not args.select:
            return
        # endif
        if phi_max > (360.01 if args.phi_units == "degrees" else 2*np.pi+.01):
            raise ValueError(f"{path}: phi reaches {phi_max:g}, incompatible with {args.phi_units}")
        # endif
        fits = {bid: fit_mass(counts) for bid, counts in enumerate(hist, 1)}
        lo = np.full(len(fits)+1, np.inf)
        hi = np.full(len(fits)+1, -np.inf)
        for bid, fit in fits.items():
            if fit["status"] == "provisional":
                lo[bid], hi[bid] = fit["window"]
            # endif
        # endfor
        parts = []
        selected_counts = np.zeros(len(fits)+1, dtype=int)
        for a in chunks(keys):
            rows = selection_rows(a, args.binning, args.phi_units)
            mass, bid = rows["Mx2"], rows["bin"]
            selected = rows[(mass >= lo[bid]) & (mass <= hi[bid])]
            if len(selected):
                selected_counts += np.bincount(selected["bin"], minlength=len(fits)+1)
                name = f"selected_{len(parts):05d}.npy"
                np.save(directory / name, selected)
                parts.append(name)
            # endif
        # endfor
        print(f"{period} selected by bin: {selected_counts[1:].tolist()}", flush=True)
        fig, axes = plt.subplots(5, 6, figsize=(18, 11), sharex=True)
        for bid, ax in enumerate(axes.flat, 1):
            if bid > len(fits):
                ax.set_visible(False)
                continue
            # endif
            fit = fits[bid]
            ax.stairs(hist[bid-1], MASS_EDGES, color="black")
            if "parameters" in fit:
                ax.stairs(sum(peak_model(MASS_EDGES, fit["parameters"], "neutron")),
                          MASS_EDGES, color="tab:orange")
            # endif
            if fit["status"] == "provisional":
                ax.axvspan(lo[bid], hi[bid], alpha=.15)
            # endif
            ax.set_title(f"Bin {bid} · {fit['status']}")
        # endfor
        fig.supxlabel(r"$M_X^2$ (GeV$^2$)")
        fig.supylabel("Events")
        fig.tight_layout()
        fig.savefig(directory / "missing_neutron.png", dpi=130)
        plt.close(fig)
        write_json(directory / "selection.json",
                   dict(source=info, binning=args.binning, phi_units=args.phi_units,
                        entry_limit=args.max_entries, preselected=preselected, fits=fits,
                        selected_chunks=parts, selected_counts=selected_counts[1:].tolist()))
        for old in directory.glob("selected_*.npy"):
            if old.stem.removeprefix("selected_").isdigit() and old.name not in parts:
                old.unlink()
            # endif
        # endfor
    # endwith


def default_beam_pol(period, runs):
    """Mirror getPol in processing_scripts/convert_txt_to_root.cpp for hydrogen."""
    if period.startswith("rgk"):
        return np.full(len(runs), .83)
    # endif
    return np.select(
        [runs <= 4325, (runs >= 5032) & (runs < 5333),
         (runs >= 5333) & (runs <= 5666), (runs >= 6616) & (runs <= 6783)],
        [.8882, .8592, .8922, .8453], default=.83)


def calibration_metadata(path):
    if path is not None:
        return dict(calibration=str(path.resolve()), hydrogen_exposure="CSV")
    # endif
    return dict(calibration=None, hydrogen_exposure="50/50 per run",
                hydrogen_beam_pol="converter getPol run ranges, provisional 0.83 for RGK and unmatched runs")


def calibration(path):
    """Charges must match the helicity sign stored in the selected ROOT tree."""
    if path is None:
        return None
    # endif
    records = {}
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            key = row["period"], int(row["runnum"])
            values = tuple(float(row[col]) for col in ("pb", "charge_plus", "charge_minus"))
            pb, plus, minus = values
            if key in records or not np.all(np.isfinite(values)) or not (
                0 < pb <= 1 and plus > 0 and minus > 0
            ):
                raise ValueError(f"Invalid or duplicate run calibration for {key}")
            # endif
            records[key] = values
        # endfor
    # endwith
    return records


def fit_lu(denominator, lu, helicity, charge_asymmetry):
    """Optimize one reference LU coefficient with both helicities in support."""
    active = lu != 0
    if not np.any(active):
        return 0.0, 0.0
    # endif
    z = lu / denominator
    limit = np.min(1 / np.abs(z[active])) * (1 - 1e-9)

    def delta_nll(coefficient):
        azimuth = z * coefficient
        return float(np.sum(np.log1p(charge_asymmetry * azimuth)
                            - np.log1p(helicity * azimuth)))

    grid = np.linspace(-limit, limit, 17)
    values = [delta_nll(u) for u in grid]
    candidates = list(zip(values, grid))
    for i in range(1, len(grid) - 1):
        if values[i] < max(values[i-1], values[i+1]) and values[i] <= min(values[i-1], values[i+1]):
            fit = minimize_scalar(delta_nll, bounds=(grid[i-1], grid[i+1]),
                                  method="bounded", options={"xatol": 1e-9})
            if fit.success:
                candidates.append((float(fit.fun), float(fit.x)))
            # endif
        # endif
    # endfor
    return min(candidates)


def exposure(rows, period, records):
    if records is None:
        pb = default_beam_pol(period, rows["runnum"])
        return rows["lu"] * pb, np.zeros(len(rows))
    # endif
    runs, inverse = np.unique(rows["runnum"], return_inverse=True)
    missing = [int(run) for run in runs if (period, int(run)) not in records]
    if missing:
        raise ValueError(f"{period}: missing calibration for runs {missing}")
    # endif
    pb, plus, minus = np.asarray([records[period, int(run)] for run in runs]).T
    return (rows["lu"] * pb[inverse],
            ((plus - minus) / (plus + minus))[inverse])


def run_profile(args):
    records = calibration(args.profile)
    samples = {}
    for period in args.period or PERIODS:
        directory = args.output / args.binning / period
        meta = json.loads((directory / "selection.json").read_text())
        if meta["entry_limit"] is not None:
            raise ValueError(f"{period}: rerun selection without --max-entries before profiling")
        # endif
        samples[period] = [np.load(directory / name, mmap_mode="r")
                           for name in meta["selected_chunks"]]
    # endfor
    results = {}
    grid = np.linspace(0, 1, 101)
    for bid in range(1, NBINS[args.binning]+1):
        groups = {}
        populations = {}
        for period, chunks in samples.items():
            if not chunks:
                continue
            # endif
            rows = np.concatenate([chunk[chunk["bin"] == bid] for chunk in chunks])
            if not len(rows):
                continue
            # endif
            lu, imbalance = exposure(rows, period, records)
            eps = rows["epsilon"]
            effective_eps = eps if args.epsilon_mode == "event" else np.full(len(rows), eps.mean())
            populations[period] = dict(entries=len(rows), positive=int(np.sum(rows["helicity"] == 1)),
                                       epsilon_quantiles=np.quantile(eps, [0, .1, .5, .9, 1]).tolist(),
                                       mean_Q2=float(rows["Q2"].mean()), mean_xB=float(rows["xB"].mean()),
                                       mean_minus_tprime=float(rows["minus_tprime"].mean()),
                                       nominal_BSA=fit_lu(np.ones(len(rows)), lu, rows["helicity"], imbalance)[1])
            for j in np.unique(rows["stratum"]):
                mask = rows["stratum"] == j
                groups.setdefault(int(j), []).append(
                    (effective_eps[mask], lu[mask], rows["helicity"][mask], imbalance[mask])
                )
            # endfor
        # endfor
        if not groups:
            continue
        # endif
        designs = {j: tuple(np.concatenate(columns) for columns in zip(*parts))
                   for j, parts in groups.items()}
        curve = []
        for u in grid:
            fits = {j: fit_lu(1-u+u*eps, lu, h, imbalance)
                    for j, (eps, lu, h, imbalance) in designs.items()}
            curve.append(dict(u=float(u), nll=sum(val for val, _ in fits.values()),
                              coefficients={j: coeff for j, (_, coeff) in fits.items()}))
        # endfor
        minimum = min(point["nll"] for point in curve)
        for point in curve:
            point["delta_deviance"] = 2 * (point["nll"] - minimum)
        # endfor
        results[bid] = dict(periods=populations, profile=curve)
        print(f"Profiled bin {bid}/{NBINS[args.binning]}", flush=True)
    # endfor
    if not results:
        raise ValueError("No selected events in the requested periods")
    # endif
    stem = args.output / args.binning / f"lu_profile_{args.epsilon_mode}"
    fig, axes = plt.subplots(5, 6, figsize=(18, 11), sharex=True)
    for bid, ax in enumerate(axes.flat, 1):
        if bid not in results:
            ax.set_visible(False)
            continue
        # endif
        curve = results[bid]["profile"]
        ax.plot(grid, [point["delta_deviance"] for point in curve])
        ax.set_title(f"Bin {bid}")
    # endfor
    fig.suptitle(f"Hydrogen feasibility · UU fixed to zero · {args.epsilon_mode} ε")
    fig.supxlabel(r"$u=R/(1+R)$")
    fig.supylabel(r"$2\Delta\mathrm{NLL}$")
    fig.tight_layout()
    fig.savefig(stem.with_suffix(".png"), dpi=130)
    plt.close(fig)
    write_json(stem.with_suffix(".json"),
               dict(**calibration_metadata(args.profile), binning=args.binning,
                    periods=list(samples),
                    model="hydrogen only, UU fixed to zero, conditional on run, provisional mass windows",
                    epsilon_mode=args.epsilon_mode, bins=results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=INPUT)
    parser.add_argument("--output", type=Path, default=Path("output/piplus_feasibility"))
    parser.add_argument("--tree", default="PhysicsEvents")
    parser.add_argument("--period", action="append", choices=PERIODS)
    parser.add_argument("--binning", choices=NBINS, default="note")
    parser.add_argument("--select", action="store_true")
    parser.add_argument("--phi-units", choices=("radians", "degrees"), default="radians")
    parser.add_argument("--max-entries", type=int)
    parser.add_argument("--profile", nargs="?", type=Path, default=False, const=None,
                        metavar="OPTIONAL_CSV", help="Profile with equal helicity exposure by default")
    parser.add_argument("--epsilon-mode", choices=("event", "period"), default="event")
    args = parser.parse_args()
    if args.profile is not False:
        if args.select:
            parser.error("run selection and profiling separately")
        # endif
        run_profile(args)
        return
    # endif
    if args.max_entries is not None and args.max_entries < 1:
        parser.error("--max-entries must be positive")
    # endif
    errors = []
    for period in args.period or PERIODS:
        try:
            inspect_period(args, period)
        except (OSError, ValueError, KeyError) as exc:
            errors.append(f"{period}: {exc}")
        # endtry
    # endfor
    if errors:
        parser.exit(1, "\n".join(errors) + "\n")
    # endif


if __name__ == "__main__":
    main()
