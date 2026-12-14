#!/usr/bin/env python3
"""Fa22 exclusivity examples using the nominal channel-selection fits, without refitting.

Also render the nominal window for all 24 bins. Each example panel sums to unity over displayed NH3 bins. All components use that
same divisor. Kinematic means use NH3 events within the nominal neutron cut.
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
import numpy as np
import pandas as pd
import uproot

HERE = Path(__file__).resolve().parent
CHANNEL = HERE.parent / "channel_selection"
sys.path.insert(0, str(CHANNEL))
import channel_selection_mx2_fits as fits

BINS = (8, 19)
DEFAULT_INPUT = CHANNEL / "output/channel_selection_mx2_fit_stability/nominal"
DEFAULT_OUTPUT = HERE / "output/dilution_factor_determination/analysis/plots/cphi2026"


def inputs(folder):
    meta = json.loads((folder / "tables/mx2_peak_fit_results_v27.json").read_text())
    carbon = json.loads((folder / "carbon_phase1/tables/carbon_phase1_diagnostics_v27.json").read_text())
    config = carbon["nominal_period_wide"]["configuration"]
    nh3 = meta["loading_metadata"]["fa22:after"]["dataset"]
    c = config["carbon_loading_metadata"]["fa22:after"]["dataset"]
    hist = meta["histogram"]
    # The carbon fit builds edges from the NH3 job, which can be rebinned.
    job = next(iter(meta["periods"]["fa22"]["after"]["bins"].values()))
    low, high = hist["minimum_gev2"], hist["maximum_gev2"]
    nbins = round((high - low) / job["histogram_bin_width_gev2"])
    edges = np.linspace(low, high, nbins + 1)
    path = folder / "carbon_template_fits/tables/carbon_template_fit_results_v27.json"
    records = {}
    for joint in json.loads(path.read_text())["results"]:
        for r in joint["period_records"]:
            i = r["bin_number"]
            if i in BINS and r["stage"] == "after" and r["period"] == "fa22":
                if i in records or not r["success"]:
                    raise ValueError(f"Duplicate or unsuccessful fit for bin {i}")
                records[i] = r
    if set(records) != set(BINS):
        raise ValueError(f"Missing corrected Fa22 fit in {path}")
    return nh3, c, edges, meta["binning"], records


def spectra(dataset, edges, bins, records, root_dir, ammonia):
    path = Path(dataset["file_path"])
    if root_dir:
        path = root_dir / path.name
    counts = {i: np.zeros(len(edges) - 1) for i in BINS}
    sums = {i: np.zeros(4) for i in BINS}
    names = [dataset[k] for k in ("x_branch", "tprime_branch", "mx2_branch")]
    with uproot.open(path) as source:
        tree = source[dataset["tree_name"]]
        if ammonia:
            for aliases in (("Q2", "q2"), ("t", "T", "mandelstam_t")):
                name = next((a for a in aliases if a in tree), None)
                if not name:
                    raise KeyError(f"Missing {aliases[0]} branch in {path}")
                names.append(name)
        for chunk in tree.iterate(names, library="np", step_size="64 MB"):
            x, tp, mass = [np.asarray(chunk[k], float) for k in names[:3]]
            for i, r in records.items():
                lo, hi = bins["xB"][r["x_index"]]
                a, b = bins["minus_tprime_gev2"][r["t_index"]]
                mask = (lo <= x) & (x < hi) & (a <= -tp) & (-tp < b)
                counts[i] += np.histogram(mass[mask], bins=edges)[0]
                if ammonia:
                    q2, t = (np.asarray(chunk[k], float) for k in names[3:])
                    # Same nominal boundaries as build_final_carbon_cut_table.
                    peak = np.abs(mass - r["shared_mean_gev2"]) <= 2 * r["sigma_gev2"]
                    sel = mask & peak & np.isfinite(q2) & np.isfinite(t)
                    sums[i] += [sel.sum(), q2[sel].sum(), x[sel].sum(), -t[sel].sum()]
    return counts, sums


def panel(ax, edges, n, c, sums, r):
    centers = (edges[:-1] + edges[1:]) / 2
    show = (centers >= 0.50) & (centers <= 1.25)
    norm = n[show].sum()
    if not norm or not sums[0] or not c[show].sum():
        raise ValueError(f"Empty distribution or neutron selection in bin {r['bin_number']}")
    q2, xb, mt = sums[1:] / sums[0]
    ax.set_title(rf"$\langle Q^2\rangle={q2:.2f}\,\mathrm{{GeV}}^2,\quad"
                 rf"\langle x_B\rangle={xb:.2f},\quad"
                 rf"\langle -t\rangle={mt:.2f}\,\mathrm{{GeV}}^2$", pad=12, fontsize=16)
    mu, width = r["shared_mean_gev2"], r["sigma_gev2"]
    alpha = r["alpha_fit"]
    # Reproduce the original fit variance and display-only template smoothing.
    err = np.sqrt(np.maximum(n + alpha**2 * c, 1))
    left, right = edges[:-1][show][0], edges[1:][show][-1]
    x = np.linspace(left, right, 800)
    signal = fits.gaussian_signal_from_yield(x, r["signal_yield"], mu, width, edges[1]-edges[0])
    residual = fits.carbon_residual_background(x, r["residual_coefficients"], r["residual_threshold_gev2"])
    total = np.interp(x, centers, fits.smooth_template_for_display(alpha*c)) + signal + residual
    data = ax.errorbar(centers[show], n[show]/norm, yerr=err[show]/norm, fmt="o",
                       color="#182433", ms=4.5, lw=1, zorder=5, label=r"$\mathrm{NH}_3$")
    carbon, = ax.step(centers, alpha*c/norm, where="mid", color="#D55E00", lw=1.8, label="Scaled carbon")
    peak, = ax.plot(x, signal/norm, color="#008568", lw=2.2, label="Neutron peak")
    bg, = ax.plot(x, residual/norm, "--", color="#B4354D", lw=1.7, label="Residual background")
    model, = ax.plot(x, total/norm, color="#784399", lw=2.3, label="Total fit")
    band = ax.axvspan(mu-2*width, mu+2*width, color="#0072B2", alpha=.13, lw=0,
                      label="Neutron selection", zorder=0)
    ax.axvline(fits.NEUTRON_MASS2_GEV2, color="#454545", lw=.9, ls="--", zorder=1)
    ax.set_xlim(left, right)
    ax.set_ylim(0, 0.12)
    ax.xaxis.set_major_locator(MultipleLocator(.1))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.tick_params(which="major", length=6)
    ax.set_xlabel(r"$M_X^2(e^\prime\pi^+)\ (\mathrm{GeV}^2)$", fontsize=19)
    return [data, carbon, peak, bg, model, band]


def plot_selection(folder, output):
    table = folder / "final_carbon_assisted_cuts/tables/final_carbon_assisted_mx2_cuts.csv"
    cuts = pd.read_csv(table).sort_values("bin_number")
    bins = cuts["bin_number"].to_numpy()
    if not np.array_equal(bins, np.arange(1, 25)):
        raise ValueError(f"Expected one cut per bin from 1 to 24 in {table}")
    low = cuts["nominal_fa22_min_gev2"].to_numpy(float)
    high = cuts["nominal_fa22_max_gev2"].to_numpy(float)
    mean = cuts["shared_mean_gev2"].to_numpy(float)
    error = cuts["shared_mean_error_gev2"].to_numpy(float)

    fig, ax = plt.subplots(figsize=(14, 4.8))
    fig.subplots_adjust(left=.075, right=.98, bottom=.19, top=.85)
    ax.fill_between(bins, low, high, color="#0072B2", alpha=.15, lw=0,
                    label="Nominal selection")
    ax.axhline(fits.NEUTRON_MASS2_GEV2, color="#454545", lw=1, ls="--", label=r"$m_n^2$")
    ax.errorbar(bins, mean, yerr=error, fmt="o-", color="#006198", lw=1.5,
                ms=5, capsize=3, label="Fitted peak", clip_on=False, zorder=4)
    ax.set_xticks(bins)
    ax.set_xlim(1, 24)
    ax.set_ylim(.6, 1.1)
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.set_title("Exclusivity selection by bin", fontsize=23, pad=12)
    ax.set_xlabel("Kinematic bin", fontsize=18)
    ax.set_ylabel(r"$M_X^2\ (\mathrm{GeV}^2)$", fontsize=19)
    ax.text(.5, .5, "PRELIMINARY", transform=ax.transAxes, ha="center", va="center",
            fontsize=78, weight="bold", rotation=12, color=".4", alpha=.16, zorder=.5)
    ax.legend(loc="lower center", ncol=3, frameon=False)
    path = output / "fa22_exclusivity_by_bin.png"
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Wrote {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-dir", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--root-dir", type=Path, help="Override the recorded ROOT directory")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    nh3, carbon, edges, bins, records = inputs(args.fit_dir)
    n, sums = spectra(nh3, edges, bins, records, args.root_dir, True)
    c, _ = spectra(carbon, edges, bins, records, args.root_dir, False)
    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 15})
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(14, 6))
    fig.subplots_adjust(left=.077, right=.985, bottom=.16, top=.79, wspace=0)
    for ax, i in zip(axes, BINS):
        handles = panel(ax, edges, n[i], c[i], sums[i], records[i])
    axes[0].set_ylabel("Normalized counts", fontsize=18)
    fig.text(.531, .475, "PRELIMINARY", ha="center", va="center", rotation=14,
             fontsize=88, weight="bold", color=".4", alpha=.16)
    fig.legend(handles=handles, loc="upper center", ncol=6, frameon=False,
               columnspacing=1.2, handletextpad=.45, fontsize=15)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    path = args.output_dir / "fa22_exclusivity_bins08_19.png"
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Wrote {path}")
    plot_selection(args.fit_dir, args.output_dir)


if __name__ == "__main__":
    main()
