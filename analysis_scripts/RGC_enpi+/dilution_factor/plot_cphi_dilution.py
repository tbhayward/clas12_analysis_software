#!/usr/bin/env python3
"""Render the Fa22 CPHI workshop plots from an existing nominal dilution run.

Use the production CSV for Method 1, kinematic edges and the neutron window.
Use production metadata for the five corrected ROOT inputs, branch names,
relative charges and the carbon control window. Verify the ROOT selection
against the production counts CSV. No dilution fit or bootstrap is rerun.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
import numpy as np


PERIOD = "fa22"
BIN = 8
DEFAULT_RUN = Path(__file__).resolve().parent / "output/dilution_factor_determination"
TARGET_STYLES = {
    "NH3": (r"$\mathrm{NH}_3$", "#171717", "-", 2.2),
    "C": ("Carbon", "#0072B2", "--", 1.7),
    "CH2": (r"$\mathrm{CH}_2$", "#D55E00", "-", 1.7),
    "He": ("He bath", "#008568", "-.", 1.7),
    "ET": ("Empty target", "#84419A", ":", 2.0),
}
SERIES_STYLES = (
    ("#171717", "o", -0.039),
    ("#0072B2", "s", -0.013),
    ("#D55E00", "^", 0.013),
    ("#008568", "D", 0.039),
)


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def nominal_rows(production):
    rows = [
        row for row in read_csv(production / "tables/dilution_factors_all_methods.csv")
        if row["period"] == PERIOD and row["cut_variation"] == "nominal"
    ]
    rows.sort(key=lambda row: int(row["bin_number"]))
    if [int(row["bin_number"]) for row in rows] != list(range(1, 25)):
        raise ValueError("Expected one nominal Fa22 row for each of the 24 bins.")
    return rows


def xb_limits(row):
    return float(row["xB_min"]), float(row["xB_max"])


def tprime_limits(row):
    return float(row["minus_tprime_min_gev2"]), float(row["minus_tprime_max_gev2"])


def figure(ylabel, xlabel, subtitle):
    fig, ax = plt.subplots(figsize=(9.6, 5.6))
    fig.subplots_adjust(left=0.12, right=0.975, bottom=0.19, top=0.885)
    fig.text(0.12, 0.925, r"CLAS12  $ep\to e'n\pi^+$   |   Fall 2022", fontsize=19)
    fig.text(0.975, 0.925, subtitle, ha="right", fontsize=16)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.tick_params(which="major", length=6)
    ax.tick_params(which="minor", length=3)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.text(
        0.50, 0.48, "PRELIMINARY", transform=ax.transAxes, ha="center", va="center",
        rotation=19, fontsize=52, color="#a31528", fontweight="bold", alpha=0.13,
        zorder=1.5,
    )
    return fig, ax


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Wrote {path}")


def plot_dilution(rows, path):
    fig, ax = figure(r"Dilution factor $D_f$", r"$-t'$ (GeV$^2$)", "Five-target method")
    groups = sorted({xb_limits(row) for row in rows})
    intervals = sorted({tprime_limits(row) for row in rows})
    if len(groups) != 4 or len(intervals) != 6:
        raise ValueError("Expected four xB and six common -t' intervals.")
    lower, upper = [], []
    scale = np.array([float(row["recommended_dilution_model_scale_percent"]) for row in rows])
    if not np.isfinite(scale).all() or not np.allclose(scale, scale[0]):
        raise ValueError("Expected one common finite dilution scale uncertainty.")

    for (xlo, xhi), (color, marker, offset) in zip(groups, SERIES_STYLES):
        group = sorted(
            (row for row in rows if xb_limits(row) == (xlo, xhi)),
            key=tprime_limits,
        )
        if [tprime_limits(row) for row in group] != intervals:
            raise ValueError(f"Incomplete -t' intervals in xB [{xlo}, {xhi}).")
        centers = np.mean(intervals, axis=1)
        values = np.array([float(row["recommended_value"]) for row in group])
        stat = np.array([float(row["recommended_stat_uncertainty"]) for row in group])
        if not np.all(np.isfinite(values) & np.isfinite(stat) & (stat >= 0)):
            raise ValueError(f"Invalid dilution value or statistical error in xB [{xlo}, {xhi}).")
        lower.extend(values - stat)
        upper.extend(values + stat)
        ax.errorbar(
            centers + offset, values, yerr=stat, fmt=marker, color=color,
            ms=7, elinewidth=1.35, capsize=3, capthick=1.2, zorder=3,
            label=r"$%.2f\leq x_B<%.2f$" % (xlo, xhi),
        )

    ax.set_xticks(np.mean(intervals, axis=1), [f"{np.mean(pair):.2f}" for pair in intervals])
    ax.set_xlim(intervals[0][0], intervals[-1][1])
    data_span = max(max(upper) - min(lower), 0.05)
    ax.set_ylim(min(lower) - 0.12 * data_span, max(upper) + 0.52 * data_span)
    ax.yaxis.set_major_locator(MultipleLocator(0.04))
    ax.legend(loc="upper center", ncols=4, frameon=False, columnspacing=1.2,
              handletextpad=0.35, fontsize=15)
    fig.text(
        0.12, 0.042,
        f"Statistical bars   |   {scale[0]:g}% correlated scale uncertainty   |   "
        r"Markers offset about the $-t'$ bin centers",
        fontsize=13,
    )
    save(fig, path)


def histogram(source, tree_name, branches, edges, row, control, signal):
    import uproot

    xlo, xhi = xb_limits(row)
    tlo, thi = tprime_limits(row)
    x_branch, t_branch, mass_branch = (branches[key] for key in ("xB", "tprime", "Mx2"))
    counts = np.zeros(edges.size - 1, dtype=np.int64)
    checks = {"total_kinematic_count": 0, "count_control": 0, "count_nominal": 0}
    with uproot.open(source) as root:
        for batch in root[tree_name].iterate(
            [x_branch, t_branch, mass_branch], step_size="64 MB", library="np",
        ):
            # Match production precision before comparing to bin boundaries.
            x = np.asarray(batch[x_branch], dtype=np.float64)
            t = -np.asarray(batch[t_branch], dtype=np.float64)
            mx2 = np.asarray(batch[mass_branch], dtype=np.float64)
            mask = (x >= xlo) & (x < xhi) & (t >= tlo) & (t < thi) & np.isfinite(mx2)
            values = mx2[mask]
            counts += np.histogram(values, edges)[0]
            checks["total_kinematic_count"] += values.size
            checks["count_control"] += np.count_nonzero(
                (values >= control[0]) & (values < control[1])
            )
            checks["count_nominal"] += np.count_nonzero(
                (values >= signal[0]) & (values < signal[1])
            )
    return counts, checks


def plot_missing_mass(production, row, path, root_dir):
    config = json.loads((production / "metadata/configuration.json").read_text())
    fractions = config["charge_fractions"][PERIOD]
    sources = config["root_inputs"][PERIOD]
    control = config["control_region_gev2"]
    signal = float(row["mx2_min_gev2"]), float(row["mx2_max_gev2"])
    count_rows = {
        r["target"]: r for r in read_csv(production / "tables/target_counts_all_selections.csv")
        if r["period"] == PERIOD and int(r["bin_number"]) == BIN
    }

    # Q_target / Q_total is the same relative charge used by Method 1.
    edges = np.linspace(-0.4, 2.0, 97)
    spectra = {}
    for target in TARGET_STYLES:
        record = sources[target]
        source = Path(record["path"])
        if root_dir is not None:
            source = root_dir / source.name
        if not source.is_file():
            raise FileNotFoundError(f"Fa22 {target} ROOT input: {source}")
        counts, checks = histogram(source, config["tree_name"], record["branches"],
                                   edges, row, control, signal)
        for field, observed in checks.items():
            expected = int(count_rows[target][field])
            if observed != expected:
                raise ValueError(
                    f"Bin {BIN}, {target}: ROOT {field}={observed}, production={expected}."
                )
        fraction = float(fractions[target])
        if not np.isfinite(fraction) or fraction <= 0:
            raise ValueError(f"Invalid production charge fraction for Fa22 {target}.")
        spectra[target] = counts / fraction / 1000.0

    fig, ax = figure(
        r"Charge-normalized yield ($10^3$ / bin)",
        r"Missing mass squared $M_X^2(e'\pi^+)$ (GeV$^2$)",
        f"Kinematic bin {BIN}",
    )
    ax.axvspan(*control, color="#0072B2", alpha=0.085, lw=0)
    ax.axvspan(*signal, color="#D55E00", alpha=0.105, lw=0)
    for target, (label, color, linestyle, width) in TARGET_STYLES.items():
        ax.stairs(spectra[target], edges, label=label, color=color, linestyle=linestyle,
                  linewidth=width, zorder=3 if target == "NH3" else 4)
    for window, label, color in (
        (control, "Carbon control", "#005888"),
        (signal, "Neutron window", "#a3420b"),
    ):
        ax.text(np.mean(window), 0.80, label, transform=ax.get_xaxis_transform(),
                ha="center", va="center", color=color, fontsize=14)
    ax.set_xlim(edges[0], edges[-1])
    ax.set_ylim(0, 1.42 * max(np.max(spectrum) for spectrum in spectra.values()))
    ax.xaxis.set_major_locator(MultipleLocator(0.4))
    ax.legend(loc="upper center", ncols=5, frameon=False, columnspacing=1.35,
              handletextpad=0.45, fontsize=15)
    fig.text(
        0.12, 0.042,
        (r"$%.2f\leq x_B<%.2f$,  $%.2f\leq -t'<%.2f$ GeV$^2$"
         % (*xb_limits(row), *tprime_limits(row)))
        + r"   |   0.025 GeV$^2$ bins   |   Normalized by $Q_{\mathrm{target}}/Q_{\mathrm{total}}$",
        fontsize=13,
    )
    save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=DEFAULT_RUN,
                        help="Existing nominal dilution output root containing production/.")
    parser.add_argument("--output-dir", type=Path, help="Default: RUN_DIR/analysis/plots/cphi2026.")
    parser.add_argument("--root-dir", type=Path,
                        help="Relocated ROOT directory with the original filenames.")
    parser.add_argument("--plot", choices=("both", "dilution", "missing-mass"), default="both")
    args = parser.parse_args()

    plt.rcParams.update({
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 16,
        "axes.labelsize": 22,
        "axes.linewidth": 1.0,
        "xtick.labelsize": 16,
        "ytick.labelsize": 16,
    })
    production = args.run_dir / "production"
    output = args.output_dir or args.run_dir / "analysis/plots/cphi2026"
    try:
        rows = nominal_rows(production)
        if args.plot in ("both", "dilution"):
            plot_dilution(rows, output / "fa22_dilution_vs_tprime.png")
        if args.plot in ("both", "missing-mass"):
            plot_missing_mass(production, rows[BIN - 1], output / "fa22_missing_mass_bin08.png",
                              args.root_dir)
    except (OSError, ImportError, KeyError, ValueError) as error:
        parser.exit(1, f"Could not render Fa22 plots: {error}\n")


if __name__ == "__main__":
    main()
