#!/usr/bin/env python3
"""Plot neutron-reference missing masses from the nominal selected ROOT files."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import uproot

from run_final_release import PERIODS, TP_GROUPS
from kinematics import ME, MN, MP, MPI, TP, XB, mass2, track
from release_studies import study_dir
from selection import load_selected_inputs


PARTICLES = (('e', ME), ('p1', MP), ('p2', MPI))
BRANCHES = ['analysis_bin', 'beam_energy'] + [
    f'{name}_{component}' for name, _ in PARTICLES for component in ('p', 'theta', 'phi')
]
SPECTRA = (
    ('ep_pim', r"e'p'\pi^-", np.linspace(-1, 1, 101)),
    ('ep', r"e'p'", np.linspace(-1, 3, 101)),
    ('e_pim', r"e'\pi^-", np.linspace(-1, 5, 121)),
)
DISPLAY_LIMITS = {
    'ep_pim': (-0.3, 0.1),
    'e_pim': (0, 3),
}
RESONANCE_REFERENCES = {
    'ep': (0.77526, r'$m_{\rho^0}^2$'),
    'e_pim': (1.232, r'$m_{\Delta^{++}}^2$'),
}


def collect(registry, periods):
    counts = [np.zeros((24, len(edges) - 1), dtype=np.int64) for _, _, edges in SPECTRA]
    totals = np.zeros(24, dtype=np.int64)
    for name in periods:
        with uproot.open(registry['files'][name]['path']) as root:
            for arrays in root[registry['tree']].iterate(BRANCHES, library='np', step_size='32 MB'):
                bins = arrays['analysis_bin'].astype(int) - 1
                if np.any((bins < 0) | (bins >= 24)):
                    raise ValueError(f'{name}: selected row outside the 24 fine bins')
                electron, proton, pion = (track(arrays, key, mass) for key, mass in PARTICLES)
                recoil = -electron
                beam = arrays['beam_energy']
                recoil[:, 0] += beam + MN
                recoil[:, 3] += np.sqrt(beam**2 - ME**2)
                totals += np.bincount(bins, minlength=24)
                for hist, (_, _, edges), missing in zip(
                    counts, SPECTRA, (recoil - proton - pion, recoil - proton, recoil - pion)
                ):
                    values = mass2(missing)
                    if not np.isfinite(values).all():
                        raise ValueError(f'{name}: nonfinite missing mass squared')
                    index = np.searchsorted(edges, values, side='right') - 1
                    index[values == edges[-1]] = len(edges) - 2
                    inside = (index >= 0) & (index < hist.shape[1])
                    flat = bins[inside] * hist.shape[1] + index[inside]
                    hist += np.bincount(flat, minlength=hist.size).reshape(hist.shape)
    expected = sum(registry['files'][name]['selected_rows'] for name in periods)
    if totals.sum() != expected:
        raise ValueError(f'Scanned {totals.sum()} selected rows, expected {expected}')
    return counts, totals


def plot(out, sample, groups, counts, totals):
    totals = totals.reshape(4, 6)
    for (key, particles, edges), hist in zip(SPECTRA, counts):
        fig, panels = plt.subplots(2, 2, figsize=(10.5, 7.0), sharex=True)
        hist = hist.reshape(4, 6, -1)
        limits = DISPLAY_LIMITS.get(key, (edges[0], edges[-1]))
        colors = plt.get_cmap('tab10').colors
        for xi, ax in enumerate(panels.flat):
            for columns, color in zip(groups, colors):
                n = totals[xi, list(columns)].sum()
                if n == 0:
                    continue
                spectrum = hist[xi, list(columns)].sum(axis=0)
                lo, hi = TP[columns[0]], TP[columns[-1] + 1]
                ax.stairs(spectrum / n, edges, color=color, label=f'{lo:.2f}–{hi:.2f}')
            ax.set(title=rf'${XB[xi]:.2f}\leq x_B<{XB[xi+1]:.2f}$', xlim=limits)
            if key in RESONANCE_REFERENCES:
                mass, label = RESONANCE_REFERENCES[key]
                ax.axvline(mass**2, color='.3', linestyle='--', linewidth=1, zorder=2)
                ax.annotate(label, (mass**2, .97), xycoords=ax.get_xaxis_transform(),
                            xytext=(4, 0), textcoords='offset points', va='top', color='.3')
            ax.grid(axis='y', alpha=.2)
        handles_by_label = {
            label: handle for ax in panels.flat
            for handle, label in zip(*ax.get_legend_handles_labels())
        }
        labels = sorted(handles_by_label)
        fig.legend([handles_by_label[label] for label in labels], labels, loc='lower center',
                   ncol=len(groups), title=r"$-t'$ (GeV$^2$)", frameon=False)
        fig.supxlabel(rf'$M_{{X,n}}^2({particles})$ (GeV$^2$)', y=.115)
        fig.supylabel('Fraction of selected combinations per mass bin')
        fig.suptitle(f'{sample} · neutron at rest')
        fig.tight_layout(rect=(.02, .14, 1, .95))
        fig.savefig(out / f'{sample.split()[0].lower()}_selected_mx2_{key}.png', dpi=300)
        plt.close(fig)
        outside = totals.sum() - hist.sum()
        print(f'{sample} {key}: {totals.sum():,} selected, {outside:,} outside the histogram range', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True, help='Analysis directory with channel_selection/')
    parser.add_argument('--output', type=Path, required=True, help='Preliminary-release output directory')
    args = parser.parse_args()
    registry = load_selected_inputs(args.source / 'channel_selection' / 'selected_inputs.json')
    out = study_dir(args.output, 'kinematics')
    for sample, periods, groups in (
        ('RGB D₂', PERIODS[:3], tuple((i,) for i in range(6))),
        ('RGC ND₃', PERIODS[3:], TP_GROUPS),
    ):
        counts, totals = collect(registry, periods)
        plot(out, sample, groups, counts, totals)
    print(f'Plots saved in {out}')


if __name__ == '__main__':
    main()
