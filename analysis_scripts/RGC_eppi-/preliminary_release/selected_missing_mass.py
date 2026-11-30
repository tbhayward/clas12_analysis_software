#!/usr/bin/env python3
"""Plot missing masses for nominal samples and exclusivity diagnostics."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import uproot

from run_final_release import PERIODS, TP_GROUPS
from candidate_cache import derive, select
from kinematics import BRANCHES as LOOSE_BRANCHES
from kinematics import ME, MN, MP, MPI, TP, XB, mass2, track
from release_studies import study_dir
from selection import ChannelSelection, GROUPS, load_selected_inputs
from workflow import hist_add


PARTICLES = (('e', ME), ('p1', MP), ('p2', MPI))
BRANCHES = ['analysis_bin', 'beam_energy'] + [
    f'{name}_{component}' for name, _ in PARTICLES for component in ('p', 'theta', 'phi')
]
SPECTRA = (
    ('ep_pim', r"e'p'\pi^-", np.linspace(-1, 1, 401)),
    ('ep', r"e'p'", np.linspace(-2, 3, 126)),
    ('e_pim', r"e'\pi^-", np.linspace(-1, 5, 121)),
)
DISPLAY_LIMITS = {
    'ep_pim': (-0.08, 0.025),
    'e_pim': (0, 3),
}
RECOIL_REFERENCE = {'ep_pim': 'n', 'ep': 'p', 'e_pim': 'p', 'deuteron': 'd'}
RESONANCE_REFERENCES = {
    'ep': (0.77526, r'$m_{\rho^0}^2$'),
    'e_pim': (1.232, r'$m_{\Delta^{++}}^2$'),
}


def recoil_masses(arrays):
    electron, proton, pion = (track(arrays, key, mass) for key, mass in PARTICLES)
    recoil = -electron
    beam = arrays['beam_energy']
    recoil[:, 0] += beam + MN
    recoil[:, 3] += np.sqrt(beam**2 - ME**2)
    neutron_closure = mass2(recoil - proton - pion)
    recoil[:, 0] += MP - MN
    return [neutron_closure, mass2(recoil - proton), mass2(recoil - pion)]


def empty_histograms(spectra):
    return [np.zeros((24, len(edges) - 1), dtype=np.int64) for _, _, edges in spectra]


def collect(registry, periods):
    counts = empty_histograms(SPECTRA)
    totals = np.zeros(24, dtype=np.int64)
    for name in periods:
        with uproot.open(registry['files'][name]['path']) as root:
            for arrays in root[registry['tree']].iterate(BRANCHES, library='np', step_size='32 MB'):
                bins = arrays['analysis_bin'].astype(int) - 1
                if np.any((bins < 0) | (bins >= 24)):
                    raise ValueError(f'{name}: selected row outside the 24 fine bins')
                totals += np.bincount(bins, minlength=24)
                for hist, (_, _, edges), values in zip(counts, SPECTRA, recoil_masses(arrays)):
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
            mark_resonance(ax, key)
            ax.grid(axis='y', alpha=.2)
        handles_by_label = {
            label: handle for ax in panels.flat
            for handle, label in zip(*ax.get_legend_handles_labels())
        }
        labels = sorted(handles_by_label)
        fig.legend([handles_by_label[label] for label in labels], labels, loc='lower center',
                   ncol=len(groups), title=r"$-t'$ (GeV$^2$)", frameon=False)
        reference = RECOIL_REFERENCE[key]
        fig.supxlabel(rf'$M_{{X,{reference}}}^2({particles})$ (GeV$^2$)', y=.115)
        fig.supylabel('Fraction of selected combinations per mass bin')
        target = 'neutron' if reference == 'n' else 'proton'
        fig.suptitle(f'{sample} · {target} at rest')
        fig.tight_layout(rect=(.02, .14, 1, .95))
        fig.savefig(out / f'{sample.split()[0].lower()}_selected_mx2_{key}.png', dpi=300)
        plt.close(fig)
        outside = totals.sum() - hist.sum()
        print(f'{sample} {key}: {totals.sum():,} selected, {outside:,} outside the histogram range', flush=True)


def mark_resonance(ax, key):
    if key in RESONANCE_REFERENCES:
        mass, label = RESONANCE_REFERENCES[key]
        ax.axvline(mass**2, color='.3', linestyle='--', linewidth=1, zorder=2)
        ax.annotate(label, (mass**2, .97), xycoords=ax.get_xaxis_transform(),
                    xytext=(4, 0), textcoords='offset points', va='top', color='.3')


def exclusivity_histograms(registry, selection, periods, spectra):
    before, after = empty_histograms(spectra), empty_histograms(spectra)
    for name in periods:
        selected = registry['files'][name]
        with uproot.open(selected['path']) as root:
            report = json.loads(str(root['selection_manifest']))
        source = report['source']
        path = Path(source['path'])
        stat = path.stat()
        if (stat.st_size, stat.st_mtime_ns) != (source['size'], source['mtime_ns']):
            raise ValueError(f'{name}: loose input differs from the nominal export source')
        print(f'{name}: scanning loose ROOT file', flush=True)
        totals = np.zeros(24, dtype=np.int64)
        with uproot.open(path) as root:
            for arrays in root[report['tree']].iterate(LOOSE_BRANCHES, library='np', step_size='100 MB'):
                good, bins = select(arrays, name)
                bins = bins[good]
                candidates = {key: value[good] for key, value in arrays.items()}
                mass, momentum, angle = derive(candidates)
                keep = selection.candidate_mask(mass, momentum, bins, name, angle)
                totals += np.bincount(bins[keep], minlength=24)
                for h_before, h_after, (_, _, edges), values in zip(
                    before, after, spectra, [*recoil_masses(candidates), mass]
                ):
                    hist_add(h_before, values, bins, edges)
                    hist_add(h_after, values[keep], bins[keep], edges)
        if not np.array_equal(totals, np.asarray(report['counts'])[:, 1]):
            raise ValueError(f'{name}: reconstructed selection differs from the saved bin counts')
        print(f'{name}: verified {totals.sum():,} entries after nominal cuts', flush=True)
    return before, after


def plot_exclusivity(output, registry):
    selection = ChannelSelection(registry['cut_file'])
    spectra = (*SPECTRA, ('deuteron', r"e'p'\pi^-", np.linspace(-1, 4, 251)))
    for group, periods in GROUPS.items():
        before, after = exclusivity_histograms(registry, selection, periods, spectra)
        out = output / 'exclusivity' / group
        out.mkdir(parents=True, exist_ok=True)
        for (key, particles, edges), raw, selected in zip(spectra, before, after):
            fig, panels = plt.subplots(4, 6, figsize=(16, 9), sharex=True, layout='constrained')
            limits = (.5, 2.5) if key == 'deuteron' else DISPLAY_LIMITS.get(key, (edges[0], edges[-1]))
            # Show the full closure sidebands in the before-cut diagnostic.
            if key == 'ep_pim':
                limits = (edges[0], edges[-1])
            for i, ax in enumerate(panels.flat):
                ax.stairs(raw[i], edges, label='Before exclusivity cuts', color='.55')
                ax.stairs(selected[i], edges, label='After nominal cuts', color='tab:blue')
                ax.set(title=f'Bin {i+1}', xlim=limits)
                mark_resonance(ax, key)
            panels.flat[0].legend(fontsize=7)
            reference = RECOIL_REFERENCE[key]
            fig.supxlabel(rf'$M_{{X,{reference}}}^2({particles})$ (GeV$^2$)')
            fig.supylabel('Combinations per mass bin')
            fig.suptitle(group)
            fig.savefig(out / f'mx2_{key}_before_after.png', dpi=250)
            plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True, help='Analysis directory with channel_selection/')
    parser.add_argument('--output', type=Path, required=True, help='Preliminary-release output directory')
    parser.add_argument('--before-exclusivity', action='store_true',
                        help='Make before/after exclusivity panels by scanning the original loose files')
    args = parser.parse_args()
    registry = load_selected_inputs(args.source / 'channel_selection' / 'selected_inputs.json')
    if args.before_exclusivity:
        plot_exclusivity(args.output, registry)
        return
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
