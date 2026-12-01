#!/usr/bin/env python3
"""Compare released RGC projections with Kerr's supplied rp=4 fit rows."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read_sections(path):
    sections = {}
    current = None
    for line in path.read_text().splitlines():
        if line.endswith('.txt') and not line.startswith('#'):
            current = line
            sections[current] = []
        elif current and line and not line.startswith(('#', '=')):
            sections[current].append([float(value) for value in line.split()])
    return sections


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release-results', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    sections = read_sections(Path(__file__).with_name('kerr_rgc_fits.txt'))
    with args.release_results.open(newline='') as stream:
        released = list(csv.DictReader(stream))
    columns = [('UL_lab_sin_phi', 9, r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$'),
               ('UL_lab_sin_2phi', 11, r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$'),
               ('LL_lab', 9, r'$F_{LL,\mathrm{lab}}/F_{UU}$')]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), sharex=True, layout='constrained')
    for row, (axis, suffix, mean) in enumerate([('xB', '1DxB', 'mean_xB')]):
        for col, (observable, value_index, title) in enumerate(columns):
            ax = axes[col]
            rows = sorted((r for r in released if r['scope'] == 'RGC' and r['axis'] == axis
                           and r['observable'] == observable), key=lambda r: int(r['bin']))
            prefix = 'FULFUU' if col < 2 else 'FLLFUU'
            kerr = [r for r in sections[f'ppim_{prefix}_fit_{suffix}_FCC.txt'] if r[0] == 4]
            assert len(rows) == 4 and len(kerr) == (5 if row == 0 else 6)
            ax.errorbar([float(r[mean]) for r in rows], [float(r['value']) for r in rows],
                        yerr=[float(r['stat']) for r in rows], fmt='o', color='black',
                        capsize=3, markersize=6, label='Hayward')
            ax.errorbar([r[3 if row == 0 else 6] for r in kerr], [r[value_index] for r in kerr],
                        yerr=[r[value_index + 1] for r in kerr], fmt='s', color='#1f77b4',
                        capsize=3, markersize=6, label='Kerr')
            ax.axhline(0, color='.65', lw=.8)
            ax.grid(axis='y', alpha=.15)
            if row == 0:
                ax.set_title(title)
            ax.set_xlabel(r'$x_B$' if row == 0 else r"$-t'$ (GeV$^2$)")
            ax.set_xlim((.1, .6) if row == 0 else (0., 1.25))
            ax.set_ylim((-.4, .6) if col < 2 else (-.2, 1.0))
            ax.set_yticks(np.arange(-.4, .61, .2) if col < 2 else np.arange(-.2, 1.01, .2))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=2, frameon=False)
    fig.savefig(args.output, dpi=240)


if __name__ == '__main__':
    main()
