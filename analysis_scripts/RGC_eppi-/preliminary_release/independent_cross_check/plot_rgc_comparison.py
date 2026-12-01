#!/usr/bin/env python3
"""Compare released RGC projections with Kerr's supplied rp=4 fit rows."""

import argparse
import csv
import json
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
    parser.add_argument('--measurements', type=Path, required=True)
    parser.add_argument('--kinematics', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    sections = read_sections(Path(__file__).with_name('kerr_rgc_fits.txt'))
    with args.release_results.open(newline='') as stream:
        released = list(csv.DictReader(stream))
    with args.measurements.open(newline='') as stream:
        measurements = list(csv.DictReader(stream))
    kinematics = json.loads(args.kinematics.read_text())['rows']
    means = {int(r['bin']): r['values']['x'][1] for r in kinematics
             if r['scope'] == 'RGC' and r['axis'] == 'xB'}
    columns = [('LU_sin_phi', 8, r'$F_{LU}^{\sin\phi}/F_{UU}$'),
               ('UL_lab_sin_phi', 9, r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$'),
               ('UL_lab_sin_2phi', 11, r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$'),
               ('LL_lab', 9, r'$F_{LL,\mathrm{lab}}/F_{UU}$')]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, layout='constrained')
    for row, (axis, suffix, mean) in enumerate([('xB', '1DxB', 'mean_xB')]):
        for col, (observable, value_index, title) in enumerate(columns):
            ax = axes.flat[col]
            rows = sorted((r for r in released if r['scope'] == 'RGC' and r['axis'] == axis
                           and r['observable'] == observable), key=lambda r: int(r['bin']))
            prefix = ('FLUFUU', 'FULFUU', 'FULFUU', 'FLLFUU')[col]
            ending = '' if col == 0 else '_FCC'
            kerr = [r for r in sections[f'ppim_{prefix}_fit_{suffix}{ending}.txt'] if r[0] == 4]
            if col == 0:
                rows = sorted((dict(r, mean_xB=means[int(r['bin'])]) for r in measurements
                               if r['scope'] == 'RGC' and r['axis'] == 'xB'
                               and r['observable'] == observable), key=lambda r: int(r['bin']))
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
            limits = (-.4, .4) if col < 2 else ((-.4, .6) if col == 2 else (-.2, 1.0))
            ax.set_ylim(*limits)
            ax.set_yticks(np.round(np.arange(limits[0], limits[1] + .01, .2), 1))
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=2, frameon=False)
    fig.savefig(args.output, dpi=240)


if __name__ == '__main__':
    main()
