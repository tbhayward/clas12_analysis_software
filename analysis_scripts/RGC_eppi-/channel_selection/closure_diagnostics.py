#!/usr/bin/env python3
"""Preview Trento acoplanarity and spectator energy closure after nominal cuts."""
import argparse
import json
from pathlib import Path

import numpy as np

from kinematics import MD, ME, MPI, MP, XB, TP
from selection import load_selected_inputs

PHI_EDGES = np.linspace(-180, 180, 181)
ENERGY_EDGES = np.linspace(-.4, .4, 161)
BRANCHES = ['analysis_bin', 'phi1', 'phi2', 'beam_energy', 'e_p', 'p1_p', 'p2_p', 'p_miss']


def closure_values(a):
    """Signed deviation from back-to-back, and energy beyond a proton recoil."""
    delta_phi = np.degrees((a['phi1']-a['phi2']) % (2*np.pi)-np.pi)
    delta_energy = a['beam_energy']+MD
    for column, mass in [('e_p', ME), ('p1_p', MP), ('p2_p', MPI), ('p_miss', MP)]:
        delta_energy -= np.hypot(a[column], mass)
    return delta_phi, delta_energy


def plot(output, name, phi, energy, trial_energy, counts, accepted, limit):
    import matplotlib.pyplot as plt

    for kind, edges, baseline, after, xlabel in (
        ('trento_acoplanarity', PHI_EDGES, phi, None,
         r'Wrapped $\phi_p-\phi_{\pi^-}-180^\circ$ (deg)'),
        ('spectator_delta_energy', ENERGY_EDGES, energy, trial_energy,
         r'$E_{X,d}-\sqrt{m_p^2+|\mathbf{p}_{\mathrm{miss}}|^2}$ (GeV)'),
    ):
        for xi in range(4):
            fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout='constrained')
            for ti, ax in enumerate(axes.flat):
                b = 6*xi+ti
                ax.stairs(baseline[b], edges, color='black', label='After pion polar-angle cut')
                if after is None:
                    ax.axvspan(-limit, limit, color='tab:blue', alpha=.13, label='Trial window')
                else:
                    ax.stairs(after[b], edges, color='tab:blue', label='With trial Trento cut')
                ax.axvline(0, color='.55', lw=1)
                ax.set(title=rf'${TP[ti]:.2f}\leq -t^\prime<{TP[ti+1]:.2f}$',
                       xlabel=xlabel, ylabel='Combinations / bin')
                ax.text(.98, .95, f'{accepted[b]:,} / {counts[b]:,}', transform=ax.transAxes,
                        ha='right', va='top', fontsize=8)
            axes.flat[0].legend(fontsize=7)
            fig.suptitle(f'{name}   |   {XB[xi]:.2f} ≤ xB < {XB[xi+1]:.2f}')
            fig.savefig(output/f'{kind}_xb{xi+1}.png', dpi=150)
            plt.close(fig)


def analyze(name, path, tree, output, limit):
    import uproot

    phi = np.zeros((24, len(PHI_EDGES)-1), dtype=np.int64)
    energy = np.zeros((24, len(ENERGY_EDGES)-1), dtype=np.int64)
    trial_energy = np.zeros_like(energy)
    counts = np.zeros(24, dtype=np.int64)
    accepted = np.zeros_like(counts)
    with uproot.open(path) as root:
        for arrays in root[tree].iterate(BRANCHES, library='np', step_size='32 MB'):
            delta_phi, delta_energy = closure_values(arrays)
            bins = arrays['analysis_bin']
            for i in np.unique(bins):
                b = int(i)-1
                mask = bins == i
                trial = mask & np.isfinite(delta_phi) & (np.abs(delta_phi) <= limit)
                counts[b] += mask.sum()
                accepted[b] += trial.sum()
                phi[b] += np.histogram(delta_phi[mask], PHI_EDGES)[0]
                energy[b] += np.histogram(delta_energy[mask], ENERGY_EDGES)[0]
                trial_energy[b] += np.histogram(delta_energy[trial], ENERGY_EDGES)[0]
    output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output/'closure_histograms.npz', trento_edges=PHI_EDGES, trento=phi,
                        energy_edges=ENERGY_EDGES, energy=energy, energy_after_trial=trial_energy,
                        baseline_counts=counts, trial_counts=accepted)
    plot(output, name, phi, energy, trial_energy, counts, accepted, limit)
    print(f'{name}: {accepted.sum():,} / {counts.sum():,} pass trial Trento cut', flush=True)


def main():
    import os
    os.environ.setdefault('MPLBACKEND', 'Agg')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path, help='Completed analysis directory')
    parser.add_argument('--output', type=Path,
                        default=Path(__file__).resolve().parents[1]/'output_preliminary_revised',
                        help='Release directory that receives internal/closure_diagnostics')
    parser.add_argument('--trento-window', type=float, default=20.,
                        help='Trial half-width in degrees')
    args = parser.parse_args()
    if not 0 < args.trento_window <= 180:
        parser.error('Trento half-width must be in (0, 180] degrees')
    selection = args.source/'channel_selection'
    registry = load_selected_inputs(selection/'selected_inputs.json')
    for previous in (selection/'fits').glob('*/angle_xb*.png'):
        renamed = previous.with_name(previous.name.replace('angle_xb', 'pion_polar_angle_residual_xb'))
        if not renamed.exists():
            previous.rename(renamed)
    output = args.output/'internal/closure_diagnostics'
    for name, item in registry['files'].items():
        if name.endswith(('_D2', '_ND3', '_C')):
            analyze(name, item['path'], registry['tree'], output/name, args.trento_window)
    print(f'Closure diagnostics saved in {output.resolve()}', flush=True)
    (output/'settings.json').write_text(json.dumps(dict(
        cutset_id=registry['cutset_id'], trento_half_width_deg=args.trento_window), indent=2)+'\n')


if __name__ == '__main__':
    main()
