#!/usr/bin/env python3
"""Compare D2, carbon, and ND3 beam-spin ratios before exclusivity selection."""
import argparse
import json
from pathlib import Path

from run_final_release import BASE, PERIODS, save, study_dir
from inputs import read_rows, states_for
from kinematics import MD, MN, MP, MPI, ME
import numpy as np

AXES = (
    ('xB', .1, .6, r'$x_B$'),
    ('minus_tprime', 0., 1.2, r"$-t'$ (GeV$^2$)"),
    ('Q2', 1.5, 6., r'$Q^2$ (GeV$^2$)'),
    ('missing_mass_squared', -1., 4., r'$M_{X,d}^2$ (GeV$^2$)'),
)
STEP = .0001
LIMIT = 4
HALF_GRID = int(LIMIT/STEP)
GRID = np.arange(-HALF_GRID, HALF_GRID+1)*STEP
TARGETS = {
    'D2': PERIODS[:3],
    'C': [p.removesuffix('_ND3')+'_C' for p in PERIODS[3:]],
    'ND3': PERIODS[3:],
}
BRANCHES = ['runnum', 'fiducial_status', 'detector1', 'detector2', 'x', 'tprime',
            'Q2', 'W', 'y', 'Mx2', 'beam_energy', 'e_p', 'p1_p', 'p2_p',
            'phi2', 'helicity', 'beam_pol', 'DepA', 'DepW']


def book():
    return {name: np.zeros((9, 2, len(GRID)), dtype=np.int64) for name, *_ in AXES}


def accumulate(histograms, arrays, records, name, metadata):
    keep = ((arrays['fiducial_status'] == 3) & (arrays['detector2'] == 1)
            & np.isin(arrays['detector1'], (1, 2)) & (arrays['Q2'] > 1.5)
            & (arrays['W'] >= 2) & (arrays['y'] <= .8)
            & (arrays['DepA'] > 0) & np.isin(arrays['helicity'], (-1, 1)))
    for branch in BRANCHES:
        keep &= np.isfinite(arrays[branch])
    a = {key: value[keep] for key, value in arrays.items()}
    if not len(a['x']):
        return 0
    runs, run_index = np.unique(a['runnum'], return_inverse=True)
    unseen = [int(run) for run in runs if int(run) not in records]
    if unseen:
        _, new = states_for(name, unseen, metadata, unpolarized=not name.endswith('_ND3'))
        records.update(new)
    state = [records[int(run)] for run in runs]
    qp = np.array([r['q_plus'] for r in state])[run_index]
    qm = np.array([r['q_minus'] for r in state])[run_index]
    pb = np.array([r['pb'] for r in state])[run_index]
    h = a['helicity']
    if not np.allclose(a['beam_pol'], pb, rtol=0, atol=1e-8):
        raise ValueError('Stored beam polarization differs from run metadata')
    if np.any(np.where(h > 0, qp, qm) <= 0):
        raise ValueError('Event in zero-exposure helicity state')
    sensitivity = pb*(a['DepW']/a['DepA'])*np.sin(a['phi2'])
    if not np.isfinite(sensitivity).all() or np.any(np.abs(sensitivity) > LIMIT):
        raise ValueError('Beam-spin sensitivity outside the histogram grid')
    observed = np.rint(sensitivity*h/STEP).astype(int)+HALF_GRID
    expected = np.rint(sensitivity*(qp-qm)/(qp+qm)/STEP).astype(int)+HALF_GRID
    missing_energy = a['beam_energy']+MN
    for branch, mass in [('e_p', ME), ('p1_p', MP), ('p2_p', MPI)]:
        missing_energy -= np.hypot(a[branch], mass)
    mass_squared = a['Mx2'] + 2*(MD-MN)*missing_energy + (MD-MN)**2
    coordinates = (a['x'], -a['tprime'], a['Q2'], mass_squared)
    for (axis, lo, hi, _), values in zip(AXES, coordinates):
        bins = np.searchsorted(np.linspace(lo, hi, 10), values, side='right')-1
        use = (bins >= 0) & (bins < 9)
        for column, index in enumerate((observed, expected)):
            counts = np.bincount(bins[use]*len(GRID)+index[use], minlength=9*len(GRID))
            histograms[axis][:, column] += counts.reshape(9, len(GRID))
    return int(len(a['x']))


def fit_histogram(hist):
    from scipy.optimize import minimize_scalar

    events = int(hist[0].sum())
    if not events:
        return dict(status='empty', combinations=0)
    use = np.any(hist != 0, axis=0)
    z = GRID[use]
    obs, avg = hist[:, use]
    nll_counts = avg-obs
    max_sensitivity = np.max(np.abs(z))
    if max_sensitivity == 0:
        return dict(status='unavailable', combinations=events)
    limit = .999/max_sensitivity
    estimate = minimize_scalar(lambda lu: float(nll_counts @ np.log1p(lu*z)),
                               bounds=(-limit, limit), method='bounded',
                               options={'xatol': 1e-10})
    info = float(-nll_counts @ (z/(1+estimate.x*z))**2)
    if not estimate.success or info <= 0 or abs(estimate.x) >= .999*limit:
        return dict(status='unavailable', combinations=events)
    return dict(status='valid', combinations=events, value=float(estimate.x), stat=info**-.5)


def render(output, results):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
    for ax, (axis, lo, hi, label) in zip(axes.flat, AXES):
        centers = (np.linspace(lo, hi, 10)[:-1]+np.linspace(lo, hi, 10)[1:])/2
        for target, name, color, marker, offset in (
                ('D2', 'RGB D₂', 'tab:blue', 's', -.10),
                ('C', 'RGC C', 'tab:orange', '^', 0.),
                ('ND3', 'RGC ND₃', 'black', 'o', .10)):
            points = results['fits'][axis][target]
            valid = [i for i, r in enumerate(points) if r['status'] == 'valid']
            ax.errorbar(centers[valid]+offset*(hi-lo)/9, [points[i]['value'] for i in valid],
                        yerr=[points[i]['stat'] for i in valid], fmt=marker,
                        color=color, capsize=2, label=name)
        ax.axhline(0, color='.65', lw=1)
        ax.set(xlim=(lo, hi), xlabel=label)
    axes[0, 0].legend(fontsize=9)
    fig.supylabel(r'Effective $F_{LU}^{\sin\phi}/F_{UU}$')
    fig.suptitle('Before exclusivity cuts')
    fig.savefig(output/'loose_bsa.png', dpi=300)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-root', required=True, type=Path, help='Directory of original loose ROOT files')
    p.add_argument('--output', required=True, type=Path, help='Preliminary release directory')
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    args = p.parse_args()
    import uproot

    metadata = read_rows(args.run_info)
    config = json.loads((BASE/'imports/datasets.json').read_text())
    output = study_dir(args.output, 'loose_bsa')
    results = dict(edges={k: np.linspace(lo, hi, 10).tolist() for k, lo, hi, _ in AXES},
                   fits={k: {} for k, *_ in AXES}, sources={},
                   common_selection='Fiducial 3, forward pion, forward or central proton, Q2 > 1.5 GeV², W >= 2 GeV, y <= 0.8',
                   fit_model='Run-charge conditional LU-only, UU/UL/LL fixed to zero',
                   sensitivity_step=STEP)
    for target, periods in TARGETS.items():
        hist = book()
        for name in periods:
            path = args.input_root/config['files'][name]
            records = {}
            print(f'Scanning {name}', flush=True)
            entries = 0
            with uproot.open(path) as root:
                tree = root[config['tree']]
                for arrays in tree.iterate(BRANCHES, library='np', step_size='100 MB'):
                    entries += accumulate(hist, arrays, records, name, metadata)
            results['sources'][name] = dict(path=str(path), combinations=entries)
            print(f'{name}: {entries:,} combinations before exclusivity cuts', flush=True)
        for axis, *_ in AXES:
            results['fits'][axis][target] = [fit_histogram(h) for h in hist[axis]]
    save(output/'loose_bsa.json', results)
    render(output, results)


if __name__ == '__main__':
    main()
