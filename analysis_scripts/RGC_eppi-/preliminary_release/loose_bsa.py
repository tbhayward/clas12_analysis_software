#!/usr/bin/env python3
"""Compare D2, carbon, and ND3 beam-spin ratios before exclusivity selection."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, PERIODS, save, study_dir
from inputs import read_rows, states_for
from kinematics import MD, MN, MP, MPI, ME
import numpy as np

AXES = (
    ('xB', np.linspace(.1, .6, 10), r'$x_B$'),
    ('pT2', np.r_[np.arange(0., .91, .15), np.arange(1., 1.81, .1)], r'$p_{T,\pi^-}$ (GeV)'),
    ('Q2', np.linspace(1.5, 6., 10), r'$Q^2$ (GeV$^2$)'),
    ('missing_mass_squared', np.r_[np.arange(12, 30)/20, np.arange(15, 41, 2)/10, 4.],
     r'$M_{X,d}^2$ (GeV$^2$)'),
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
BRANCHES = ['runnum', 'fiducial_status', 'detector1', 'detector2', 'x', 'pT2',
            'Q2', 'W', 'y', 'Mx2', 'beam_energy', 'e_p', 'p1_p', 'p2_p',
            'phi2', 'helicity', 'beam_pol', 'DepA', 'DepW']


def book():
    return {name: np.zeros((len(edges)-1, 2, len(GRID)), dtype=np.int64)
            for name, edges, _ in AXES}


def projection_mask(arrays):
    keep = ((arrays['fiducial_status'] == 3) & (arrays['detector2'] == 1)
            & np.isin(arrays['detector1'], (1, 2)) & (arrays['Q2'] > 1.5)
            & (arrays['W'] >= 2) & (arrays['y'] <= .8))
    for branch in BRANCHES:
        keep &= np.isfinite(arrays[branch])
    return keep


def accumulate(histograms, arrays, records, name, metadata, run_histograms=None, low_energy=None):
    valid = (arrays['DepA'] > 0) & np.isin(arrays['helicity'], (-1, 1))
    for branch in ('runnum', 'phi2', 'beam_pol', 'DepA', 'DepW'):
        valid &= np.isfinite(arrays[branch])
    valid &= np.isfinite(arrays['DepW']/np.where(valid, arrays['DepA'], 1.))
    if run_histograms is None:
        valid &= projection_mask(arrays)
    a = {key: value[valid] for key, value in arrays.items()}
    if not len(a['runnum']):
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
    if run_histograms is not None:
        order = np.argsort(run_index, kind='stable')
        boundaries = np.r_[0, np.cumsum(np.bincount(run_index))]
        for run, lo, hi in zip(runs, boundaries[:-1], boundaries[1:]):
            run = int(run)
            if run not in run_histograms:
                run_histograms[run] = np.zeros((2, len(GRID)), dtype=np.int64)
            for column, index in enumerate((observed, expected)):
                run_histograms[run][column] += np.bincount(index[order[lo:hi]], minlength=len(GRID))
    keep = projection_mask(a)
    a = {key: value[keep] for key, value in a.items()}
    observed, expected = observed[keep], expected[keep]
    missing_energy = a['beam_energy']+MN
    for branch, mass in [('e_p', ME), ('p1_p', MP), ('p2_p', MPI)]:
        missing_energy -= np.hypot(a[branch], mass)
    mass_squared = a['Mx2'] + 2*(MD-MN)*missing_energy + (MD-MN)**2
    coordinates = (a['x'], a['pT2'], a['Q2'], mass_squared)
    low = (a['runnum'] >= 11284) & (a['runnum'] <= 11300)
    for (axis, edges, _), values in zip(AXES, coordinates):
        bins = np.searchsorted(edges, values, side='right')-1
        n = len(edges)-1
        use = (bins >= 0) & (bins < n)
        datasets = [(histograms, use)]
        if low_energy is not None:
            datasets.append((low_energy, use & low))
        for hist, mask in datasets:
            for column, index in enumerate((observed, expected)):
                counts = np.bincount(bins[mask]*len(GRID)+index[mask], minlength=n*len(GRID))
                hist[axis][:, column] += counts.reshape(n, len(GRID))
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


def render(output, results, *, high_energy=False):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
    for ax, (axis, edges, label) in zip(axes.flat, AXES):
        widths = np.diff(edges)
        centers = (edges[:-1]+edges[1:])/2
        for target, name, color, marker, offset in (
                ('D2', 'RGB D₂', 'tab:blue', 's', -.10),
                ('C', 'RGC C', 'tab:orange', '^', 0.),
                ('ND3', 'RGC ND₃', 'black', 'o', .10)):
            points = (results['high_energy_D2'][axis] if high_energy and target == 'D2'
                      else results['fits'][axis][target])
            valid = [i for i, r in enumerate(points) if r['status'] == 'valid']
            ax.errorbar(centers[valid]+offset*widths[valid], [points[i]['value'] for i in valid],
                        yerr=[points[i]['stat'] for i in valid], fmt=marker,
                        color=color, capsize=2, label=name)
        ax.axhline(0, color='.65', lw=1)
        ax.set(xlim=(edges[0], edges[-1]), xlabel=label)
    axes[0, 0].legend(fontsize=9)
    fig.supylabel(r'Effective $F_{LU}^{\sin\phi}/F_{UU}$')
    fig.suptitle('Before exclusivity cuts'+(' · high-energy D₂' if high_energy else ''))
    filename = 'loose_bsa_high_energy.png' if high_energy else 'loose_bsa.png'
    fig.savefig(output/filename, dpi=300)
    plt.close(fig)


def resolve_inputs(source, input_root, config):
    """Resolve all loose ROOT paths before starting the expensive scan."""
    names = [name for periods in TARGETS.values() for name in periods]
    if source is None:
        paths = {name: input_root/config['files'][name] for name in names}
        tree = config['tree']
    else:
        import uproot
        from selection import load_selected_inputs

        registry = load_selected_inputs(source/'channel_selection/selected_inputs.json',
                                        verify_files=False)
        tree = registry['tree']
        paths = {}
        for name in names:
            with uproot.open(registry['files'][name]['path']) as root:
                manifest = json.loads(str(root['selection_manifest']))
            original = manifest['source']
            candidates = [Path(original['path'])]
            if input_root is not None:
                candidates.extend([input_root/candidates[0].name, input_root/config['files'][name]])
            for candidate in candidates:
                if candidate.is_file():
                    stat = candidate.stat()
                    if (stat.st_size, stat.st_mtime_ns) == (original['size'], original['mtime_ns']):
                        paths[name] = candidate
                        break
            else:
                raise FileNotFoundError(f'{name}: no loose ROOT file matching nominal provenance. '
                                        f'Checked {", ".join(map(str, candidates))}')
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError('Missing loose ROOT files: '+', '.join(missing))
    return tree, paths


def render_runs(output, runs):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, figsize=(12, 8), layout='constrained')
    for ax, (target, periods) in zip(axes, TARGETS.items()):
        for color, period in zip(('tab:blue', 'tab:orange', 'tab:green'), periods):
            fits = [r for r in runs[period] if r['status'] == 'valid']
            ax.errorbar([r['run'] for r in fits], [r['value'] for r in fits],
                        yerr=[r['stat'] for r in fits], fmt='.', color=color,
                        markersize=4, elinewidth=.6, label=period.split('_')[1])
        ax.axhline(0, color='.65', lw=1)
        ax.set(title={'D2': 'RGB D₂', 'C': 'RGC carbon', 'ND3': 'RGC ND₃'}[target],
               xlabel='Run number')
        ax.legend(ncol=3, fontsize=8)
    fig.supylabel(r'Effective $F_{LU}^{\sin\phi}/F_{UU}$')
    fig.suptitle('Integrated BSA by run · loose ROOT sample')
    fig.savefig(output/'loose_bsa_by_run.png', dpi=300)
    plt.close(fig)


def scan_file(name, path, tree_name, metadata):
    import uproot

    hist = book()
    low_energy = book() if name == 'RGB_fall2019_D2' else None
    records = {}
    run_histograms = {}
    print(f'Scanning {name}', flush=True)
    entries = 0
    with uproot.open(path) as root:
        for arrays in root[tree_name].iterate(BRANCHES, library='np', step_size='100 MB'):
            entries += accumulate(hist, arrays, records, name, metadata, run_histograms, low_energy)
    run_results = [dict(run=run, **fit_histogram(h)) for run, h in sorted(run_histograms.items())]
    print(f'{name}: {entries:,} combinations before exclusivity cuts', flush=True)
    return hist, run_results, dict(path=str(path), combinations=entries), low_energy


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, help='Completed analysis holding the selected-file provenance')
    p.add_argument('--input-root', type=Path, help='Loose ROOT directory or fallback for relocated files')
    p.add_argument('--output', required=True, type=Path, help='Preliminary release directory')
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    p.add_argument('--workers', type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error('Require at least one worker')
    if args.source is None and args.input_root is None:
        p.error('Supply --source or --input-root')

    metadata = read_rows(args.run_info)
    config = json.loads((BASE/'imports/datasets.json').read_text())
    tree_name, paths = resolve_inputs(args.source, args.input_root, config)
    run_results = {}
    output = study_dir(args.output, 'loose_bsa')
    results = dict(edges={k: edges.tolist() for k, edges, _ in AXES},
                   high_energy_D2={}, low_energy_D2={},
                   fits={k: {} for k, *_ in AXES}, sources={},
                   common_selection='Fiducial 3, forward pion, forward or central proton, Q2 > 1.5 GeV², W >= 2 GeV, y <= 0.8',
                   fit_model='Run-charge conditional LU-only, UU/UL/LL fixed to zero',
                   sensitivity_step=STEP)
    with ProcessPoolExecutor(max_workers=min(args.workers, len(paths))) as pool:
        scans = {name: pool.submit(scan_file, name, path, tree_name, metadata)
                 for name, path in paths.items()}
        for target, periods in TARGETS.items():
            hist = book()
            for name in periods:
                period_hist, run_results[name], results['sources'][name], low = scans.pop(name).result()
                if low is not None:
                    low_energy = low
                for axis in hist:
                    hist[axis] += period_hist[axis]
            for axis in hist:
                results['fits'][axis][target] = [fit_histogram(h) for h in hist[axis]]
                if target == 'D2':
                    results['high_energy_D2'][axis] = [fit_histogram(h) for h in hist[axis]-low_energy[axis]]
                    results['low_energy_D2'][axis] = [fit_histogram(h) for h in low_energy[axis]]
    save(output/'loose_bsa.json', results)
    render(output, results)
    render(output, results, high_energy=True)
    save(output/'loose_bsa_by_run.json', dict(
        selection='All loose ROOT combinations with usable helicity, polarization and depolarization inputs',
        fit_model=results['fit_model'], periods=run_results))
    render_runs(output, run_results)


if __name__ == '__main__':
    main()
