#!/usr/bin/env python3
"""Release only the missing-mass cut in the lowest nominal −t′ bin."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, save, study_dir
from candidate_cache import derive, select
from inputs import read_rows, states_for
from kinematics import BRANCHES, MP, MN, MPI, TP
from loose_bsa import TARGETS, resolve_inputs
from lu_background_checks import restrict
from likelihood import fit
from selection import ChannelSelection, load_selected_inputs
import numpy as np

EDGES = np.arange(13, 32)/20
FIELDS = ('phi2', 'helicity', 'beam_pol', 'runnum', 'DepA', 'DepB', 'DepC', 'DepV', 'DepW')


def mass_candidates(arrays, name, windows):
    quality, bins = select(arrays, name)
    quality &= bins % 6 == 0
    if name == 'RGB_fall2019_D2':
        quality &= (arrays['runnum'] < 11284) | (arrays['runnum'] > 11300)
    ids = np.flatnonzero(quality)
    mass, momentum, theta = derive({k: arrays[k][ids] for k in BRANCHES})
    fine = bins[ids]
    keep = np.array([r['active'] for r in windows])[fine]
    for key, values in [('momentum', momentum), ('angle', theta)]:
        lo = np.array([r.get(f'{key}_low', np.inf) for r in windows])[fine]
        hi = np.array([r.get(f'{key}_high', -np.inf) for r in windows])[fine]
        keep &= (values >= lo) & (values <= hi)
    return ids[keep], fine[keep], mass[keep]


def select_shoulder(arrays, name, windows):
    ids, fine, mass = mass_candidates(arrays, name, windows)
    mass_bin = np.searchsorted(EDGES, mass, side='right')-1
    keep = (mass_bin >= 0) & (mass_bin < len(EDGES)-1)
    low = np.array([r.get('mass_low', np.inf) for r in windows])[fine]
    high = np.array([r.get('mass_high', -np.inf) for r in windows])[fine]
    nominal = (mass >= low) & (mass <= high)
    return ids[keep], mass_bin[keep], nominal[keep]


def scan(job):
    import uproot

    name, path, tree, windows, runs, metadata = job
    if name == 'RGB_fall2019_D2':
        runs = [r for r in runs if not 11284 <= r <= 11300]
    states, records = states_for(name, runs, metadata, unpolarized=not name.endswith('_ND3'))
    charge = float(states[:, 0].sum())
    fields = ('bin', 'nominal', 'phi', 'h', 'pb', 'pt', 'rb', 'rc', 'rv', 'rw')
    pieces = {k: [] for k in fields}
    print(f'Scanning {name}', flush=True)
    with uproot.open(path) as root:
        for a in root[tree].iterate([*dict.fromkeys([*BRANCHES, *FIELDS])],
                                    step_size='64 MB', library='np'):
            ids, bins, nominal = select_shoulder(a, name, windows)
            if not len(ids):
                continue
            v = {k: a[k][ids] for k in FIELDS}
            keep = (v['DepA'] > 0) & np.isin(v['helicity'], (-1, 1))
            for data in v.values():
                keep &= np.isfinite(data)
            v = {k: data[keep] for k, data in v.items()}
            r, index = np.unique(v['runnum'], return_inverse=True)
            run_state = [records[int(i)] for i in r]
            pb = np.array([s['pb'] for s in run_state])[index]
            pt = np.array([s['pt'] for s in run_state])[index]
            qp = np.array([s['q_plus'] for s in run_state])[index]
            qm = np.array([s['q_minus'] for s in run_state])[index]
            if not np.allclose(pb, v['beam_pol'], atol=1e-8, rtol=0):
                raise ValueError(f'{name}: beam polarization mismatch')
            if np.any(np.where(v['helicity'] > 0, qp, qm) <= 0):
                raise ValueError(f'{name}: event in zero-exposure helicity state')
            chunk = dict(bin=bins[keep], nominal=nominal[keep], phi=v['phi2'],
                         h=v['helicity'], pb=pb, pt=pt)
            chunk.update({f'r{k.lower()}': v[f'Dep{k}']/v['DepA'] for k in 'BCVW'})
            for k in fields:
                pieces[k].append(chunk[k])
    events = {k: np.concatenate(v) if v else np.array([]) for k, v in pieces.items()}
    print(f'{name}: {len(events["bin"]):,} combinations in shoulder study', flush=True)
    return name, dict(events=events, states=states), dict(charge=charge, runs=runs, path=str(path))


def summarize(groups, exposure):
    results = {}
    for target, names in TARGETS.items():
        charge = sum(exposure[n]['charge'] for n in names)
        rows = []
        for i in range(len(EDGES)-1):
            samples = [restrict(groups[n], groups[n]['events']['bin'] == i) for n in names]
            samples = [g for g in samples if len(g['events']['bin'])]
            count = sum(len(g['events']['bin']) for g in samples)
            nominal_count = sum(int(g['events']['nominal'].sum()) for g in samples)
            result = fit(samples, (1., 0.), lu_only=True) if samples else dict(status='empty')
            rows.append(dict(combinations=count, nominal_combinations=nominal_count,
                             yield_per_charge=count/charge, fit=result))
        results[target] = rows
    return results


def render(output, rows):
    import matplotlib.pyplot as plt

    fig, (yield_ax, lu_ax) = plt.subplots(2, 1, figsize=(9, 7), sharex=True, layout='constrained')
    centers = (EDGES[1:]+EDGES[:-1])/2
    for target, label, color, marker, offset in (
            ('D2', 'RGB D₂', 'tab:blue', 's', -.004),
            ('C', 'RGC carbon', 'tab:orange', '^', 0.),
            ('ND3', 'RGC ND₃', 'black', 'o', .004)):
        points = rows[target]
        yield_ax.stairs([r['yield_per_charge'] for r in points], EDGES, label=label, color=color)
        valid = [i for i, r in enumerate(points) if r['fit']['status'] == 'valid']
        lu_ax.errorbar(centers[valid]+offset, [points[i]['fit']['values'][2] for i in valid],
                       yerr=[points[i]['fit']['errors'][2] for i in valid], fmt=marker,
                       color=color, label=label, capsize=2)
    for ax in (yield_ax, lu_ax):
        ax.axvline(MP**2, color='.5', ls='--', lw=1, label='Spectator proton')
        ax.axvline((MN+MPI)**2, color='.5', ls=':', lw=1, label=r'$n\pi^+$ threshold')
    yield_ax.set_ylabel('Selected combinations / charge')
    yield_ax.legend(ncol=2, fontsize=8)
    lu_ax.axhline(0, color='.7', lw=1)
    lu_ax.set(xlabel=r'$M_{X,d}^2$ (GeV$^2$)', ylabel=r'Effective $F_{LU}^{\sin\phi}/F_{UU}$',
              xlim=(EDGES[0], EDGES[-1]))
    fig.suptitle(rf'${TP[0]:.2f}\leq -t^\prime<{TP[1]:.2f}$ GeV$^2$ · Missing-mass cut released')
    fig.savefig(output/'missing_mass_shoulder.png', dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Require at least one worker')
    import uproot

    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json', verify_files=False)
    selection = ChannelSelection(registry['cut_file'])
    config = json.loads((BASE/'imports/datasets.json').read_text())
    tree, paths = resolve_inputs(args.source, None, config)
    metadata = read_rows(args.run_info)
    jobs = []
    for name, path in paths.items():
        with uproot.open(registry['files'][name]['path']) as root:
            report = json.loads(str(root['selection_manifest']))
        if report['partial'] or report['cutset_id'] != registry['cutset_id']:
            raise ValueError(f'{name}: incomplete or mismatched selected export')
        windows = selection.groups[selection.group(name)]['bins']
        jobs.append((name, path, tree, windows, sorted(map(int, report['runs'])), metadata))
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        outputs = list(pool.map(scan, jobs))
    groups = {name: group for name, group, _ in outputs}
    exposure = {name: info for name, _, info in outputs}
    rows = summarize(groups, exposure)
    output = study_dir(args.output, 'missing_mass_shoulder')
    save(output/'missing_mass_shoulder.json', dict(
        cutset_id=registry['cutset_id'], edges=EDGES.tolist(), minus_tprime=TP[:2].tolist(),
        selection='Nominal cuts except missing mass; RGB Fall 2019 runs 11284–11300 excluded',
        fit_model='LU only with UU, UL and LL terms fixed to zero', exposure=exposure, fits=rows))
    render(output, rows)
    print(f'Shoulder diagnostics saved in {output.resolve()}', flush=True)


if __name__ == '__main__':
    main()
