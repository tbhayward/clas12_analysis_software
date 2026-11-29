#!/usr/bin/env python3
"""Pool the two missing-mass slices around the spectator peak in the lowest −t′ bin."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from run_final_release import BASE, save, study_dir
from inputs import read_rows, read_selected_group
from kinematics import TP, XB
from likelihood import fit
from loose_bsa import TARGETS
from lu_background_checks import restrict
from selection import load_selected_inputs
import numpy as np

MASS_WINDOW = (.85, .95)
FINE_BINS = 1 + np.arange(len(XB)-1)*(len(TP)-1)


def read_core(job):
    name, registry, metadata = job
    group, _ = read_selected_group(name, registry, metadata,
                                   unpolarized=not name.endswith('_ND3'),
                                   extra_branches=('Mx2_deuteron',))
    events = group['events']
    mass = events['Mx2_deuteron']
    keep = np.isin(events['bin'], FINE_BINS) & (mass >= MASS_WINDOW[0]) & (mass < MASS_WINDOW[1])
    if name == 'RGB_fall2019_D2':
        keep &= (events['runnum'] < 11284) | (events['runnum'] > 11300)
    return name, restrict(group, keep)


def summarize(groups):
    targets = {}
    for target, names in TARGETS.items():
        counts = {name: len(groups[name]['events']['bin']) for name in names}
        populated = [groups[name] for name in names if counts[name]]
        result = fit(populated, (1., 0.), lu_only=True) if populated else dict(status='empty')
        if result['status'] != 'valid':
            raise ValueError(f'{target}: peak-core LU fit {result["status"]}')
        idx = result['names'].index('LU_sin_phi')
        targets[target] = dict(value=result['values'][idx], stat=result['errors'][idx],
                               combinations=sum(counts.values()), period_counts=counts, fit=result)
    rgb = targets['D2']
    gaps = {target: dict(value=targets[target]['value']-rgb['value'],
                         stat=float(np.hypot(targets[target]['stat'], rgb['stat'])))
            for target in ('C', 'ND3')}
    return targets, gaps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers', type=int, default=12)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Require at least one worker')

    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json')
    metadata = read_rows(args.run_info)
    jobs = [(name, registry, metadata) for names in TARGETS.values() for name in names]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        groups = dict(pool.map(read_core, jobs))
    targets, gaps = summarize(groups)
    path = study_dir(args.output, 'missing_mass_shoulder')/'missing_mass_core_lu.json'
    save(path, dict(cutset_id=registry['cutset_id'], missing_mass_squared=MASS_WINDOW,
                    minus_tprime=TP[:2].tolist(), xB=XB[[0, -1]].tolist(),
                    selection='Nominal selected ROOT rows in the peak core. '
                              'RGB Fall 2019 runs 11284–11300 excluded.',
                    fit_model='Effective LU only. UU, UL and LL terms fixed to zero.',
                    targets=targets, rgc_minus_rgb=gaps))
    for label, rows in (('Target', targets), ('RGC minus RGB', gaps)):
        for target, row in rows.items():
            print(f'{label} {target}: {row["value"]:+.4f} ± {row["stat"]:.4f} (stat)')
    print(f'Saved {path.resolve()}')


if __name__ == '__main__':
    main()
