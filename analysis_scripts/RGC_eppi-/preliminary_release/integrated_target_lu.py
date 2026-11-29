#!/usr/bin/env python3
"""Fit one beam-spin ratio per target over all nominal selected bins."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from run_final_release import BASE, save, study_dir
from inputs import read_rows, read_selected_group
from kinematics import TP, XB
from likelihood import fit
from loose_bsa import TARGETS
from selection import load_selected_inputs

SAMPLES = {
    'D2': TARGETS['D2'],
    'CH2': [name.removesuffix('_C') + '_CH2' for name in TARGETS['C']],
    'CD2': ['RGC_spring2023_CD2'],
    'C': TARGETS['C'],
    'ND3': TARGETS['ND3'],
}


def fit_target(job):
    target, names, registry, metadata = job
    groups = []
    counts = {}
    for name in names:
        group, _ = read_selected_group(name, registry, metadata, unpolarized=target != 'ND3')
        counts[name] = len(group['events']['bin'])
        if counts[name]:
            groups.append(group)
    result = fit(groups, (1., 0.), lu_only=True) if groups else dict(status='empty')
    if result['status'] != 'valid':
        raise ValueError(f'{target}: integrated fit {result["status"]}')
    i = result['names'].index('LU_sin_phi')
    return target, dict(value=result['values'][i], stat=result['errors'][i],
                        combinations=sum(counts.values()), period_counts=counts, fit=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers', type=int, default=5)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Require at least one worker')

    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json')
    metadata = read_rows(args.run_info)
    jobs = [(target, names, registry, metadata) for target, names in SAMPLES.items()]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        results = dict(pool.map(fit_target, jobs))
    path = study_dir(args.output, 'polyethylene')/'integrated_target_lu.json'
    save(path, dict(cutset_id=registry['cutset_id'], xB=XB[[0, -1]].tolist(),
                    minus_tprime=TP[[0, -1]].tolist(),
                    fit_model='Effective LU only. One conditional likelihood per target, '
                              'with separate period charge states and UU, UL and LL terms fixed to zero.',
                    targets=results))
    for target, row in results.items():
        print(f'{target:4s} {row["value"]:+.4f} ± {row["stat"]:.4f} (stat) '
              f'[{row["combinations"]:,} combinations]')
    print(f'Saved {path.resolve()}')


if __name__ == '__main__':
    main()
