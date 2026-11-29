#!/usr/bin/env python3
"""Replace only the RGC missing-mass windows with RGB windows at low −t′."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, save, study_dir
from inputs import read_rows, read_selected_group, states_for
from kinematics import BRANCHES, TP, XB
from loose_bsa import TARGETS, resolve_inputs
from lu_background_checks import restrict
from missing_mass_shoulder import mass_candidates
from opening_angle_lu import FIT_BRANCHES, fit_events, fit_selection, paired_covariance
from opening_angle_z import STYLES
from selection import ChannelSelection, load_selected_inputs
import numpy as np

REFERENCES = dict(spring2019='RGB_spring2019_D2', fall2019='RGB_fall2019_D2',
                  spring2020='RGB_spring2020_D2')
SELECTIONS = ('nominal', *REFERENCES)
FINE_BINS = np.arange(len(XB)-1)*(len(TP)-1)


def mass_limits(windows):
    return np.array([(row['mass_low'], row['mass_high']) if row['active']
                     else (np.inf, -np.inf) for row in windows])


def scan(job):
    import uproot

    name, path, tree, windows, limits, runs, metadata = job
    states, records = states_for(name, runs, metadata, unpolarized=name.endswith('_C'))
    branches = list(dict.fromkeys([*BRANCHES, *FIT_BRANCHES]))
    pieces = []
    print(f'Scanning {name}', flush=True)
    with uproot.open(path) as root:
        for arrays in root[tree].iterate(branches, step_size='64 MB', library='np'):
            ids, fine, mass = mass_candidates(arrays, name, windows)
            masks = {label: (mass >= edges[fine, 0]) & (mass <= edges[fine, 1])
                     for label, edges in limits.items()}
            keep = np.logical_or.reduce(list(masks.values()))
            if keep.any():
                pieces.append(fit_events(arrays, ids[keep], fine[keep], records, name,
                                         **{label: mask[keep] for label, mask in masks.items()}))
    events = {key: np.concatenate([chunk[key] for chunk in pieces])
              for key in pieces[0]} if pieces else {}
    print(f'{name}: {len(events.get("bin", [])):,} combinations in any window', flush=True)
    return name, dict(events=events, states=states)


def read_rgb(job):
    name, registry, metadata = job
    group, _ = read_selected_group(name, registry, metadata, unpolarized=True)
    events = group['events']
    keep = np.isin(events['bin'], FINE_BINS+1)
    if name == 'RGB_fall2019_D2':
        keep &= (events['runnum'] < 11284) | (events['runnum'] > 11300)
    group = restrict(group, keep)
    group['events']['nominal'] = np.ones(np.count_nonzero(keep), dtype=bool)
    return name, group


def summarize(groups):
    rgb_groups = [groups[name] for name in TARGETS['D2']]
    rgb = fit_selection(rgb_groups, 'nominal')
    rgb_value = rgb['values'][2]
    rgb_cov = paired_covariance(rgb_groups, {'nominal': rgb}, ('nominal',))
    rgb_stat = float(np.sqrt(rgb_cov[0, 0]))
    results = {}
    for target in ('C', 'ND3'):
        samples = [groups[name] for name in TARGETS[target]]
        fits = {label: fit_selection(samples, label) for label in SELECTIONS}
        cov = paired_covariance(samples, fits, SELECTIONS)
        results[target] = dict(covariance=cov.tolist(), windows={})
        for idx, label in enumerate(SELECTIONS):
            value = fits[label]['values'][2]
            shift_stat = np.sqrt(max(0., cov[idx, idx] + cov[0, 0] - 2*cov[idx, 0]))
            overlap = sum(int(np.count_nonzero(g['events'][label] & g['events']['nominal']))
                          for g in samples if g['events'])
            results[target]['windows'][label] = dict(
                fit=fits[label], value=value, stat=float(np.sqrt(cov[idx, idx])),
                combinations=fits[label]['events'], overlap_with_nominal=overlap,
                added=fits[label]['events']-overlap, dropped=fits['nominal']['events']-overlap,
                gap=value-rgb_value, gap_stat=float(np.hypot(np.sqrt(cov[idx, idx]), rgb_stat)),
                gap_shift=value-fits['nominal']['values'][2], gap_shift_stat=float(shift_stat))
    return dict(fit=rgb, value=rgb_value, stat=rgb_stat, combinations=rgb['events']), results


def render(output, rgb, results):
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), layout='constrained')
    x = np.arange(len(SELECTIONS))
    left.axhspan(rgb['value']-rgb['stat'], rgb['value']+rgb['stat'],
                 color=STYLES['D2'][1], alpha=.15)
    left.axhline(rgb['value'], color=STYLES['D2'][1], lw=1, label='Nominal RGB D₂')
    for offset, (target, sample) in zip((-.09, .09), results.items()):
        label, color = STYLES[target]
        rows = [sample['windows'][key] for key in SELECTIONS]
        left.errorbar(x+offset, [r['value'] for r in rows], [r['stat'] for r in rows],
                      fmt='o', color=color, capsize=3, label=label)
        right.errorbar(x[1:]+offset, [r['gap_shift'] for r in rows[1:]],
                       [r['gap_shift_stat'] for r in rows[1:]],
                       fmt='o', color=color, capsize=3)
    left.set(xticks=x, xticklabels=('Nominal', 'Sp19 RGB', 'Fa19 RGB', 'Sp20 RGB'),
             ylabel=r'Effective $F_{LU}^{\sin\phi}/F_{UU}$')
    left.legend(fontsize=9)
    right.axhline(0, color='.6', lw=1)
    right.set(xticks=x[1:], xticklabels=('Sp19 RGB', 'Fa19 RGB', 'Sp20 RGB'),
              ylabel='Change in RGC − RGB gap')
    fig.suptitle(rf'RGC missing-mass windows, ${TP[0]:.2f}\leq -t^\prime<{TP[1]:.2f}$ GeV$^2$')
    fig.savefig(output/'rgb_mass_window_lu.png', dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers', type=int, default=12)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Require at least one worker')
    import uproot

    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json',
                                    verify_files=False)
    selection = ChannelSelection(registry['cut_file'])
    config = json.loads((BASE/'imports/datasets.json').read_text())
    tree, paths = resolve_inputs(args.source, None, config)
    metadata = read_rows(args.run_info)
    windows = {name: selection.groups[selection.group(name)]['bins'] for name in paths}
    reference_limits = {label: mass_limits(windows[name]) for label, name in REFERENCES.items()}
    if not all(np.isfinite(edges[FINE_BINS]).all() for edges in reference_limits.values()):
        raise ValueError('An RGB reference window is missing in the lowest −t′ bin')
    jobs = []
    for name in (*TARGETS['C'], *TARGETS['ND3']):
        with uproot.open(registry['files'][name]['path']) as root:
            report = json.loads(str(root['selection_manifest']))
        if report['partial'] or report['cutset_id'] != registry['cutset_id']:
            raise ValueError(f'{name}: incomplete or mismatched selected export')
        limits = dict(nominal=mass_limits(windows[name]), **reference_limits)
        jobs.append((name, paths[name], tree, windows[name], limits,
                     sorted(map(int, report['runs'])), metadata))
    rgb_jobs = [(name, registry, metadata) for name in TARGETS['D2']]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs)+len(rgb_jobs))) as pool:
        rgc = [pool.submit(scan, job) for job in jobs]
        groups = dict(pool.map(read_rgb, rgb_jobs))
        groups.update(future.result() for future in rgc)
    rgb, results = summarize(groups)
    output = study_dir(args.output, 'missing_mass_shoulder')
    save(output/'rgb_mass_window_lu.json', dict(
        cutset_id=registry['cutset_id'], minus_tprime=TP[:2].tolist(), xB=XB.tolist(),
        primary_reference='spring2019', selections=list(SELECTIONS),
        reference_windows={label: edges[FINE_BINS].tolist()
                           for label, edges in reference_limits.items()},
        fine_bins=(FINE_BINS+1).tolist(), rgb_baseline=rgb, rgc=results,
        fit_model='Effective LU only, with UU, UL and LL fixed to zero.',
        uncertainty='Paired statistical covariance clustered by run and event. RGB baseline held fixed in shifts.'))
    render(output, rgb, results)
    for target, sample in results.items():
        for label, row in sample['windows'].items():
            print(f'{target} {label} gap {row["gap"]:+.4f} ± {row["gap_stat"]:.4f}, '
                  f'shift {row["gap_shift"]:+.4f} ± {row["gap_shift_stat"]:.4f}')
    print(f'RGB-window comparison saved in {output.resolve()}', flush=True)


if __name__ == '__main__':
    main()
