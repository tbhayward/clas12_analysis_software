#!/usr/bin/env python3
"""Compare nominal, back-to-back, and acoplanar samples on the selected cache."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from run_final_release import BASE, PERIODS, fit, load, replica_bin, save, slices
from inputs import read_rows
from selection import load_selected_inputs

FRACTIONS = (.90, .68)


def acoplanarity(phi1, phi2):
    return np.abs(np.degrees((phi1-phi2) % (2*np.pi)-np.pi))


def read_angles(registry, name):
    import uproot

    with uproot.open(registry['files'][name]['path']) as root:
        a = root[registry['tree']].arrays(
            ['analysis_bin', 'runnum', 'evnum', 'phi1', 'phi2'], library='np')
    a['acoplanarity'] = acoplanarity(a['phi1'], a['phi2'])
    if (not np.isfinite(a['acoplanarity']).all()
            or np.any((a['analysis_bin'] < 1) | (a['analysis_bin'] > 24))):
        raise ValueError(f'{name}: invalid selected angle or bin')
    return a


def calibrate(angles, coverage):
    widths = []
    for bin_number in range(1, 25):
        values = np.concatenate([a['acoplanarity'][a['analysis_bin'] == bin_number]
                                 for a in angles.values()])
        if not len(values):
            raise ValueError(f'No RGB calibration entries in bin {bin_number}')
        widths.append(float(np.quantile(values, coverage, method='higher')))
    return np.asarray(widths)


def dilution_job(job):
    try:
        row, _ = replica_bin(job)
        return row
    except RuntimeError as exc:
        return dict(bin=job[1]+1, status='unavailable', reason=str(exc))


def run_fit(groups, names, ids, dilution):
    if dilution is None:
        return dict(status='unavailable', reason='No usable subset dilution')
    try:
        sample = slices(groups, names, ids)
    except ValueError as exc:
        return dict(status='unavailable', reason=str(exc))
    return fit(sample, dilution, fixed_uu=(0., 0.))


def extract(groups, counts, material, projections, replicas, pool):
    results = {}
    for axis, (members, _) in projections.items():
        inputs = [dict(item, selected_counts=[sum(counts[item['dataset']][i-1] for i in ids)
                                             for ids in members]) for item in material]
        jobs = [(dict(inputs=inputs), i, replicas, 20261128) for i in range(len(members))]
        dilution = list(pool.map(dilution_job, jobs))
        results[axis] = []
        for i, (ids, df) in enumerate(zip(members, dilution), 1):
            factor = (df['df'], df['stat_std']) if 0 < df.get('df', 0) < 1 else None
            results[axis].append(dict(bin=i, dilution=df,
                                      RGB=run_fit(groups, PERIODS[:3], ids, (1., 0.)),
                                      RGC=run_fit(groups, PERIODS[3:], ids, factor)))
    return results


def render(directory, projections, nominal, studies):
    import matplotlib.pyplot as plt

    for label, study in studies.items():
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout='constrained', sharey=True)
        for col, (axis, (_, edges)) in enumerate(projections.items()):
            centers = (np.asarray(edges[:-1])+edges[1:])/2
            for row, scope in enumerate(('RGB', 'RGC')):
                ax = axes[row, col]
                for name, fits, marker, offset in (
                    ('Nominal', nominal[axis][scope], 'o', 0.),
                    ('Core', [r[scope] for r in study['core'][axis]], 's', -.014),
                    ('Tail', [r[scope] for r in study['tail'][axis]], '^', .014),
                ):
                    points = [(i, r) for i, r in enumerate(fits) if r['status']=='valid']
                    ax.errorbar([centers[i]+offset for i, _ in points],
                                [r['values'][2] for _, r in points],
                                yerr=[r['errors'][2] for _, r in points],
                                fmt=marker, capsize=3, label=name)
                ax.axhline(0, color='.7', lw=1)
                ax.set(title=scope, xlim=(.1,.6) if axis=='xB' else (0,1.2),
                       xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
                ax.legend(fontsize=8)
        fig.supylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
        fig.suptitle(f'Trento window calibrated to {label} RGB coverage')
        fig.savefig(directory/f'trento_core_tail_{label}.png', dpi=300)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--replicas', type=int, default=2000)
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    args = parser.parse_args()
    if args.workers < 1 or args.replicas < 2:
        parser.error('Require positive workers and at least two replicas')
    registry_path = args.source/'channel_selection/selected_inputs.json'
    registry = load_selected_inputs(registry_path)
    groups, _, _, identity = load(registry_path, args.run_info,
                                  args.source/'dilution_factor/joint_period_method1.json',
                                  BASE/'channel_selection')
    provenance = json.loads((args.output/'provenance.json').read_text())
    material = json.loads((args.source/'dilution_factor/method1.json').read_text())
    if identity != provenance['identity'] or registry['cutset_id'] != material['cutset_id']:
        raise ValueError('Nominal release, selected events, and material counts disagree')
    projections = provenance['projections']
    nominal_rgb = json.loads((args.output/'internal/target_comparison/rgb_projected_fits.json').read_text())
    nominal = {axis: dict(RGB=nominal_rgb[axis], RGC=json.loads(
        (args.output/f'fits_{axis}.json').read_text())) for axis in projections}
    material_counts = {r['dataset']: r['selected_counts'] for r in material['inputs']}
    angles = {name: read_angles(registry, name) for name in dict.fromkeys([*PERIODS, *material_counts])}
    for name, a in angles.items():
        if name in groups:
            for branch, key in [('analysis_bin','bin'), ('runnum','runnum'), ('evnum','evnum')]:
                if not np.array_equal(a[branch], groups[name]['events'][key]):
                    raise ValueError(f'{name}: angle inputs disagree with fit event order')
        if name in material_counts and counts_by_bin(a['analysis_bin']) != material_counts[name]:
            raise ValueError(f'{name}: nominal yield disagrees with material counts')
    directory = args.output/'internal/trento_selection'
    directory.mkdir(parents=True, exist_ok=True)
    studies = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for fraction in FRACTIONS:
            label = f'{fraction:.0%}'
            print(f'Fitting Trento subsets at {label} RGB coverage', flush=True)
            width = calibrate({n: angles[n] for n in PERIODS[:3]}, fraction)
            masks = {n: a['acoplanarity'] <= width[a['analysis_bin']-1] for n, a in angles.items()}
            study = dict(width_degrees=width.tolist(), counts={},
                         nominal_rgb_low_t=nominal['minus_tprime']['RGB'][0])
            for subset, core in [('core', True), ('tail', False)]:
                keep = {n: mask if core else ~mask for n, mask in masks.items()}
                counts = {n: counts_by_bin(a['analysis_bin'][keep[n]]) for n, a in angles.items()}
                study['counts'][subset] = counts
                selected = {n: dict(events={k: v[keep[n]] for k, v in g['events'].items()},
                                    states=g['states']) for n, g in groups.items()}
                study[subset] = extract(selected, counts, material['inputs'], projections,
                                        args.replicas, pool)
            studies[label] = study
    save(directory/'trento_core_tail.json', dict(cutset_id=identity['cutset_id'],
         projections=projections, nominal=nominal, studies=studies))
    render(directory, projections, nominal, studies)
    write_summary(directory, studies)


def counts_by_bin(bins):
    return np.bincount(bins, minlength=25)[1:25].tolist()


def write_summary(directory, studies):
    text = [
        '# Trento acoplanarity study', '',
        'The nominal cuts leave broader proton–pion acoplanarity in RGC ND₃ and carbon than in RGB D₂. '
        'We test whether the beam-spin difference is concentrated among combinations with poor transverse balance.',
        '',
        'The π⁺ topology detects a pion and reconstructs the neutron from missing momentum. '
        'The π⁻ topology detects both hadrons, so the proton–pion angle gives a directly measured balance check.',
        '',
        'The window is centered on 180° with a half-width from the pooled RGB empirical quantile in each fine bin. '
        'The same window is applied to RGB, ND₃, and every RGC dilution control. '
        'The tail is the complement of the core within the nominal sample. '
        'Each RGC subset uses its own dilution fit with the original run charge exposure.', '',
        '| RGB coverage | Target | Core retention, lowest −t′ | Core retention, all bins |',
        '|---|---|---:|---:|',
    ]
    for label, study in studies.items():
        for target, names in [('RGB D₂', PERIODS[:3]), ('RGC ND₃', PERIODS[3:]),
                              ('RGC carbon', [n for n in study['counts']['core'] if n.endswith('_C')])]:
            core = np.sum([study['counts']['core'][n] for n in names], axis=0)
            total = core + np.sum([study['counts']['tail'][n] for n in names], axis=0)
            text.append(f'| {label} | {target} | {core[::6].sum()/total[::6].sum():.1%} '
                        f'| {core.sum()/total.sum():.1%} |')
    text.extend(['', 'Compare the core with the tail and check the shift relative to nominal for each run group. '
                 'The nominal sample overlaps both subsets, so its statistical error cannot be added in quadrature '
                 'with either subset error to assess the shift.'])
    text.extend(['', '| RGB coverage | Lowest −t′ comparison | RGC minus RGB |',
                 '|---|---|---:|'])
    for label, study in studies.items():
        core = study['core']['minus_tprime'][0]
        tail = study['tail']['minus_tprime'][0]
        for description, rgb, rgc in (
            ('Shared core', core['RGB'], core['RGC']),
            ('Shared tail', tail['RGB'], tail['RGC']),
            ('RGC-only core', study['nominal_rgb_low_t'], core['RGC']),
        ):
            gap = 'Unavailable'
            if rgb['status'] == rgc['status'] == 'valid':
                gap = f"{rgc['values'][2]-rgb['values'][2]:+.4f}"
            text.append(f'| {label} | {description} | {gap} |')
    (directory/'study_summary.md').write_text('\n'.join(text)+'\n')


if __name__ == '__main__':
    main()
