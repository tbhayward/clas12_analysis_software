#!/usr/bin/env python3
"""Refit the lowest −t′ bin with the nominal and RGB-calibrated angular selections."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, save, study_dir
from inputs import read_rows, states_for, validate_target_polarization
from kinematics import BRANCHES, TP, XB
from likelihood import fit
from loose_bsa import TARGETS, resolve_inputs
from lu_background_checks import restrict
from opening_angle_z import STYLES, angular_candidates, cut_limits
from selection import ChannelSelection, load_selected_inputs
import numpy as np

FINE_BINS = np.arange(len(XB)-1) * (len(TP)-1)
SELECTIONS = ('theta', 'opening', 'both')
LABELS = ('Polar angle', 'Opening angle', 'Both cuts')
FIT_BRANCHES = ('runnum', 'evnum', 'phi2', 'helicity', 'beam_pol', 'target_pol',
                'DepA', 'DepB', 'DepC', 'DepV', 'DepW')


def fit_events(arrays, ids, fine, records, name, **selections):
    values = {key: arrays[key][ids] for key in FIT_BRANCHES}
    if (not all(np.isfinite(v).all() for v in values.values())
            or np.any(values['DepA'] <= 0)
            or not np.isin(values['helicity'], [-1, 1]).all()
            or np.any((values['phi2'] < 0) | (values['phi2'] > 2*np.pi+1e-8))):
        raise ValueError(f'{name}: invalid fit input')
    runs, index = np.unique(values['runnum'], return_inverse=True)
    states = [records[int(run)] for run in runs]
    pb = np.array([state['pb'] for state in states])[index]
    pt = np.array([state['pt'] for state in states])[index]
    qp = np.array([state['q_plus'] for state in states])[index]
    qm = np.array([state['q_minus'] for state in states])[index]
    validate_target_polarization(name, values['runnum'], values['target_pol'], pt)
    if (not np.allclose(pb, values['beam_pol'], atol=1e-8, rtol=0)
            or np.any(np.where(values['helicity'] > 0, qp, qm) <= 0)):
        raise ValueError(f'{name}: event disagrees with polarization or exposure metadata')
    return dict(bin=fine, **selections,
                runnum=values['runnum'], evnum=values['evnum'], phi=values['phi2'],
                h=values['helicity'], pb=pb, pt=pt,
                **{f'r{k.lower()}': values[f'Dep{k}']/values['DepA'] for k in 'BCVW'})


def scan(job):
    import uproot

    name, path, tree, windows, thresholds, runs, metadata = job
    if name == 'RGB_fall2019_D2':
        runs = [run for run in runs if not 11284 <= run <= 11300]
    states, records = states_for(name, runs, metadata, unpolarized=not name.endswith('_ND3'))
    limits = {cut: cut_limits(windows, cut) for cut in ('mass', 'momentum', 'angle')}
    branches = list(dict.fromkeys([*BRANCHES, *FIT_BRANCHES]))
    pieces = []
    print(f'Scanning {name}', flush=True)
    with uproot.open(path) as root:
        for arrays in root[tree].iterate(branches, step_size='64 MB', library='np'):
            ids, fine, theta, _, angles = angular_candidates(arrays, name, limits, FINE_BINS)
            opening = angles['cone'] <= thresholds[fine]
            union = theta | opening
            if union.any():
                pieces.append(fit_events(arrays, ids[union], fine[union], records, name,
                                         theta=theta[union], opening=opening[union],
                                         both=(theta & opening)[union]))
    events = {key: np.concatenate([chunk[key] for chunk in pieces]) for key in pieces[0]} if pieces else {}
    print(f'{name}: {len(events.get("bin", [])):,} combinations in either selection', flush=True)
    return name, dict(events=events, states=states)


def fit_selection(groups, selection):
    sample = [restrict(group, group['events'][selection]) for group in groups
              if group['events'] and group['events'][selection].any()]
    result = fit(sample, (1., 0.), lu_only=True) if sample else dict(status='empty')
    if result['status'] != 'valid':
        raise ValueError(f'{selection}: cannot obtain a valid LU fit ({result["status"]})')
    return result


def paired_covariance(groups, results, selections=SELECTIONS):
    """Event-clustered score covariance for overlapping LU-only fits."""
    meat = np.zeros((len(selections), len(selections)))
    information = np.zeros(len(selections))
    for group in groups:
        events, states = group['events'], group['states']
        if not events:
            continue
        _, clusters = np.unique(np.rec.fromarrays([events['runnum'], events['evnum']]),
                                return_inverse=True)
        sensitivity = events['rw'] * np.sin(events['phi'])
        observed = sensitivity * events['h'] * events['pb']
        average = sensitivity * np.average(states[:, 1], weights=states[:, 0])
        scores = []
        for i, selection in enumerate(selections):
            mask = events[selection]
            beta = results[selection]['values'][2]
            a = observed[mask]/(1 + beta*observed[mask])
            b = average[mask]/(1 + beta*average[mask])
            information[i] += np.sum(a*a - b*b)
            scores.append(np.bincount(clusters[mask], weights=a-b, minlength=clusters.max()+1))
        scores = np.stack(scores)
        meat += scores @ scores.T
    if np.any(information <= 0):
        raise ValueError('Nonpositive observed information for a paired fit')
    return meat / np.outer(information, information)


def shift(values, covariance):
    contrast = np.array([-1., 1., 0.])
    return dict(value=float(contrast @ values),
                stat=float(np.sqrt(max(0., contrast @ covariance @ contrast))))


def summarize(groups, calibration_rows):
    targets, gaps = {}, {}
    for target, names in TARGETS.items():
        samples = [groups[name] for name in names]
        counts = []
        for row in calibration_rows:
            fine = row['bin'] - 1
            per_bin = [group['events'] for group in samples if group['events']]
            totals = {cut: sum(int(np.count_nonzero(e[cut] & (e['bin'] == fine))) for e in per_bin)
                      for cut in SELECTIONS}
            saved = row['targets'][target]
            expected = dict(theta=saved['counts']['theta'], opening=saved['counts']['opening'],
                            both=saved['overlap'])
            if totals != expected:
                raise ValueError(f'{target} bin {fine+1}: angular counts {totals} differ from {expected}')
            counts.append(dict(bin=fine+1, **totals))
        fits = {cut: fit_selection(samples, cut) for cut in SELECTIONS}
        covariance = paired_covariance(samples, fits)
        values = [fits[cut]['values'][2] for cut in SELECTIONS]
        targets[target] = dict(counts=counts, fits=fits, values=values,
                               covariance=covariance.tolist(), shift=shift(values, covariance))
    for target in ('C', 'ND3'):
        values = np.subtract(targets[target]['values'], targets['D2']['values'])
        covariance = np.add(targets[target]['covariance'], targets['D2']['covariance'])
        gaps[target] = dict(values=values.tolist(), covariance=covariance.tolist(),
                            shift=shift(values, covariance))
    return targets, gaps


def render(output, targets, gaps):
    import matplotlib.pyplot as plt

    fig, (absolute, difference) = plt.subplots(1, 2, figsize=(10, 4.5), layout='constrained')
    for ax, rows in ((absolute, targets), (difference, gaps)):
        for offset, (target, row) in zip(np.linspace(-.10, .10, len(rows)), rows.items()):
            label, color = STYLES[target]
            if ax is difference:
                label += ' − RGB D₂'
            ax.errorbar(np.arange(len(SELECTIONS))+offset, row['values'],
                        yerr=np.sqrt(np.diag(row['covariance'])), fmt='o', color=color,
                        capsize=3, label=label)
        ax.axhline(0, color='.65', lw=1)
        ax.set(xticks=np.arange(len(SELECTIONS)), xticklabels=LABELS, xlim=(-.4, 2.4))
        ax.legend()
    absolute.set_ylabel(r'Effective $F_{LU}^{\sin\phi}/F_{UU}$')
    difference.set_ylabel(r'Difference in effective $F_{LU}^{\sin\phi}/F_{UU}$')
    fig.suptitle(rf'${TP[0]:.2f}\leq -t^\prime<{TP[1]:.2f}$ GeV$^2$')
    fig.savefig(output/'opening_angle_lu.png', dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--calibration', type=Path, help='Defaults to the angular-study JSON under --output')
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers', type=int, default=12)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Require at least one worker')
    import uproot

    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json',
                                    verify_files=False)
    selection = ChannelSelection(registry['cut_file'])
    output = study_dir(args.output, 'opening_angle_z')
    calibration = args.calibration or output/'opening_angle_z.json'
    saved = json.loads(calibration.read_text())
    if saved['cutset_id'] != registry['cutset_id']:
        raise ValueError('Opening-angle calibration and nominal export use different cut sets')
    rows = {row['bin']: row for row in saved['bins']}
    calibration_rows = [rows[i+1] for i in FINE_BINS]
    thresholds = np.full((len(XB)-1)*(len(TP)-1), np.nan)
    thresholds[FINE_BINS] = [row['opening_angle_max_deg'] for row in calibration_rows]
    if not np.all(np.isfinite(thresholds[FINE_BINS]) & (thresholds[FINE_BINS] >= 0)):
        raise ValueError('Missing or invalid opening-angle threshold in the lowest −t′ bin')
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
        jobs.append((name, path, tree, windows, thresholds, sorted(map(int, report['runs'])), metadata))
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        groups = dict(pool.map(scan, jobs))
    targets, gaps = summarize(groups, calibration_rows)
    save(output/'opening_angle_lu.json', dict(
        cutset_id=registry['cutset_id'], calibration=str(calibration.resolve()),
        minus_tprime=TP[:2].tolist(), selections=list(SELECTIONS),
        thresholds_deg={row['bin']: row['opening_angle_max_deg'] for row in calibration_rows},
        fit_model='Effective LU only. UU, UL and LL terms fixed to zero in all selections.',
        uncertainty='Paired score covariance clustered by run and event within each period. '
                    'Target samples are independent and the saved RGB thresholds are fixed.',
        targets=targets, rgc_minus_rgb=gaps))
    render(output, targets, gaps)
    print(f'Opening-angle LU results saved in {output.resolve()}', flush=True)


if __name__ == '__main__':
    main()
