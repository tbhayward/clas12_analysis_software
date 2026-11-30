#!/usr/bin/env python3
"""Test single-spin offsets using nominal selected events and charge states."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, PERIODS, load, save, slices, study_dir
from inputs import NMR_CORRECTED_ND3_RUNS, read_rows, states_for
from likelihood import NAMES, basis, fit

import matplotlib.pyplot as plt
import numpy as np
from iminuit import Minuit
from scipy.stats import chi2


RGB, RGC = PERIODS[:3], PERIODS[3:]
LABELS = dict(zip(PERIODS, ('RGB Sp19', 'RGB Fa19', 'RGB Sp20', 'RGC Su22', 'RGC Fa22', 'RGC Sp23')))
FA22 = 'RGC_fall2022_ND3'
FA22_PARTS = ('RGC_fall2022_pre_flip', 'RGC_fall2022_post_flip')
LABELS.update(zip(FA22_PARTS, ('RGC Fa22 pre-flip', 'RGC Fa22 post-flip')))
AXIS_LABELS = {'xB': r'$x_B$', 'minus_tprime': r"$-t'$ (GeV$^2$)"}


class OffsetLikelihood:
    """Use the nominal angular basis and add helicity and target-sign terms."""

    def __init__(self, samples, target):
        self.groups = []
        self.nphysics = 5 if target else 1
        self.noffsets = 2 if target else 1
        self.npar = self.nphysics + self.noffsets * len(samples)
        for sample in samples:
            events, states = sample['events'], sample['states']
            sig = states[:, 1:]
            signs = np.sign(sig[:, :self.noffsets])
            weights = states[:, 0] / states[:, 0].sum()
            angles = [events[key] for key in ('phi', 'rb', 'rc', 'rv', 'rw')]
            hb = events['h'] * events['pb']
            pt = events['pt']
            keep = slice(2, 2 + self.nphysics)
            observed = basis(*angles, hb, pt, hb * pt)[:, keep]
            averaged = basis(*angles, *(weights @ sig))[:, keep]
            observed_sign = np.column_stack([events['h'], np.sign(pt)])[:, :self.noffsets]
            average_sign = weights @ signs
            observed = np.column_stack([observed, observed_sign])
            averaged = np.column_stack([averaged, np.broadcast_to(average_sign, observed_sign.shape)])
            # The physical contribution for any allowed state is linear in
            # (h Pb, Pt, h Pb Pt). Store just the three kinematic factors.
            phi, rb, rc, rv, rw = angles
            kinematics = np.stack([rw * np.sin(phi), rv * np.sin(phi),
                                  rb * np.sin(2 * phi), rc, rw * np.cos(phi)])[:self.nphysics]
            allowed = np.unique(np.column_stack([sig, signs]), axis=0)
            self.groups.append((observed, averaged, kinematics, allowed))

    def evaluate(self, beta, gradient=False):
        cost = 0.
        derivative = np.zeros(self.npar) if gradient else None
        for i, (observed, averaged, kinematics, allowed) in enumerate(self.groups):
            start = self.nphysics + i * self.noffsets
            slot = slice(start, start + self.noffsets)
            angular = beta[:self.nphysics]
            offsets = beta[slot]
            if self.nphysics == 1:
                physical = allowed[:, :1] @ (angular[:, None] * kinematics)
            else:
                parts = angular[:, None] * kinematics
                physical = allowed[:, :3] @ np.stack([parts[0], parts[1]+parts[2], parts[3]+parts[4]])
            if np.min(physical + (allowed[:, 3:] @ offsets)[:, None]) <= -1 + 1e-10:
                return np.zeros(self.npar) if gradient else 1e30
            params = np.r_[angular, offsets]
            n = 1 + observed @ params
            d = 1 + averaged @ params
            if gradient:
                local = averaged.T @ (1/d) - observed.T @ (1/n)
                derivative[:self.nphysics] += local[:self.nphysics]
                derivative[slot] = local[self.nphysics:]
            else:
                cost += np.log(d).sum() - np.log(n).sum()
        return derivative if gradient else float(cost)

    def __call__(self, *beta):
        return self.evaluate(np.asarray(beta))

    def gradient(self, *beta):
        return self.evaluate(np.asarray(beta), gradient=True)


def offset_fit(samples, names, df, baseline):
    target = names[0].startswith('RGC')
    cost = OffsetLikelihood(samples, target)
    n = cost.nphysics
    offset_names = [f'{observable}_offset:{period}' for period in names
                    for observable in (('LU', 'UL') if target else ('LU',))]
    parameters = NAMES[2:2+n] + offset_names
    seed = np.r_[baseline['diluted_values'][2:2+n], np.zeros(len(offset_names))]
    np.testing.assert_allclose(cost(*seed), baseline['nll'], atol=1e-7, rtol=0)
    m = Minuit(cost, *seed, name=parameters, grad=cost.gradient)
    m.errordef = .5
    m.migrad(ncall=4000)
    m.hesse()
    if not (m.valid and m.accurate and m.fval <= baseline['nll'] + 1e-6):
        m.values = seed
        m.simplex(ncall=2000)
        m.strategy = 2
        m.migrad(ncall=6000)
        m.hesse()
    if m.covariance is None or not (m.valid and m.accurate and m.fval <= baseline['nll'] + 1e-6):
        raise RuntimeError(f'Invalid offset fit for {names}: {m.fmin}')
    values = np.array(m.values)
    statistical_cov = np.asarray(m.covariance)
    jacobian = np.ones(len(values))
    derivative = np.zeros(len(values))
    if target:
        jacobian[1:n] = 1/df[0]
        derivative[1:n] = -values[1:n]/df[0]**2
    physical_cov = statistical_cov * np.outer(jacobian, jacobian)
    covariance = physical_cov + df[1]**2 * np.outer(derivative, derivative)
    lr = max(0., 2 * (baseline['nll'] - m.fval))
    return dict(names=parameters, values=(jacobian * values).tolist(),
                errors=np.sqrt(np.diag(covariance)).tolist(),
                fit_errors=np.sqrt(np.diag(physical_cov)).tolist(), covariance=covariance.tolist(),
                nll=float(m.fval), offset_lrt=dict(chi2=lr, ndf=len(offset_names),
                                                  p=float(chi2.sf(lr, len(offset_names)))))


def nominal_fit(job):
    axis, bin_number, members, scope, _, samples, df = job
    nominal = fit(samples, df, fixed_uu=(0., 0.))
    if nominal['status'] != 'valid':
        raise RuntimeError(f'Invalid nominal fit for {scope} {axis} bin {bin_number}')
    fit_errors = np.sqrt(np.diag(nominal['diluted_covariance']))[2:]
    fit_errors[1:] /= df[0]
    fixed = dict(names=nominal['names'][2:], values=nominal['values'][2:],
                 errors=nominal['errors'][2:], fit_errors=fit_errors.tolist(), nll=nominal['nll'])
    row = dict(axis=axis, bin=bin_number, fine_bins=members, scope=scope,
               events=nominal['events'], fixed=fixed)
    return row, nominal


def nominal_period_fit(job):
    row, _ = nominal_fit(job)
    return row


def paired_fit(job):
    _, _, _, _, names, samples, df = job
    row, nominal = nominal_fit(job)
    floated = offset_fit(samples, names, df, nominal)
    fixed = row['fixed']
    shifts = {name: floated['values'][i]-fixed['values'][i] for i, name in enumerate(fixed['names'])}
    return dict(row, floated=floated, shifts=shifts)


def period_compatibility(results, axis, variant, periods, observables):
    comparison = {}
    for observable in observables:
        statistic = 0.
        for bin_number in range(1, 5):
            rows = [results[axis, bin_number, period][variant] for period in periods]
            ix = [row['names'].index(observable) for row in rows]
            values = np.array([r['values'][i] for r, i in zip(rows, ix)])
            weights = 1 / np.array([r['fit_errors'][i] for r, i in zip(rows, ix)])**2
            statistic += np.sum(weights * (values - np.average(values, weights=weights))**2)
        ndf = 4 * (len(periods) - 1)
        comparison[observable] = dict(chi2=float(statistic), ndf=ndf, p=float(chi2.sf(statistic, ndf)))
    return comparison


def draw(directory, results, projections, scopes, observables, filename, comparisons=None):
    fig, axes = plt.subplots(len(observables)*2, 2, squeeze=False, sharex='col',
                             figsize=(9, 2.8*len(observables)*2), layout='constrained')
    for col, (axis, (_, edges)) in enumerate(projections.items()):
        centers = (np.array(edges[1:]) + edges[:-1])/2
        step = .045 * min(np.diff(edges))
        for row, observable in enumerate(observables):
            for offset, variant in enumerate(('fixed', 'floated')):
                ax = axes[2*row+offset, col]
                ax.axhline(0, color='.7', lw=1)
                for i, scope in enumerate(scopes):
                    series = [results[axis, b, scope][variant] for b in range(1, 5)]
                    j = series[0]['names'].index(observable)
                    ax.errorbar(centers + (i - (len(scopes)-1)/2)*step,
                                [r['values'][j] for r in series], yerr=[r['errors'][j] for r in series],
                                marker=['s', 'o', '^', 'D'][i], linestyle='none', capsize=3,
                                label=LABELS.get(scope, scope))
                title = 'Offsets fixed to zero' if variant == 'fixed' else 'Offsets free'
                if comparisons is not None:
                    entry = comparisons[axis][variant][observable]
                    title += rf"  ($\chi^2/\mathrm{{ndf}}={entry['chi2']:.1f}/{entry['ndf']}$, $p={entry['p']:.2g}$)"
                ax.set_title(title, loc='left', fontsize=10)
                if col == 0:
                    ax.set_ylabel(observables[observable])
                if row == len(observables)-1 and offset == 1:
                    ax.set_xlabel(AXIS_LABELS[axis])
                if row == 0 and col == 0 and offset == 0:
                    ax.legend(fontsize=9)
    for row in range(len(observables)):
        low = min(ax.get_ylim()[0] for ax in axes[2*row:2*row+2].flat)
        high = max(ax.get_ylim()[1] for ax in axes[2*row:2*row+2].flat)
        for ax in axes[2*row:2*row+2].flat:
            ax.set_ylim(low, high)
    fig.savefig(directory/filename, dpi=230)
    plt.close(fig)



def split_fall2022(groups, audit, run_info):
    """Partition source runs and selected events at the solenoid flip."""
    rows = read_rows(run_info)
    runs = np.asarray(audit[FA22]['source_run_numbers'])
    events = groups[FA22]['events']
    if np.any(runs == 17184):
        raise ValueError('Run 17184 falls between the two documented solenoid settings')
    summaries = {}
    for name, source_runs in zip(FA22_PARTS, (runs[runs <= 17183], runs[runs >= 17185])):
        keep = np.isin(events['runnum'], source_runs)
        if not len(source_runs) or not keep.any():
            raise ValueError(f'No selected Fall 2022 events or exposure for {name}')
        selected = {k: v[keep] for k, v in events.items()}
        states, records = states_for(FA22, source_runs, rows)
        groups[name] = dict(events=selected, states=states)
        charges = {}
        for sign, label in ((1, 'positive'), (-1, 'negative')):
            exposure = [r for r in records.values() if sign * r['pt'] > 0]
            plus = sum(r['q_plus'] for r in exposure)
            minus = sum(r['q_minus'] for r in exposure)
            if not exposure or plus <= 0 or minus <= 0:
                raise ValueError(f'{name}: missing charge for target sign {label}')
            ev = sign * selected['pt'] > 0
            charges[label] = dict(q_plus=plus, q_minus=minus, charge_asymmetry=(plus-minus)/(plus+minus),
                                  events_plus=int(np.sum(ev & (selected['h'] > 0))),
                                  events_minus=int(np.sum(ev & (selected['h'] < 0))))
        summaries[name] = dict(runs=source_runs.tolist(), selected_rows=int(keep.sum()), charge_by_target_sign=charges,
                               selected_rows_by_nmr_disagreement_run={
                                   str(run): int(np.count_nonzero(selected['runnum'] == run))
                                   for run in NMR_CORRECTED_ND3_RUNS if run in records})
    if sum(r['selected_rows'] for r in summaries.values()) != len(events['runnum']):
        raise ValueError('Fall 2022 split did not account for all selected events')
    return summaries


def fa22_differences(results, projections):
    comparisons = {}
    for axis, (bins, _) in projections.items():
        entries = []
        for bin_number in range(1, len(bins)+1):
            pre, post = (results[axis, bin_number, name]['fixed'] for name in FA22_PARTS)
            differences = {}
            for i, obs in enumerate(pre['names']):
                difference = post['values'][i] - pre['values'][i]
                stat = np.hypot(pre['fit_errors'][i], post['fit_errors'][i])
                differences[obs] = dict(post_minus_pre=difference, stat_at_fixed_dilution=float(stat))
            entries.append(dict(bin=bin_number, differences=differences))
        comparisons[axis] = entries
    return comparisons


SOLENOID_OBSERVABLES = {
    'LU_sin_phi': r'$F_{LU}^{\sin\phi}/F_{UU}$',
    'UL_lab_sin_phi': r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$',
    'UL_lab_sin_2phi': r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$',
    'LL_lab': r'$F_{LL,\mathrm{lab}}/F_{UU}$',
    'LL_lab_cos_phi': r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$',
}


def save_solenoid_comparison(out, results, projections, periods, split_audit, identity):
    checks = {axis: period_compatibility(results, axis, 'fixed', periods, SOLENOID_OBSERVABLES)
              for axis in projections}
    directory = study_dir(out, 'fa22_solenoid')
    save(directory/'fa22_solenoid.json',
         dict(identity=identity, projections=projections, fits=list(results.values()),
              rgc_period_compatibility=checks, fa22_charge_and_yield=split_audit,
              fa22_post_minus_pre=fa22_differences(results, projections)))

    plot_solenoid_comparison(directory, results, projections, periods, checks)
    print(f'Saved solenoid comparison in {directory}')


def plot_solenoid_comparison(directory, results, projections, periods, checks):
    observables = SOLENOID_OBSERVABLES
    fig, axes = plt.subplots(len(observables), 2, sharex='col', sharey='row', figsize=(9, 11),
                             layout='constrained')
    for col, (axis, (_, edges)) in enumerate(projections.items()):
        centers = (np.array(edges[1:]) + edges[:-1])/2
        step = .06 * min(np.diff(edges))
        for row, (obs, label) in enumerate(observables.items()):
            ax = axes[row, col]
            ax.axhline(0, color='.7', lw=1)
            limit = 1. if obs.startswith('LL_') else .4
            ax.set_ylim(-limit, limit)
            ax.set_yticks(np.linspace(-limit, limit, 5))
            for i, scope in enumerate(periods):
                fits = [results[axis, b, scope]['fixed'] for b in range(1, len(edges))]
                j = fits[0]['names'].index(obs)
                x = centers + (i-1.5)*step
                values = np.array([f['values'][j] for f in fits])
                errors = np.array([f['errors'][j] for f in fits])
                series = ax.errorbar(x, values, yerr=errors, marker=['s', 'o', 'D', '^'][i],
                                     linestyle='none', capsize=3, label=LABELS[scope])
                for mask, boundary, marker in ((values+errors > limit, limit, '^'),
                                               (values-errors < -limit, -limit, 'v')):
                    ax.plot(x[mask], np.full(mask.sum(), boundary*.94), marker=marker,
                            color=series.lines[0].get_color(), linestyle='none', ms=4)
            c = checks[axis][obs]
            ratio = c['chi2']/c['ndf']
            mantissa, exponent = f"{c['p']:.2e}".split('e')
            probability = f"{c['p']:.3g}" if c['p'] >= .001 else rf"{mantissa}\times10^{{{int(exponent)}}}"
            ax.set_title(rf"$\chi^2/\mathrm{{ndf}}={c['chi2']:.1f}/{c['ndf']}={ratio:.2f}$, $p={probability}$",
                         loc='left', fontsize=10)
            if col == 0:
                ax.set_ylabel(label)
        axes[-1, col].set_xlabel(AXIS_LABELS[axis])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=4, frameon=False, fontsize=9)
    fig.savefig(directory/'rgc_solenoid_comparison.png', dpi=230)
    plt.close(fig)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, help='Completed selection and dilution analysis')
    parser.add_argument('--output', required=True, type=Path, help='Existing preliminary release output')
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--split-fa22', action='store_true',
                        help='Separate Fall 2022 solenoid settings and their charge exposures')
    parser.add_argument('--replot-offsets', action='store_true', help='Redraw the saved offset comparison')
    parser.add_argument('--replot-fa22', action='store_true', help='Redraw the existing solenoid comparison')
    args = parser.parse_args()
    if args.replot_offsets:
        directory = args.output/'internal/single_spin_offsets'
        stored = json.loads((directory/'single_spin_offsets.json').read_text())
        fits = {(row['axis'], row['bin'], row['scope']): row for row in stored['fits']}
        draw(directory, fits, stored['projections'], ('RGB', 'RGC'),
             {'LU_sin_phi': SOLENOID_OBSERVABLES['LU_sin_phi']}, 'rgb_rgc_lu_offsets.png')
        target_labels = {name: SOLENOID_OBSERVABLES[name] for name in
                         ('UL_lab_sin_phi', 'UL_lab_sin_2phi')}
        draw(directory, fits, stored['projections'], RGC, target_labels,
             'rgc_ul_period_offsets.png', stored['rgc_target_period_compatibility'])
        return
    if args.replot_fa22:
        directory = args.output/'internal/fa22_solenoid'
        stored = json.loads((directory/'fa22_solenoid.json').read_text())
        fits = {(row['axis'], row['bin'], row['scope']): row for row in stored['fits']}
        periods = [RGC[0], *FA22_PARTS, RGC[2]]
        plot_solenoid_comparison(directory, fits, stored['projections'], periods,
                                 stored['rgc_period_compatibility'])
        return
    if args.source is None:
        parser.error('--source is required for fitting')
    if args.workers < 1:
        parser.error('--workers must be positive')

    source, out = args.source, args.output
    provenance = json.loads((out/'provenance.json').read_text())
    groups, _, audit, identity = load(source/'channel_selection/selected_inputs.json', args.run_info,
                                  source/'dilution_factor/joint_period_method1.json', BASE/'channel_selection')
    # The solenoid study refits all ratios and only reuses the binning and
    # spin-independent material dilution from this release.
    keys = ('cutset_id', 'dilution_sha256') if args.split_fa22 else (
        'cutset_id', 'metadata_sha256', 'dilution_sha256')
    for key in keys:
        if identity[key] != provenance['identity'][key]:
            raise ValueError(f'{key} differs from the saved release')
    projections = provenance['projections']
    rgc_periods = RGC
    split_audit = None
    if args.split_fa22:
        split_audit = split_fall2022(groups, audit, args.run_info)
        rgc_periods = [RGC[0], *FA22_PARTS, RGC[2]]
    scopes = {period: [period] for period in rgc_periods} if args.split_fa22 else {
        'RGB': RGB, 'RGC': RGC, **{period: [period] for period in PERIODS}}
    dilution_rows = {axis: json.loads((out/f'dilution_{axis}.json').read_text()) for axis in projections}
    # Submit all fits to one pool after reading the selected samples once.
    jobs = []
    for axis, (bins, edges) in projections.items():
        dilution = dilution_rows[axis]
        if dilution['edges'] != edges:
            raise ValueError(f'{axis}: dilution edges differ from release projection')
        factors = {d['bin']: (d['df'], d['stat_std']) for d in dilution['bins']}
        for b, members in enumerate(bins, 1):
            for scope, names in scopes.items():
                samples = [slices(groups, [name], members)[0] for name in names]
                jobs.append((axis, b, members, scope, names, samples, factors[b] if names[0].startswith('RGC') else (1., 0.)))
    results = {}
    worker = nominal_period_fit if args.split_fa22 else paired_fit
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(worker, jobs):
            results[row['axis'], row['bin'], row['scope']] = row
            print(row['axis'], row['bin'], row['scope'], 'complete', flush=True)

    if args.split_fa22:
        save_solenoid_comparison(out, results, projections, rgc_periods, split_audit, identity)
        return

    lu = {'LU_sin_phi': r'$F_{LU}^{\sin\phi}/F_{UU}$'}
    ul = {name: SOLENOID_OBSERVABLES[name] for name in ('UL_lab_sin_phi', 'UL_lab_sin_2phi')}
    checks = {axis: {variant: period_compatibility(results, axis, variant, rgc_periods, ul)
                     for variant in ('fixed', 'floated')} for axis in projections}
    gaps = {}
    for axis, (bins, _) in projections.items():
        gaps[axis] = []
        for b in range(1, len(bins)+1):
            rgb, rgc = (results[axis, b, scope] for scope in ('RGB', 'RGC'))
            gap = {variant: rgc[variant]['values'][0] - rgb[variant]['values'][0]
                   for variant in ('fixed', 'floated')}
            uncertainty = {f'{variant}_stat': float(np.hypot(rgc[variant]['errors'][0],
                                                          rgb[variant]['errors'][0]))
                           for variant in ('fixed', 'floated')}
            gaps[axis].append(dict(bin=b, **gap, **uncertainty, change=gap['floated']-gap['fixed']))

    directory = study_dir(out, 'single_spin_offsets')
    save(directory/'single_spin_offsets.json',
         dict(identity=identity, projections=projections, fits=list(results.values()),
              rgc_target_period_compatibility=checks, rgc_minus_rgb_lu=gaps))
    draw(directory, results, projections, ('RGB', 'RGC'), lu, 'rgb_rgc_lu_offsets.png')
    draw(directory, results, projections, rgc_periods, ul, 'rgc_ul_period_offsets.png', checks)
    print(f'Saved offset study in {directory}')


if __name__ == '__main__':
    main()
