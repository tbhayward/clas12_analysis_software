#!/usr/bin/env python3
"""Plot the missing-mass spectra underlying the RGC carbon subtraction."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from carbon_subtracted_bsa import BASE, BRANCHES, CARBON, ND3, derive, loose_source, select, study_dir
from inputs import read_rows, read_selected_group
from loose_bsa import TARGETS, GRID, STEP, HALF_GRID, LIMIT, fit_histogram
from kinematics import MP
from selection import ChannelSelection, load_selected_inputs

import numpy as np
import uproot


EDGES = np.arange(-25, 126)/50
CENTERS = (EDGES[:-1]+EDGES[1:])/2
BSA_EDGES = np.arange(12, 53)/20
BSA_FIELDS = ("runnum", "beam_pol", "phi2", "DepA", "DepW")
HOLDOUT = (.40, .56)
STAGES = {
    'loose': 'Before exclusivity cuts',
    'mass_released': 'After momentum and pion-angle cuts',
    'selected': 'After all nominal cuts',
}


def count_by_helicity(mass, helicity):
    return np.asarray([np.histogram(mass[helicity == h], EDGES)[0] for h in (-1, 1)])


def loose_histograms(job):
    name, source, cuts, window, records, cut_flow = job
    selection = ChannelSelection(cuts)
    entries = selection.groups[selection.group(name)]['bins']
    stages = {key: np.zeros((2, len(CENTERS)), dtype=np.int64)
              for key in ('loose', 'mass_released')}
    control_count = 0
    bsa = np.zeros((2, 3, 40, 2, len(GRID)), dtype=np.int32) if cut_flow else None
    momentum_low = np.array([e.get('momentum_low', np.inf) for e in entries])
    momentum_high = np.array([e.get('momentum_high', -np.inf) for e in entries])
    active = np.array([e['active'] for e in entries])
    fields = [*BRANCHES, 'helicity', *BSA_FIELDS] if cut_flow else [*BRANCHES, 'helicity']
    print(f'{name}: scanning loose file for mass distributions', flush=True)
    with uproot.open(source['path']) as root:
        for a in root[source['tree']].iterate(fields, library='np', step_size='100 MB'):
            good, bins = select(a, name)
            bins = bins[good]
            h = a['helicity'][good]
            mass, momentum, angle = derive({key: a[key][good] for key in BRANCHES})
            # A value inside each active mass window leaves the other cuts in force.
            centers = np.array([(e['mass_low']+e['mass_high'])/2 if e['active'] else np.nan
                                for e in entries])
            keep = selection.candidate_mask(centers[bins], momentum, bins, name, angle)
            control_count += int(np.count_nonzero((mass >= window[0]) & (mass < window[1])))
            stages['loose'] += count_by_helicity(mass, h)
            stages['mass_released'] += count_by_helicity(mass[keep], h[keep])
            if cut_flow:
                momentum_pass = active[bins] & (momentum >= momentum_low[bins]) & (momentum <= momentum_high[bins])
                if np.any(keep & ~momentum_pass):
                    raise ValueError(f'{name}: non-nested exclusivity cuts')
                accumulate_bsa(bsa, a, good, bins, mass, momentum_pass, keep, records)
    print(f'{name}: finished loose mass distributions', flush=True)
    return name, stages, control_count, bsa


def accumulate_bsa(hist, a, good, fine, mass, momentum_pass, both_pass, records):
    mass_bin = np.searchsorted(BSA_EDGES, mass, side='right') - 1
    v = {key: a[key][good] for key in (*BSA_FIELDS, 'helicity', 'Q2')}
    use = ((mass_bin >= 0) & (mass_bin < 40) & (v['Q2'] > 1.5)
           & (v['DepA'] > 0) & np.isin(v['helicity'], (-1, 1)))
    for value in v.values():
        use &= np.isfinite(value)
    if not use.any():
        return
    runs, inverse = np.unique(v['runnum'][use], return_inverse=True)
    states = [records[int(run)] for run in runs]
    pb, qp, qm = (np.array([state[key] for state in states])[inverse]
                  for key in ('pb', 'q_plus', 'q_minus'))
    h = v['helicity'][use]
    if not np.allclose(pb, v['beam_pol'][use], atol=1e-8, rtol=0):
        raise ValueError('Stored beam polarization disagrees with run metadata')
    if np.any(np.where(h > 0, qp, qm) <= 0):
        raise ValueError('Combination in zero-charge helicity state')
    z = pb*v['DepW'][use]/v['DepA'][use]*np.sin(v['phi2'][use])
    if not np.isfinite(z).all() or np.any(np.abs(z) > LIMIT):
        raise ValueError('Beam-spin sensitivity outside the fit grid')
    stage = momentum_pass[use].astype(int) + both_pass[use].astype(int)
    flat = (stage*40 + mass_bin[use])*len(GRID)
    lowest = fine[use] % 6 == 0
    for column, value in enumerate((z*h, z*(qp-qm)/(qp+qm))):
        index = flat + np.rint(value/STEP).astype(int) + HALF_GRID
        for region, keep in enumerate((~lowest, lowest)):
            counts = np.bincount(index[keep], minlength=3*40*len(GRID))
            hist[region, :, :, column] += counts.reshape(3, 40, len(GRID))


def render_cut_flow(out, cuts, histograms=None, *, presentation=False):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    markers = (
        (MP**2, '.3', '-', r'$m_p^2$'),
        ((MP+.1349768)**2, '#7954a1', '--', r'$(m_p+m_{\pi^0})^2$'),
        ((.9395654133+.13957039)**2, '#39784b', ':', r'$(m_n+m_{\pi^+})^2$'),
    )
    labels = ('Baseline selection', 'Add missing-momentum cut', 'Add pion polar-angle cut')
    for region, subset in (('pooled', slice(None)), ('lowest_tprime', slice(1, 2))):
        if presentation and region != 'pooled':
            continue
        path = out/f'missing_mass_cut_flow_{region}'
        if histograms is None:
            payload = json.loads(path.with_suffix('.json').read_text())
        else:
            fits = {}
            for target, hist in histograms.items():
                strata = hist[subset].sum(axis=0)
                fits[target] = [[fit_histogram(h) for h in strata[i:].sum(axis=0)] for i in range(3)]
            payload = dict(edges=BSA_EDGES.tolist(), stages=labels, fits=fits)
            path.with_suffix('.json').write_text(json.dumps(payload, indent=2, allow_nan=False)+'\n')
        edges = np.asarray(payload['edges'])
        centers = (edges[:-1]+edges[1:])/2
        fig, panels = plt.subplots(5, 1, figsize=(10, 9), sharex=True, layout='constrained',
                                   gridspec_kw={'height_ratios': [1.05, 5, 5, 5, 1.3]})
        header, axes, guide = panels[0], panels[1:4], panels[4]
        header.set_axis_off()
        for target, label, color, marker, offset in (
            ('D2', 'RGB D₂', 'tab:blue', 's', -.007),
            ('C', 'RGC carbon', 'tab:orange', '^', 0),
            ('ND3', 'RGC ND₃', 'black', 'o', .007),
        ):
            if presentation and target == 'C':
                continue
            for ax, rows in zip(axes, payload['fits'][target]):
                valid = [b for b, row in enumerate(rows) if row['status'] == 'valid']
                ax.errorbar(centers[valid]+offset, [rows[b]['value'] for b in valid],
                            yerr=[rows[b]['stat'] for b in valid], color=color, fmt=marker,
                            capsize=2, ms=4, label=label)
        for ax, title in zip(axes, labels):
            ax.set_title(title, loc='left')
            ax.set(xlim=(.6, 1.8 if presentation else 2.0), ylim=(-.2, .2))
            ax.axhline(0, color='.65', lw=1)
            for position, color, style, _ in markers:
                ax.axvline(position, color=color, ls=style, lw=1)
        handles, names = axes[0].get_legend_handles_labels()
        for _, color, style, label in markers:
            handles.append(Line2D([], [], color=color, ls=style))
            names.append(label)
        header.legend(handles, names, ncol=4, frameon=False, loc='center', fontsize=9)
        for y, prefix, label, color in ((1, 'RGB', 'RGB', 'tab:blue'), (0, 'RGC', 'RGC', '.25')):
            windows = [row for name, g in cuts.items() if name.startswith(prefix)
                       for i, row in enumerate(g['bins']) if row['active']
                       and (region == 'pooled' or i % 6 == 0)]
            lo, hi = ([row[k] for row in windows] for k in ('mass_low', 'mass_high'))
            if not presentation:
                guide.hlines(y, min(lo), max(hi), color=color, alpha=.25, lw=5)
            guide.hlines(y, np.median(lo), np.median(hi), color=color, lw=5)
            guide.text(.61, y, label, va='center', fontsize=8)
        guide_label = ('Nominal mass windows (median edges)' if presentation else
                       'Nominal mass windows\nDark: median edges   Light: full span')
        guide.text(.98, .5, guide_label,
                   ha='right', va='center', transform=guide.transAxes, fontsize=8)
        guide.set(ylim=(-.5, 1.5), yticks=[], xlabel=r'$M_{X,d}^2$ (GeV$^2$)')
        guide.spines[['top','left','right']].set_visible(False)
        fig.supylabel(r'Effective $F_{LU}^{\sin\phi}/F_{UU}$')
        scope = 'All release bins' if region == 'pooled' else r'$0.05\leq -t^\prime<0.25$ GeV$^2$'
        fig.suptitle(scope + r' · Common $Q^2>1.5$ GeV$^2$ · Missing-mass cut released')
        filename = path.name + ('_presentation' if presentation else '') + '.png'
        fig.savefig(path.with_name(filename), dpi=250)
        plt.close(fig)


def rates_and_error(n, c, qn, qc, scale, in_control):
    alpha = scale['alpha']
    nd3, carbon = n/qn, alpha*c/qc
    variance = n/qn**2 + alpha**2*c/qc**2 + scale['stat']**2*(c/qc)**2
    # Counts in the normalization window also enter alpha. Their covariance
    # cancels the fluctuation in the fitted normalization part of the residual.
    variance -= in_control * 2*(c/qc)*alpha*(
        nd3/scale['nd3_count'] + carbon/scale['carbon_count'])
    return nd3, carbon, np.sqrt(np.maximum(variance, 0))


def render(out, stage, hist, exposures, scales, window, *, match_peak=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(10.8, 10), layout='constrained')
    rows = fig.add_gridspec(3, 2)
    diagnostics = []
    rgb = sum(hist[name][stage] for name in TARGETS['D2']) / np.sum(
        [exposures[name] for name in TARGETS['D2']], axis=0)[:, None]
    fit_control = (CENTERS >= window[0]) & (CENTERS < window[1])
    held = (CENTERS >= HOLDOUT[0]) & (CENTERS < HOLDOUT[1])
    for row, (nd, c) in enumerate(zip(ND3, CARBON)):
        scale = scales[nd]
        for col, h in enumerate((-1, 1)):
            n, nc = hist[nd][stage][col], hist[c][stage][col]
            qn, qc = exposures[nd][col], exposures[c][col]
            a, b, error = rates_and_error(n, nc, qn, qc, scale, fit_control)
            residual = a - b
            grid = rows[row, col].subgridspec(2, 1, height_ratios=(2, 1), hspace=.03)
            ax = fig.add_subplot(grid[0])
            sub = fig.add_subplot(grid[1], sharex=ax)
            ax.stairs(a, EDGES, color='black', label='ND₃')
            ax.stairs(b, EDGES, color='tab:orange', label='Scaled carbon')
            sub.stairs(residual, EDGES, color='tab:blue', label='ND₃ − scaled carbon')
            reference = rgb[col]
            if match_peak:
                peak = (CENTERS >= .84) & (CENTERS < 1.0)
                if reference[peak].sum() > 0 and residual[peak].sum() > 0:
                    factor = residual[peak].sum()/reference[peak].sum()
                    sub.stairs(factor*reference, EDGES, color='tab:red', linestyle='--',
                               label=f'RGB D₂ × {factor:.3g}')
            else:
                sub.stairs(reference, EDGES, color='tab:red', linestyle='--', label='RGB D₂ / charge')
            sub.fill_between(EDGES, np.r_[residual-error, (residual-error)[-1]],
                             np.r_[residual+error, (residual+error)[-1]],
                             color='tab:blue', alpha=.18, step='post')
            sub.axhline(0, color='.55', linewidth=.8)
            for panel in (ax, sub):
                panel.axvspan(*window, color='.75', alpha=.3, zorder=0)
                panel.axvspan(*HOLDOUT, color='tab:green', alpha=.12, zorder=0)
                panel.axvline(.9382720813**2, color='.5', linestyle=':', linewidth=.9)
            ax.tick_params(axis='x', labelbottom=False)
            sub.set_xlim((.45, 1.4) if stage == 'selected' else (-.1, 1.6))
            ax.set_title(f'{nd.split("_")[1].capitalize()}, helicity {h:+d}', fontsize=10)
            if col == 0:
                ax.set_ylabel('Rate per mass bin')
                sub.set_ylabel('Residual rate')
            if row == 2:
                sub.set_xlabel(r'$M_{X,d}^2$ (GeV$^2$)')
            if row == col == 0:
                ax.legend(frameon=False, fontsize=8)
                sub.legend(frameon=False, fontsize=7)
            if stage == 'loose':
                # Sum the held-out counts first to retain the common alpha uncertainty.
                ha, hb, he = rates_and_error(n[held].sum(), nc[held].sum(), qn, qc, scale, False)
                diagnostics.append(dict(sample=nd, helicity=h, nd3=float(ha), scaled_carbon=float(hb),
                                        residual=float(ha-hb), error=float(he),
                                        pull=float((ha-hb)/he) if he > 0 else None))
    fig.suptitle(STAGES[stage] + '\nGray: normalization interval   Green: adjacent interval   Dotted: proton mass squared',
                 fontsize=11)
    suffix = '_peak_matched' if match_peak else ''
    if match_peak:
        fig.suptitle(STAGES[stage] + r' · RGB area matched in $0.84\leq M_{X,d}^2<1.00$ GeV$^2$')
    fig.savefig(out/f'carbon_subtracted_mass_{stage}{suffix}.png', dpi=250)
    plt.close(fig)
    return diagnostics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    p.add_argument('--loose', action='store_true', help='Also scan the loose files to assess normalization transfer')
    p.add_argument('--cut-flow', action='store_true', help='Fit the three BSA stages during the loose scan')
    p.add_argument('--presentation', action='store_true', help='Replot only the pooled slide version')
    p.add_argument('--replot-cut-flow', type=Path, metavar='NOMINAL_CUTS')
    p.add_argument('--workers', type=int, default=3)
    args = p.parse_args()
    if args.presentation and not args.replot_cut_flow:
        p.error('--presentation requires --replot-cut-flow')
    if args.replot_cut_flow:
        cuts = json.loads(args.replot_cut_flow.read_text())['groups']
        render_cut_flow(study_dir(args.output, 'carbon'), cuts, presentation=args.presentation)
        return
    if args.source is None:
        p.error('--source is required for ROOT inputs')
    if args.workers < 1:
        p.error('--workers must be positive')
    if args.cut_flow and not args.loose:
        p.error('--cut-flow requires --loose')
    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json')
    out = study_dir(args.output, 'carbon')
    result = json.loads((out/'carbon_subtracted_bsa.json').read_text())
    if result['cutset_id'] != registry['cutset_id']:
        raise ValueError('BSA and selected inputs use different cuts')
    window = result['control_windows'][0]
    scales = {r['sample']:r for r in result['alphas']['subtracted']}
    metadata = read_rows(args.run_info)
    hist, exposures, run_records = {}, {}, {}
    for name in [*ND3, *CARBON, *TARGETS['D2']]:
        group, records = read_selected_group(name, registry, metadata, unpolarized=name not in ND3,
                                             extra_branches=('Mx2_deuteron',))
        events = group['events']
        hist[name] = dict(selected=count_by_helicity(events['Mx2_deuteron'], events['h']))
        exposures[name] = [sum(r[key] for r in records.values()) for key in ('q_minus', 'q_plus')]
        run_records[name] = records
        if name in TARGETS['D2']:
            continue
        partner = next(nd for nd, c in zip(ND3, CARBON) if name in (nd, c))
        field = 'nd3_charge' if name in ND3 else 'carbon_charge'
        if min(exposures[name]) <= 0 or not np.isclose(sum(exposures[name]), scales[partner][field]):
            raise ValueError(f'{name}: charge differs from the BSA normalization')
    render(out, 'selected', hist, exposures, scales, window)
    render(out, 'selected', hist, exposures, scales, window, match_peak=True)
    if args.loose:
        jobs = [(name, loose_source(registry, name), registry['cut_file'], window, run_records[name], args.cut_flow)
                for name in hist]
        expected = {name: scales[nd][key] for nd, c in zip(ND3, CARBON)
                    for name, key in ((nd, 'nd3_count'), (c, 'carbon_count'))}
        fits = {}
        target_for = {name: target for target, names in TARGETS.items() for name in names}
        with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
            for name, stages, count, bsa in pool.map(loose_histograms, jobs):
                if name in expected and count != expected[name]:
                    raise ValueError(f'{name}: control count {count} differs from saved {expected[name]}')
                hist[name].update(stages)
                if args.cut_flow:
                    target = target_for[name]
                    if target in fits:
                        fits[target] += bsa
                    else:
                        fits[target] = bsa
        if args.cut_flow:
            render_cut_flow(out, ChannelSelection(registry['cut_file']).groups, fits)
        holdout = render(out, 'loose', hist, exposures, scales, window)
        render(out, 'mass_released', hist, exposures, scales, window)
        for stage in ('loose', 'mass_released'):
            render(out, stage, hist, exposures, scales, window, match_peak=True)
        (out/'carbon_subtracted_mass_quality.json').write_text(json.dumps(
            dict(control_interval=window, adjacent_interval=HOLDOUT, adjacent_interval_rates=holdout),
            indent=2, allow_nan=False)+'\n')
    print(f'Saved missing-mass plots in {out}')


if __name__ == '__main__':
    main()
