#!/usr/bin/env python3
"""Plot the missing-mass spectra underlying the RGC carbon subtraction."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from carbon_subtracted_bsa import BASE, BRANCHES, CARBON, ND3, derive, loose_source, select, study_dir
from inputs import read_rows, read_selected_group
from selection import ChannelSelection, load_selected_inputs

import numpy as np
import uproot


EDGES = np.arange(-25, 126)/50
CENTERS = (EDGES[:-1]+EDGES[1:])/2
HOLDOUT = (.40, .56)
STAGES = {
    'loose': 'Before exclusivity cuts',
    'mass_released': 'After momentum and pion-angle cuts',
    'selected': 'After all nominal cuts',
}


def count_by_helicity(mass, helicity):
    return np.asarray([np.histogram(mass[helicity == h], EDGES)[0] for h in (-1, 1)])


def loose_histograms(job):
    name, source, cuts, window = job
    selection = ChannelSelection(cuts)
    entries = selection.groups[selection.group(name)]['bins']
    stages = {key: np.zeros((2, len(CENTERS)), dtype=np.int64)
              for key in ('loose', 'mass_released')}
    control_count = 0
    print(f'{name}: scanning loose file for mass distributions', flush=True)
    with uproot.open(source['path']) as root:
        for a in root[source['tree']].iterate([*BRANCHES, 'helicity'], library='np', step_size='100 MB'):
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
    print(f'{name}: finished loose mass distributions', flush=True)
    return name, stages, control_count


def rates_and_error(n, c, qn, qc, scale, in_control):
    alpha = scale['alpha']
    nd3, carbon = n/qn, alpha*c/qc
    variance = n/qn**2 + alpha**2*c/qc**2 + scale['stat']**2*(c/qc)**2
    # Counts in the normalization window also enter alpha. Their covariance
    # cancels the fluctuation in the fitted normalization part of the residual.
    variance -= in_control * 2*(c/qc)*alpha*(
        nd3/scale['nd3_count'] + carbon/scale['carbon_count'])
    return nd3, carbon, np.sqrt(np.maximum(variance, 0))


def render(out, stage, hist, exposures, scales, window):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(10.8, 10), layout='constrained')
    rows = fig.add_gridspec(3, 2)
    diagnostics = []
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
            sub.stairs(residual, EDGES, color='tab:blue')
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
            if stage == 'loose':
                # Sum the held-out counts first to retain the common alpha uncertainty.
                ha, hb, he = rates_and_error(n[held].sum(), nc[held].sum(), qn, qc, scale, False)
                diagnostics.append(dict(sample=nd, helicity=h, nd3=float(ha), scaled_carbon=float(hb),
                                        residual=float(ha-hb), error=float(he),
                                        pull=float((ha-hb)/he) if he > 0 else None))
    fig.suptitle(STAGES[stage] + '\nGray: normalization interval   Green: adjacent interval   Dotted: proton mass squared',
                 fontsize=11)
    fig.savefig(out/f'carbon_subtracted_mass_{stage}.png', dpi=250)
    plt.close(fig)
    return diagnostics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    p.add_argument('--loose', action='store_true', help='Also scan the loose files to assess normalization transfer')
    p.add_argument('--workers', type=int, default=3)
    args = p.parse_args()
    if args.workers < 1:
        p.error('--workers must be positive')
    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json')
    out = study_dir(args.output, 'carbon')
    result = json.loads((out/'carbon_subtracted_bsa.json').read_text())
    if result['cutset_id'] != registry['cutset_id']:
        raise ValueError('BSA and selected inputs use different cuts')
    window = result['control_windows'][0]
    scales = {r['sample']:r for r in result['alphas']['subtracted']}
    metadata = read_rows(args.run_info)
    hist, exposures = {}, {}
    for name in [*ND3, *CARBON]:
        group, records = read_selected_group(name, registry, metadata, unpolarized=name in CARBON,
                                             extra_branches=('Mx2_deuteron',))
        events = group['events']
        hist[name] = dict(selected=count_by_helicity(events['Mx2_deuteron'], events['h']))
        exposures[name] = [sum(r[key] for r in records.values()) for key in ('q_minus', 'q_plus')]
        partner = next(nd for nd, c in zip(ND3, CARBON) if name in (nd, c))
        field = 'nd3_charge' if name in ND3 else 'carbon_charge'
        if min(exposures[name]) <= 0 or not np.isclose(sum(exposures[name]), scales[partner][field]):
            raise ValueError(f'{name}: charge differs from the BSA normalization')
    render(out, 'selected', hist, exposures, scales, window)
    if args.loose:
        jobs = [(name, loose_source(registry, name), registry['cut_file'], window) for name in hist]
        expected = {name: scales[nd][key] for nd, c in zip(ND3, CARBON)
                    for name, key in ((nd, 'nd3_count'), (c, 'carbon_count'))}
        with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
            for name, stages, count in pool.map(loose_histograms, jobs):
                if count != expected[name]:
                    raise ValueError(f'{name}: control count {count} differs from saved {expected[name]}')
                hist[name].update(stages)
        holdout = render(out, 'loose', hist, exposures, scales, window)
        render(out, 'mass_released', hist, exposures, scales, window)
        (out/'carbon_subtracted_mass_quality.json').write_text(json.dumps(
            dict(control_interval=window, adjacent_interval=HOLDOUT, adjacent_interval_rates=holdout),
            indent=2, allow_nan=False)+'\n')
    print(f'Saved missing-mass plots in {out}')


if __name__ == '__main__':
    main()
