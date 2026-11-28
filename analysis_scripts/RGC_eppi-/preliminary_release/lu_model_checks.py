"""Sensitivity of projected beam-spin ratios to fixed angular modulations."""
from itertools import product
from pathlib import Path
import json

import numpy as np

from inputs import PERIODS
from likelihood import fit


def run_model_checks(out, groups, projections, slices, directory):
    import matplotlib.pyplot as plt

    grid = list(product((-.3, 0., .3), (-.2, 0., .2)))
    results = dict(uu_grid=grid, projections={})
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout='constrained')
    for col, (axis, (members, edges)) in enumerate(projections.items()):
        dilution = {r['bin']: r for r in json.loads((out/f'dilution_{axis}.json').read_text())['bins']}
        entries = []
        for b, ids in enumerate(members, 1):
            pair = {}
            for scope, names in [('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])]:
                sample = slices(groups, names, ids)
                row = dilution[b]
                factor = (row['df'], row['stat_std']) if scope == 'RGC' else (1., 0.)
                scan = []
                for uu in grid:
                    try:
                        result = fit(sample, factor, fixed_uu=uu)
                    except ValueError as exc:
                        if 'nonpositive unpolarized factor' not in str(exc):
                            raise
                        result = dict(status='unavailable', reason=str(exc))
                    scan.append(dict(uu=uu, fit=result))
                pair[scope] = scan
                if scope == 'RGC':
                    lu_only = fit(sample, factor, fixed_uu=(0., 0.), lu_only=True)
            entries.append(dict(bin=b, scans=pair, nd3_lu_only=lu_only))
        results['projections'][axis] = entries
        x = (np.asarray(edges[1:]) + edges[:-1])/2
        upper, lower = axes[:, col]
        for scope, color, offset in [('RGB', 'tab:blue', -.012), ('RGC', 'black', .012)]:
            for center, entry in zip(x, entries):
                scan = entry['scans'][scope]
                nominal = next(row['fit'] for row in scan if row['uu'] == (0., 0.))
                values = [row['fit']['values'][2] for row in scan if row['fit']['status'] == 'valid']
                upper.scatter(np.full(len(values), center+offset), values, color=color, alpha=.28, s=18)
                if nominal['status'] == 'valid':
                    upper.errorbar(center+offset, nominal['values'][2], nominal['errors'][2],
                                   fmt='o', color=color, capsize=2, label=scope if entry['bin']==1 else None)
                    if scope == 'RGC' and entry['nd3_lu_only']['status'] == 'valid':
                        lower.plot(center, entry['nd3_lu_only']['values'][2]-nominal['values'][2], 'ko')
        upper.axhline(0, color='.7', lw=1)
        lower.axhline(0, color='.7', lw=1)
        if upper.get_legend_handles_labels()[0]:
            upper.legend()
        upper.set_title('Fixed UU scan')
        lower.set_title('ND₃ LU-only minus nominal')
        for ax in (upper, lower):
            ax.set(xlim=(.1,.6) if axis=='xB' else (0,1.2),
                   xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
    axes[0, 0].set_ylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    axes[1, 0].set_ylabel(r'$\Delta(F_{LU}^{\sin\phi}/F_{UU})$')
    fig.savefig(directory/'lu_model_sensitivity.png', dpi=300)
    plt.close(fig)
    (directory/'lu_model_sensitivity.json').write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')


def run_common_windows(out, registry, groups, projections, slices, directory, nominal_rgb, rows):
    """Refit on the intersection of all five nominal exclusivity windows."""
    import uproot

    cuts = json.loads(Path(registry['cut_file']).read_text())['groups']
    names = ('mass', 'momentum', 'angle')
    windows = []
    for b in range(24):
        bins = [group['bins'][b] for group in cuts.values()]
        if not all(row['active'] for row in bins):
            windows.append(None)
            continue
        windows.append({
            name: [max(row[f'{name}_low'] for row in bins),
                   min(row[f'{name}_high'] for row in bins)]
            for name in names
        })

    restricted = {}
    for period, group in groups.items():
        events = group['events']
        variables = ('Mx2_deuteron', 'p_miss', 'delta_theta_deg')
        branches = ['runnum', 'evnum', 'analysis_bin', *variables]
        with uproot.open(registry['files'][period]['path']) as root:
            arrays = root[registry['tree']].arrays(branches, library='np')
        for branch, key in [('runnum', 'runnum'), ('evnum', 'evnum'), ('analysis_bin', 'bin')]:
            if not np.array_equal(arrays[branch], events[key]):
                raise ValueError(f'{period}: exclusivity inputs disagree with fit event order')
        keep = np.zeros(len(events['bin']), dtype=bool)
        for b, window in enumerate(windows, 1):
            if window is None:
                continue
            accepted = events['bin'] == b
            for name, variable in zip(names, variables):
                lo, hi = window[name]
                accepted &= (arrays[variable] >= lo) & (arrays[variable] <= hi)
            keep |= accepted
        restricted[period] = dict(events={key: value[keep] for key, value in events.items()},
                                  states=group['states'])

    results = {}
    for axis, (members, _) in projections.items():
        dilution = {r['bin']: r for r in json.loads((out/f'dilution_{axis}.json').read_text())['bins']}
        results[axis] = []
        for b, ids in enumerate(members, 1):
            entry = dict(bin=b)
            for scope, periods in [('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])]:
                row = dilution[b]
                factor = (row['df'], row['stat_std']) if scope == 'RGC' else (1., 0.)
                try:
                    sample = slices(restricted, periods, ids)
                except ValueError as exc:
                    entry[scope] = dict(status='unavailable', reason=str(exc))
                else:
                    entry[scope] = fit(sample, factor, fixed_uu=(0., 0.))
            results[axis].append(entry)
    result = dict(common_windows=windows, projections=results)
    (directory/'common_exclusivity_lu.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    plot_exclusivity_comparison(directory/'common_exclusivity_lu.png', projections, nominal_rgb, rows,
                                [('Common windows', results)])


def plot_exclusivity_comparison(path, projections, nominal_rgb, rows, variations):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharey=True, layout='constrained')
    for col, (axis, (_, edges)) in enumerate(projections.items()):
        centers = (np.asarray(edges[:-1]) + edges[1:])/2
        for row, scope in enumerate(('RGB', 'RGC')):
            ax = axes[row, col]
            nominal = {}
            if scope == 'RGB':
                nominal = {i: (v['values'][2], v['errors'][2])
                           for i, v in enumerate(nominal_rgb[axis], 1) if v['status'] == 'valid'}
            else:
                nominal = {r['bin']: (r['value'], r['stat']) for r in rows
                           if r['scope'] == scope and r['axis'] == axis
                           and r['observable'] == 'LU_sin_phi'}
            series = [('Nominal', nominal)]
            for label, results in variations:
                points = {r['bin']: (r[scope]['values'][2], r[scope]['errors'][2])
                          for r in results[axis] if r[scope]['status'] == 'valid'}
                series.append((label, points))
            for (label, points), offset, marker in zip(series, (0., -.015, .015), ('o', 's', '^')):
                ax.errorbar([centers[b-1]+offset for b in points], [v[0] for v in points.values()],
                            yerr=[v[1] for v in points.values()], fmt=marker, capsize=3, label=label)
            ax.axhline(0, color='.7', lw=1)
            ax.set(title=scope, xlim=(.1,.6) if axis=='xB' else (0,1.2), ylim=(-.2,.3),
                   xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
            if col == 0:
                ax.set_ylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
            ax.legend(fontsize=8)
    fig.savefig(path, dpi=300)
    plt.close(fig)
