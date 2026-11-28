"""Proton acceptance and carbon BSA checks using nominal selected ROOT files."""
import json

import numpy as np

from inputs import PERIODS, read_rows, read_selected_group
from likelihood import fit
from release_studies import study_dir


def restrict(group, mask):
    return dict(events={key: value[mask] for key, value in group['events'].items()},
                states=group['states'])


def fit_lu(samples, dilution):
    populated = [group for group in samples if len(group['events']['bin'])]
    if not populated:
        return dict(status='unavailable', reason='No selected combinations')
    return fit(populated, dilution, fixed_uu=(0., 0.))


def match_protons(coordinates, selections, rng):
    """Thin each joint momentum-angle cell to the smaller sample's occupancy."""
    by_scope = {}
    for scope, names in (('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])):
        cells = {}
        for name in names:
            indices = np.flatnonzero(selections[name])
            p, theta = coordinates[name]
            keys = np.floor(np.column_stack((p[indices]/.05, theta[indices]/3))).astype(int)
            for index, key in zip(indices, keys):
                cells.setdefault(tuple(key), []).append((name, index))
        by_scope[scope] = cells
    matched = {name: np.zeros_like(mask) for name, mask in selections.items()}
    rgb, rgc = by_scope['RGB'], by_scope['RGC']
    common = sorted(rgb.keys() & rgc.keys())
    cell_counts = []
    for cell in common:
        count = min(len(rgb[cell]), len(rgc[cell]))
        for sample in (rgb[cell], rgc[cell]):
            for j in rng.choice(len(sample), count, replace=False):
                name, index = sample[j]
                matched[name][index] = True
        cell_counts.append(dict(momentum_bin=int(cell[0]), angle_bin=int(cell[1]),
                                RGB=len(rgb[cell]), RGC=len(rgc[cell]), matched=count))
    return matched, cell_counts


def proton_check(out, registry, groups, ids, edges, dilution):
    import matplotlib.pyplot as plt
    import uproot

    coordinates, detectors = {}, {}
    branches = ['runnum', 'evnum', 'analysis_bin', 'detector1', 'p1_p', 'p1_theta']
    for name, group in groups.items():
        with uproot.open(registry['files'][name]['path']) as root:
            a = root[registry['tree']].arrays(branches, library='np')
        for branch, key in [('runnum', 'runnum'), ('evnum', 'evnum'), ('analysis_bin', 'bin')]:
            if not np.array_equal(a[branch], group['events'][key]):
                raise ValueError(f'{name}: proton branches disagree with fit event order')
        if not np.isfinite(a['p1_p']).all() or not np.isfinite(a['p1_theta']).all():
            raise ValueError(f'{name}: nonfinite proton kinematics')
        detectors[name] = a['detector1']
        coordinates[name] = a['p1_p'], np.degrees(a['p1_theta'])

    seed = 20261128
    rng = np.random.default_rng(seed)
    results = dict(minus_tprime_range=list(edges[:2]), momentum_cell_GeV=.05,
                   angle_cell_degrees=3, seed=seed, detectors={})
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharey=True, layout='constrained')
    for panel, (detector, label) in zip(axes, [(1, 'Forward'), (2, 'Central')]):
        selections = {name: (detectors[name] == detector) & np.isin(group['events']['bin'], ids)
                      for name, group in groups.items()}
        matched, cells = match_protons(coordinates, selections, rng)
        summary = dict(common_cells=cells)
        for scope, names, color, offset in [('RGB', PERIODS[:3], 'tab:blue', -.08),
                                             ('RGC', PERIODS[3:], 'black', .08)]:
            summary[scope] = {}
            for x, (sample, masks) in enumerate([('selected', selections), ('matched', matched)]):
                counts = {name: int(masks[name].sum()) for name in names}
                samples = [restrict(groups[name], masks[name]) for name in names]
                result = fit_lu(samples, dilution if scope == 'RGC' else (1., 0.))
                summary[scope][sample] = dict(counts=counts, fit=result)
                if result['status'] == 'valid':
                    panel.errorbar(x+offset, result['values'][2], yerr=result['errors'][2],
                                   fmt='o', color=color, capsize=3)
                panel.text(x+offset, .03 if offset < 0 else .10,
                           f'{sum(counts.values()):,}', transform=panel.get_xaxis_transform(),
                           ha='right' if offset < 0 else 'left', color=color, fontsize=8)
        results['detectors'][label] = summary
        panel.axhline(0, color='.7', lw=1)
        panel.set_title(f'{label} protons')
        panel.set_xticks([0, 1], ['Selected', 'Matched'])
        panel.set_xlim(-.5, 1.5)
        panel.margins(y=.25)
    from matplotlib.lines import Line2D
    axes[0].legend(handles=[Line2D([], [], marker='o', linestyle='none', color=color, label=scope)
                           for scope, color in [('RGB', 'tab:blue'), ('RGC', 'black')]])
    axes[0].set_ylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    fig.suptitle(rf'${edges[0]:g} \leq -t^\prime < {edges[1]:g}\ \mathrm{{GeV}}^2$')
    fig.savefig(out/'proton_acceptance_lu.png', dpi=300)
    plt.close(fig)
    return results


def carbon_check(out, registry, run_info, members, edges, rows):
    import matplotlib.pyplot as plt

    metadata = read_rows(run_info)
    carbon = {}
    exposure = {}
    for nd3 in PERIODS[3:]:
        name = nd3.removesuffix('_ND3') + '_C'
        group, records = read_selected_group(name, registry, metadata, unpolarized=True)
        carbon[name] = group
        exposure[name] = dict(runs=sorted(records),
                              q_plus=sum(v['q_plus'] for v in records.values()),
                              q_minus=sum(v['q_minus'] for v in records.values()))
    fig, ax = plt.subplots(figsize=(7, 4), layout='constrained')
    centers = (np.asarray(edges[:-1]) + np.asarray(edges[1:]))/2
    results = []
    for b, (center, ids) in enumerate(zip(centers, members), 1):
        samples = {name: restrict(group, np.isin(group['events']['bin'], ids))
                   for name, group in carbon.items()}
        combined = fit_lu(samples.values(), (1., 0.))
        nd3 = next((row for row in rows if row['axis'] == 'minus_tprime' and row['bin'] == b
                    and row['scope'] == 'RGC' and row['observable'] == 'LU_sin_phi'), None)
        results.append(dict(bin=b, fine_bins=ids, carbon=combined, nd3=nd3,
                            periods={name: fit_lu([group], (1., 0.))
                                     for name, group in samples.items()}))
        for label, offset, color, point in [
                ('RGC carbon', -.015, 'tab:orange',
                 (combined['values'][2], combined['errors'][2]) if combined['status'] == 'valid' else None),
                ('RGC ND₃', .015, 'black', (nd3['value'], nd3['stat']) if nd3 else None)]:
            if point is not None:
                ax.errorbar(center+offset, point[0], yerr=point[1], fmt='o', color=color,
                            capsize=3, label=label if label not in ax.get_legend_handles_labels()[1] else None)
    ax.axhline(0, color='.7', lw=1)
    ax.set(xlabel=r"$-t'$ (GeV$^2$)", ylabel=r'$F_{LU}^{\sin\phi}/F_{UU}$', xlim=(0, 1.2))
    if ax.get_legend_handles_labels()[0]:
        ax.legend()
    fig.savefig(out/'carbon_lu.png', dpi=300)
    plt.close(fig)
    return dict(minus_tprime_edges=edges, exposure=exposure, bins=results)


def run_background_checks(out, registry, groups, run_info, projection, rows):
    members, edges = projection
    dilution = json.loads((out/'dilution_minus_tprime.json').read_text())['bins'][0]
    if dilution['bin'] != 1 or not 0 < dilution['df'] < 1:
        raise ValueError('Missing physical dilution for lowest minus-tprime bin')
    proton_dir = study_dir(out, 'proton_acceptance')
    carbon_dir = study_dir(out, 'carbon')
    proton = proton_check(proton_dir, registry, groups, members[0], edges,
                          (dilution['df'], dilution['stat_std']))
    carbon = carbon_check(carbon_dir, registry, run_info, members, edges, rows)
    for directory, name, result in [(proton_dir, 'proton_acceptance_lu', proton),
                                    (carbon_dir, 'carbon_lu', carbon)]:
        (directory/f'{name}.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
