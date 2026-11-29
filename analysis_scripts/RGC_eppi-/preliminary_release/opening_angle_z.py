#!/usr/bin/env python3
"""Compare the nominal polar-angle cut with a pion opening-angle cut."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, save, study_dir
from candidate_cache import derive, select
from kinematics import BRANCHES, ME, MN, MP, TP, XB, calculate, track
from loose_bsa import TARGETS, resolve_inputs
from selection import ChannelSelection, load_selected_inputs
import numpy as np

N_BINS = (len(XB) - 1) * (len(TP) - 1)
STYLES = {'D2': ('RGB D₂', 'tab:blue'), 'C': ('RGC carbon', 'tab:orange'),
          'ND3': ('RGC ND₃', 'black')}
VARIABLES = {
    'opening_angle': (r'Pion opening angle (deg)', np.linspace(0, 40, 81)),
    'delta_phi': (r'Wrapped lab $\varphi_\pi-\varphi_{\pi,\mathrm{pred}}$ (deg)',
                  np.linspace(-180, 180, 181)),
    'z2': (r'Pion $z=E_\pi/\nu$', np.linspace(0, 1.2, 61)),
    'xF1': (r'Proton $x_F$', np.linspace(-1, 1, 81)),
    'xF2': (r'Pion $x_F$', np.linspace(-1, 1, 81)),
    'delta_xF': (r'$x_F(\pi^-)-x_F(p)$', np.linspace(-2, 2, 81)),
}
PLOT_AXES = {
    'opening_angle': ((0, 12), np.arange(0, 13, 3)),
    'delta_phi': ((-24, 24), np.arange(-24, 25, 12)),
    'z2': ((.5, 1.04), np.arange(.5, 1.01, .1)),
    'xF1': ((-1, .30), np.arange(-1, .26, .25)),
    'xF2': ((.25, 1), [.25, .50, .75, 1.00]),
    'delta_xF': ((0, 2), np.arange(0, 2.01, .5)),
}
FIELDS = ('bin', 'theta', *VARIABLES)


def cut_limits(windows, cut):
    return tuple(np.array([entry[f'{cut}_{side}'] if entry['active'] else fallback
                           for entry in windows])
                 for side, fallback in (('low', np.inf), ('high', -np.inf)))


def proton_xf(tracks):
    """Extend the loose campaign's pion xF definition to the measured proton."""
    electron = track(tracks, 'e', ME)
    proton = track(tracks, 'p1', MP)
    beam_energy = tracks['beam_energy']
    q = -electron[:, 1:]
    q[:, 2] += np.sqrt(beam_energy**2 - ME**2)
    q_momentum = np.linalg.norm(q, axis=1)
    total_energy = beam_energy - electron[:, 0] + MN
    w = tracks['W']
    with np.errstate(divide='ignore', invalid='ignore'):
        parallel = np.sum(proton[:, 1:] * q, axis=1) / q_momentum
        parallel_cm = (total_energy * parallel - q_momentum * proton[:, 0]) / w
    return 2 * parallel_cm / w


def angular_candidates(arrays, name, limits, fine_bins=None):
    quality, bins = select(arrays, name)
    if name == 'RGB_fall2019_D2':
        quality &= ~((arrays['runnum'] >= 11284) & (arrays['runnum'] <= 11300))
    if fine_bins is not None:
        quality &= np.isin(bins, fine_bins)
    ids = np.flatnonzero(quality)
    tracks = {key: arrays[key][ids] for key in BRANCHES}
    fine = bins[ids]
    mass, momentum, theta = derive(tracks)
    keep = np.ones(len(fine), dtype=bool)
    for cut, values in (('mass', mass), ('momentum', momentum)):
        low, high = limits[cut]
        keep &= (values >= low[fine]) & (values <= high[fine])
    fine = fine[keep]
    low, high = limits['angle']
    nominal = (theta[keep] >= low[fine]) & (theta[keep] <= high[fine])
    tracks = {key: values[keep] for key, values in tracks.items()}
    angles = calculate(tracks)
    return ids[keep], fine, nominal, tracks, angles


def select_chunk(arrays, name, limits):
    ids, fine, nominal, tracks, angles = angular_candidates(arrays, name, limits)
    proton = proton_xf(tracks)
    z, pion = (arrays[key][ids] for key in ('z2', 'xF2'))
    return dict(bin=fine, theta=nominal, opening_angle=angles['cone'],
                delta_phi=angles['delta_phi'], z2=z, xF1=proton, xF2=pion,
                delta_xF=pion-proton)


def scan(job):
    import uproot

    name, path, tree, windows = job
    limits = {cut: cut_limits(windows, cut) for cut in ('mass', 'momentum', 'angle')}
    branches = (*BRANCHES, 'runnum', 'z2', 'xF2')
    chunks = []
    print(f'Scanning {name}', flush=True)
    with uproot.open(path) as root:
        data = root[tree]
        missing = set(branches) - set(data.keys())
        if missing:
            raise ValueError(f'{name}: missing loose ROOT branches {sorted(missing)}')
        for arrays in data.iterate(branches, step_size='64 MB', library='np'):
            chunk = select_chunk(arrays, name, limits)
            if len(chunk['bin']):
                chunks.append(chunk)
    events = {key: np.concatenate([chunk[key] for chunk in chunks]) if chunks
              else np.array([], dtype=bool if key == 'theta' else float) for key in FIELDS}
    print(f'{name}: {len(events["bin"]):,} combinations before the angular cut', flush=True)
    return name, events


def subsets(events):
    return [{key: data[events['bin'] == i] for key, data in events.items() if key != 'bin'}
            for i in range(N_BINS)]


def opening_limit(rgb):
    count = np.count_nonzero(rgb['theta'])
    angles = rgb['opening_angle']
    finite = angles[np.isfinite(angles)]
    if count == 0:
        return None
    if count > len(finite):
        raise ValueError('RGB has fewer valid opening angles than nominal theta passes')
    return float(np.partition(finite, count - 1)[count - 1])


def histogram(values, edges):
    finite = values[np.isfinite(values)]
    return dict(counts=np.histogram(finite, edges)[0].tolist(),
                underflow=int(np.count_nonzero(finite < edges[0])),
                overflow=int(np.count_nonzero(finite > edges[-1])),
                nonfinite=len(values)-len(finite))


def summarize(events):
    targets = {target: subsets({key: np.concatenate([events[name][key] for name in names])
                                for key in FIELDS}) for target, names in TARGETS.items()}
    rows = []
    for i, rgb in enumerate(targets['D2']):
        cut = opening_limit(rgb)
        x_bin, t_bin = divmod(i, len(TP)-1)
        row = dict(bin=i+1, xB=XB[x_bin:x_bin+2].tolist(), minus_tprime=TP[t_bin:t_bin+2].tolist(),
                   opening_angle_max_deg=cut, targets={})
        for target, fine in targets.items():
            data = fine[i]
            theta = data['theta']
            masks = {'before': np.ones(len(theta), dtype=bool), 'theta': theta}
            if cut is not None:
                masks['opening'] = np.isfinite(data['opening_angle']) & (data['opening_angle'] <= cut)
            row['targets'][target] = dict(
                counts={key: int(mask.sum()) for key, mask in masks.items()},
                overlap=int(np.count_nonzero(theta & masks['opening'])) if cut is not None else None,
                histograms={var: {key: histogram(data[var][mask], edges) for key, mask in masks.items()}
                            for var, (_, edges) in VARIABLES.items()})
        rows.append(row)
    return rows


def render(output, rows, histogram_edges):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    for var, (label, _) in VARIABLES.items():
        edges = histogram_edges[var]
        limits, ticks = PLOT_AXES[var]
        fig, axes = plt.subplots(len(XB)-1, len(TP)-1, figsize=(15, 10.5),
                                 sharex=True, layout='constrained')
        selections = (('before', '-'),) if var == 'opening_angle' else (
            ('before', ':'), ('theta', '--'), ('opening', '-'))
        for ax, row in zip(axes.flat, rows):
            for target, (_, color) in STYLES.items():
                sample = row['targets'][target]
                total = sample['counts']['before']
                if not total:
                    continue
                for selection, style in selections:
                    hist = sample['histograms'][var].get(selection)
                    if hist is not None:
                        ax.stairs(np.array(hist['counts']) / total, edges,
                                  color=color, linestyle=style, linewidth=1)
            cut = row['opening_angle_max_deg']
            if var == 'opening_angle' and cut is not None:
                ax.axvline(cut, color='.5', linestyle='--', linewidth=1)
            x0, x1 = row['xB']
            t0, t1 = row['minus_tprime']
            ax.set_title(rf'${x0:.2f}\leq x_B<{x1:.2f}$, ${t0:.2f}\leq -t^\prime<{t1:.2f}$',
                         fontsize=8)
            ax.set(xticks=ticks, xlim=limits, ylim=(0, None))
            ax.tick_params(labelsize=8)
        handles = [Line2D([], [], color=color, label=target) for target, color in STYLES.values()]
        if var == 'opening_angle':
            handles.append(Line2D([], [], color='.5', linestyle='--', label='RGB-matched cut'))
        else:
            for name, style in selections:
                description = {'before': 'Before angle cut', 'theta': 'Nominal polar-angle cut',
                               'opening': 'Trial opening-angle cut'}[name]
                handles.append(Line2D([], [], color='.35', linestyle=style, label=description))
        fig.legend(handles=handles, loc='outside upper center', ncol=len(handles), fontsize=9)
        fig.supxlabel(label)
        fig.supylabel('Fraction of pre-angle combinations per histogram bin')
        fig.savefig(output/f'{var}.png', dpi=200)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--source', type=Path)
    mode.add_argument('--plot-only', action='store_true',
                      help='Regenerate PNGs from the study JSON already under --output')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=12)
    args = parser.parse_args()
    if args.plot_only:
        output = args.output/'internal'/'opening_angle_z'
        saved = json.loads((output/'opening_angle_z.json').read_text())
        render(output, saved['bins'], saved['histogram_edges'])
        print(f'Updated plots in {output.resolve()}', flush=True)
        return
    if args.workers < 1:
        parser.error('Require at least one worker')
    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json',
                                    verify_files=False)
    selection = ChannelSelection(registry['cut_file'])
    config = json.loads((BASE/'imports/datasets.json').read_text())
    tree, paths = resolve_inputs(args.source, None, config)
    jobs = [(name, path, tree, selection.groups[selection.group(name)]['bins'])
            for name, path in paths.items()]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        rows = summarize(dict(pool.map(scan, jobs)))
    output = study_dir(args.output, 'opening_angle_z')
    histogram_edges = {var: edges.tolist() for var, (_, edges) in VARIABLES.items()}
    save(output/'opening_angle_z.json', dict(
        cutset_id=registry['cutset_id'],
        selection='Nominal quality, missing-mass, and missing-momentum cuts. '
                  'RGB Fall 2019 runs 11284–11300 excluded. '
                  'Trial opening-angle threshold retains the nominal pooled RGB count '
                  'per fine bin, including any ties at the threshold.',
        xF_definition='Proton xF reconstructed from corrected tracks as 2*p_parallel_cm/W '
                      'in the stationary-neutron gamma*-n center of mass. '
                      'Pion xF is the stored xF2 branch.',
        sources={name: str(path) for name, path in paths.items()},
        histogram_edges=histogram_edges,
        bins=rows))
    render(output, rows, histogram_edges)
    print(f'Opening-angle and hadron-kinematics diagnostics saved in {output.resolve()}', flush=True)


if __name__ == '__main__':
    main()
