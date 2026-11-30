#!/usr/bin/env python3
"""Preliminary detected-proton release from the completed loose analysis."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
import shutil
import subprocess
from pathlib import Path
import sys

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
os.environ['MPLBACKEND'] = 'Agg'

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
for folder in ('asymmetry_extraction', 'asymmetry_extraction/three_bin_study',
               'dilution_factor', 'channel_selection'):
    sys.path.insert(0, str(BASE/folder))

from inputs import load, PERIODS
from kinematics import XB, TP
from likelihood import fit, NAMES
from joint_period_fit import replica_bin
from release_studies import organize_existing, study_dir

TP_GROUPS = ((0,), (1,), (2, 3), (4, 5))


def slices(groups, names, members):
    result = []
    for name in names:
        group = groups[name]
        events = group['events']
        keep = np.isin(events['bin'], members)
        if keep.any():
            result.append(dict(events={key: value[keep] for key, value in events.items()},
                               states=group['states']))
    if not result:
        raise ValueError(f'No events in {names}, fine bins {members}')
    return result


def binned_check(groups):
    """Fit 12 helicity-asymmetry points using their event-averaged sensitivity."""
    events = {key: np.concatenate([g['events'][key] for g in groups])
              for key in ('phi', 'pb', 'rw', 'h')}
    phi = events['phi']
    index = np.minimum((phi*12/(2*np.pi)).astype(int), 11)
    count = np.bincount(index, minlength=12)
    signed = np.bincount(index, weights=events['h'], minlength=12)
    sensitivity = np.bincount(index, weights=events['pb']*events['rw']*np.sin(phi),
                              minlength=12)
    use = (count > 1) & (np.abs(signed) < count)
    n = count[use]
    y, x = signed[use]/n, sensitivity[use]/n
    variance = (1-y*y)/n
    information = np.sum(x*x/variance)
    if information <= 0 or use.sum() < 2:
        return dict(status='invalid')
    value = np.sum(x*y/variance)/information
    return dict(status='valid', value=float(value), stat=float(information**-.5),
                chi2=float(np.sum((y-x*value)**2/variance)), ndf=int(use.sum()-1))


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, help='Completed loose analysis directory')
    p.add_argument('--output', type=Path, default=BASE/'output_preliminary_final')
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--replicas', type=int, default=2000)
    p.add_argument('--replot-asymmetries', action='store_true',
                   help='Redraw the asymmetry figures from saved release CSV and binning')
    p.add_argument('--refresh-plots', action='store_true', help='Reuse saved release fits and dilution; rerun internal diagnostics')
    p.add_argument('--loose-input-root', type=Path,
                   help='Also run the pre-exclusivity BSA study from these loose ROOT files')
    p.add_argument('--exclusivity-work', type=Path,
                   help='Also run the 1σ and 3σ study using this scratch directory')
    a = p.parse_args()
    if a.workers < 1 or a.replicas < 2:
        p.error('Require positive workers and at least two replicas')
    if a.replot_asymmetries:
        with (a.output/'measurements.csv').open() as stream:
            rows = [dict(row, bin=int(row['bin']), value=float(row['value']), stat=float(row['stat']))
                    for row in csv.DictReader(stream)]
        provenance = json.loads((a.output/'provenance.json').read_text())
        plot_asymmetries(a.output, rows, provenance['projections'])
        return
    if a.source is None:
        p.error('--source is required unless redrawing saved asymmetries')
    source = a.source.resolve()
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    organize_existing(out)
    if a.refresh_plots:
        maggie = study_dir(out, 'maggie')
        comparison = maggie/'rgb_fit_comparison.json'
        if comparison.exists():
            plot_rgb_comparison(maggie, json.loads(comparison.read_text()))
        with (out/'measurements.csv').open() as stream:
            rows = [dict(row, bin=int(row['bin']), value=float(row['value']), stat=float(row['stat']))
                    for row in csv.DictReader(stream)]
        provenance = json.loads((out/'provenance.json').read_text())
        plot(out, rows, provenance['projections'], source)
        diagnostics(source, out, a.run_info, provenance['projections'], rows,
                    provenance['identity'])
        run_additional_studies(a, source, out)
        return
    groups, _, audit, identity = load(
        source/'channel_selection/selected_inputs.json', a.run_info,
        source/'dilution_factor/joint_period_method1.json', BASE/'channel_selection')
    material = json.loads((source/'dilution_factor/method1.json').read_text())
    if material['cutset_id'] != identity['cutset_id']:
        raise ValueError('Material counts and selected events have different cut sets')
    xb = [list(range(i*6+1, i*6+7)) for i in range(4)]
    tp = [[i*6+j+1 for i in range(4) for j in columns] for columns in TP_GROUPS]
    projections = {'xB': (xb, XB.tolist()), 'minus_tprime': (tp, TP[[0,1,2,4,6]].tolist())}
    fine = []
    comparisons = []
    for b in range(1, 25):
        sample = slices(groups, PERIODS[:3], [b])
        result = fit(sample, (1., 0.), fixed_uu=(0., 0.))
        check = binned_check(sample)
        comparisons.append(dict(bin=b, likelihood=result, chi2=check))
        if result['status'] == 'valid':
            fine.append(dict(scope='RGB', axis='2D', bin=b, observable=NAMES[2],
                             value=result['values'][2], stat=result['errors'][2],
                             events=result['events']))
    internal = study_dir(out, 'maggie')
    save(internal/'rgb_fit_comparison.json', comparisons)
    plot_rgb_comparison(internal, comparisons)
    exclusivity_dir = out/'exclusivity'
    exclusivity_dir.mkdir(exist_ok=True)
    from selection import load_selected_inputs
    registry = load_selected_inputs(source/'channel_selection/selected_inputs.json')
    cut_file = Path(registry['cut_file'])
    shutil.copy2(cut_file, exclusivity_dir/cut_file.name)
    for image in sorted((cut_file.parent/'fits').glob('*/*.png')):
        destination = exclusivity_dir/image.parent.name
        destination.mkdir(exist_ok=True)
        shutil.copy2(image, destination/image.name)
    rows = list(fine)
    for axis, (members, edges) in projections.items():
        counts = [dict(item, selected_counts=[
            sum(item['selected_counts'][b-1] for b in ids) for ids in members])
                  for item in material['inputs']]
        jobs = [(dict(inputs=counts), i, a.replicas, 20261128) for i in range(4)]
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            results = list(pool.map(replica_bin, jobs))
        dilution = [row for row, _ in results]
        period, transfer = dilution_checks(counts, a.replicas)
        save(out/f'dilution_{axis}.json', dict(edges=edges, inputs=counts, bins=dilution,
                                              periods=period, transfer=transfer))
        fits = []
        for b, (ids, df) in enumerate(zip(members, dilution), 1):
            sample = slices(groups, PERIODS[3:], ids)
            result = fit(sample, (df['df'], df['stat_std']), fixed_uu=(0., 0.))
            fits.append(dict(bin=b, fine_bins=ids, **result))
            if result['status'] == 'valid':
                for j in range(2, 7):
                    rows.append(dict(scope='RGC', axis=axis, bin=b, observable=NAMES[j],
                                     value=result['values'][j], stat=result['errors'][j],
                                     events=result['events']))
        save(out/f'fits_{axis}.json', fits)
    save(out/'provenance.json', dict(identity=identity, samples=audit,
        xB_edges=XB.tolist(), fine_tprime_edges=TP.tolist(), projections=projections))
    with (out/'measurements.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=['scope','axis','bin','observable','value','stat','events'])
        writer.writeheader()
        writer.writerows(rows)
    plot(out, rows, projections, source)
    diagnostics(source, out, a.run_info, projections, rows, identity, groups)
    run_additional_studies(a, source, out)


def run_additional_studies(args, source, out):
    run_info = ['--run-info', str(args.run_info.resolve())]
    if args.loose_input_root is not None:
        subprocess.run([sys.executable, str(HERE/'loose_bsa.py'),
                        '--source', str(source), '--input-root', str(args.loose_input_root),
                        '--output', str(out), '--workers', str(args.workers),
                        *run_info], check=True)
    if args.exclusivity_work is not None:
        subprocess.run([sys.executable, str(HERE/'exclusivity_systematic.py'),
                        '--source', str(source), '--release', str(out),
                        '--work', str(args.exclusivity_work.resolve()),
                        '--workers', str(args.workers), '--replicas', str(args.replicas),
                        *run_info], check=True)


def plot_rgb_comparison(output, comparisons):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True,
                             layout='constrained')
    for i, ax in enumerate(axes.flat):
        ax.axhline(0, color='.65', lw=1)
        for method, label, marker, color, offset in (
            ('likelihood', 'Hayward', 'o', 'black', -.014),
            ('chi2', 'Kerr', 's', 'tab:blue', .014),
        ):
            x, values, errors = [], [], []
            for comparison in comparisons[i*6:(i+1)*6]:
                result = comparison[method]
                if result['status'] != 'valid':
                    continue
                j = (comparison['bin']-1) % 6
                x.append((TP[j]+TP[j+1])/2+offset)
                values.append(result['values'][2] if method == 'likelihood' else result['value'])
                errors.append(result['errors'][2] if method == 'likelihood' else result['stat'])
            ax.errorbar(x, values, yerr=errors, fmt=marker, color=color, capsize=3,
                        label=label)
        ax.set(title=rf'${XB[i]:.2f}<x_B<{XB[i+1]:.2f}$', xlim=(0,1.2),
               ylim=(-.2,.2), yticks=np.arange(-2,3)/10)
    axes.flat[0].legend(fontsize=9)
    fig.supxlabel(r"$-t'$ (GeV$^2$)")
    fig.supylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    fig.savefig(output/'rgb_fit_comparison.png', dpi=300)
    plt.close(fig)


def dilution_checks(inputs, replicas):
    from model import method1, transfer_ratio

    rng = np.random.default_rng(20261128)
    rates, draws = {}, {}
    for item in inputs:
        _, period, target = item['dataset'].split('_')
        counts = np.asarray(item['selected_counts'])
        charge = item['charge']
        rates.setdefault(period, {})[target] = counts/charge
        draws.setdefault(period, {})[target] = rng.poisson(counts, (replicas, len(counts)))/charge

    def summarize(values, samples):
        return [dict(bin=i+1, value=float(v) if np.isfinite(v) else None,
                     stat=float(np.std(valid, ddof=1)) if len(valid)>1 else None,
                     finite_replicas=len(valid))
                for i, (v, column) in enumerate(zip(values, samples.T))
                for valid in [column[np.isfinite(column)]]]

    transfer = transfer_ratio(rates['spring2023'])
    transfer_draws = transfer_ratio(draws['spring2023'])
    periods = {}
    for name in rates:
        measured = name == 'spring2023'
        nominal = method1(rates[name], None if measured else transfer)
        sampled = method1(draws[name], None if measured else transfer_draws)
        periods[name] = summarize(nominal['dilution'], sampled['dilution'])
    return periods, summarize(transfer, transfer_draws)


def plot_asymmetries(out, rows, projections):
    import matplotlib.pyplot as plt
    from plots import mark

    labels = [r'$F_{LU}^{\sin\phi}/F_{UU}$', r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$',
              r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$', r'$F_{LL,\mathrm{lab}}/F_{UU}$',
              r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$']

    def points(ax, sample, centers):
        ax.axhline(0, color='.65', lw=1)
        ax.errorbar([centers[r['bin']] for r in sample], [r['value'] for r in sample],
                    yerr=[r['stat'] for r in sample], fmt='o', color='black', capsize=3)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    for i, ax in enumerate(axes.flat):
        centers = {i*6+j+1: (TP[j]+TP[j+1])/2 for j in range(6)}
        points(ax, [r for r in rows if r['scope']=='RGB' and r['bin'] in centers], centers)
        ax.set(xlim=(0,1.2), ylim=(-.4,.4), ylabel=labels[0], title=rf'${XB[i]:.2f}<x_B<{XB[i+1]:.2f}$', xlabel=r"$-t'$ (GeV$^2$)")
    fig.suptitle(r'RGB deuterium · $F_{LU}^{\sin\phi}/F_{UU}$')
    mark(fig)
    fig.tight_layout()
    fig.savefig(out/'RGB_LU.png', dpi=300)
    plt.close(fig)

    for axis, (_, edges) in projections.items():
        centers = {i+1: (lo+hi)/2 for i, (lo, hi) in enumerate(zip(edges, edges[1:]))}
        fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True)
        for j, (ax, name) in enumerate(zip(axes.flat, NAMES[2:])):
            points(ax, [r for r in rows if r['axis']==axis and r['observable']==name], centers)
            ax.set(ylabel=labels[j], xlim=((.1,.6) if axis=='xB' else (0,1.2)), ylim=(-.4,.4) if j<3 else (-.4,1), xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
        axes[0, 2].tick_params(axis="x", labelbottom=True)
        axes.flat[-1].set_visible(False)
        fig.suptitle(r'RGC polarized ND$_3$')
        mark(fig)
        fig.tight_layout()
        fig.savefig(out/f'RGC_{axis}.png', dpi=300)
        plt.close(fig)


def plot(out, rows, projections, source):
    import matplotlib.pyplot as plt
    import uproot
    from selection import load_selected_inputs

    plot_asymmetries(out, rows, projections)
    registry = load_selected_inputs(source/'channel_selection/selected_inputs.json')
    for axis, (_, edges) in projections.items():
        centers = {i+1: (lo+hi)/2 for i, (lo, hi) in enumerate(zip(edges, edges[1:]))}
        diagnostics = json.loads((out/f'dilution_{axis}.json').read_text())
        dilution = diagnostics['bins']
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.errorbar([centers[r['bin']] for r in dilution], [r['df'] for r in dilution],
                    yerr=[r['stat_std'] for r in dilution], fmt='o', color='black', capsize=3)
        ax.set(xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)",
               ylabel=r'Dilution factor $D_f$', ylim=(.2,.5), xlim=((.1,.6) if axis=='xB' else (0,1.2)))
        fig.tight_layout()
        fig.savefig(out/f'dilution_{axis}.png', dpi=300)
        plt.close(fig)

        xlabel = r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)"
        for suffix, series, ylabel in (
            ('periods', diagnostics['periods'], r'Dilution factor $D_f$'),
            ('transfer', {'Spring 2023': diagnostics['transfer']}, 'CD₂ / CH₂ charge-normalized yield'),
        ):
            if suffix == 'transfer':
                fig, (left, ax) = plt.subplots(1, 2, figsize=(10, 4), layout='constrained')
                for item in diagnostics['inputs']:
                    if item['dataset'] in ('RGC_spring2023_CD2','RGC_spring2023_CH2'):
                        branch = 'x' if axis == 'xB' else 'tprime'
                        fine_edges = np.linspace(0, .6 if axis == 'xB' else 1.25, 61)
                        with uproot.open(registry['files'][item['dataset']]['path']) as root:
                            values = root[registry['tree']][branch].array(library='np')
                        values = values if axis == 'xB' else -values
                        counts = np.histogram(values, fine_edges)[0]
                        left.stairs(counts/item['charge'], fine_edges,
                                    label=item['dataset'].rsplit('_',1)[1])
                left.set(xlabel=xlabel, ylabel='Selected yield / charge',
                         xlim=((.1,.6) if axis=='xB' else (0,1.2)))
                left.legend()
            else:
                fig, ax = plt.subplots(figsize=(6, 4), layout='constrained')
                ax.set_ylim(.2,.5)
            for marker, (label, values) in zip(('o','s','^'), series.items()):
                valid = [r for r in values if r['value'] is not None and r['stat'] is not None]
                shift = {'summer2022': -1, 'spring2023': 1}.get(label, 0)
                ax.errorbar([centers[r['bin']]+shift*.07*(edges[r['bin']]-edges[r['bin']-1])
                             for r in valid],
                            [r['value'] for r in valid], yerr=[r['stat'] for r in valid],
                            fmt=marker, capsize=3, label=label)
            ax.set(xlabel=xlabel, ylabel=ylabel, xlim=((.1,.6) if axis=='xB' else (0,1.2)))
            ax.legend()
            fig.savefig(out/f'dilution_{axis}_{suffix}.png', dpi=300)
            plt.close(fig)


def diagnostics(source, out, run_info, projections, rows, identity, groups=None):
    import matplotlib.pyplot as plt
    import uproot
    from kinematics import ME, MP, MPI, track, mass2
    from selection import load_selected_inputs

    internal = study_dir(out, 'target_comparison')
    missing_pion = study_dir(out, 'missing_pion')
    registry_path = source/'channel_selection/selected_inputs.json'
    registry = load_selected_inputs(registry_path)
    if registry['cutset_id'] != identity['cutset_id']:
        raise ValueError('Selected files and saved release use different cuts')
    if groups is None:
        groups, _, _, current = load(registry_path, run_info,
            source/'dilution_factor/joint_period_method1.json', BASE/'channel_selection')
        if current != identity:
            raise ValueError('Current selected inputs differ from the saved release provenance')
    fig, axes = plt.subplots(1,2,figsize=(10,4),sharey=True,layout='constrained')
    checks = {}
    for ax, (axis, (members, edges)) in zip(axes, projections.items()):
        edges = np.asarray(edges)
        centers = (edges[:-1]+edges[1:])/2
        checks[axis] = []
        for i, ids in enumerate(members):
            result = fit(slices(groups, PERIODS[:3], ids), (1.,0.), fixed_uu=(0.,0.))
            checks[axis].append(result)
            if result['status']=='valid':
                ax.errorbar(centers[i], result['values'][2], yerr=result['errors'][2],
                            fmt='s', color='tab:blue', capsize=3, label='RGB' if i==0 else None)
        rgc = [r for r in rows if r['scope']=='RGC' and r['axis']==axis and r['observable']==NAMES[2]]
        ax.errorbar([centers[r['bin']-1] for r in rgc], [r['value'] for r in rgc],
                    yerr=[r['stat'] for r in rgc],fmt='o',color='black',capsize=3,label='RGC')
        ax.axhline(0,color='.65',lw=1)
        ax.set(xlim=((.1,.6) if axis=='xB' else (0,1.2)),ylim=(-.2,.3), yticks=np.arange(-2,4)/10,
               xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
        ax.legend()
    axes[0].set_ylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    fig.savefig(internal/'rgb_rgc_lu.png',dpi=300)
    plt.close(fig)
    save(internal/'rgb_projected_fits.json', checks)

    fig, axes = plt.subplots(1,2,figsize=(10,4),layout='constrained')
    columns = ['beam_energy','x','tprime']+[f'{particle}_{field}' for particle in ('e','p1','p2')
                               for field in ('p','theta','phi')]
    variables = [('x', np.linspace(.1,.6,51), r'$x_B$'),
                 ('tprime', np.linspace(.05,1.25,61), r"$-t'$ (GeV$^2$)")]
    mass_labels = (r'$M(p\pi^+_{\rm assumed})$',r'$M(\pi^-\pi^+_{\rm assumed})$')
    profiles, profile_axes = plt.subplots(2, 2, figsize=(10,7), layout='constrained')
    profile_edges = (np.linspace(1,1.4,9), np.linspace(.25,2.2,40))
    detected, detected_axes = plt.subplots(1, 2, figsize=(10, 4), layout='constrained')
    detected_edges = np.linspace(1.075, 2.8, 116)
    low_t_edges = projections['minus_tprime'][1][:2]
    for names, label in ((PERIODS[:3],'RGB'), (PERIODS[3:],'RGC')):
        detected_counts = np.zeros((2, len(detected_edges)-1), dtype=int)
        edges = [np.linspace(1,2.5,151), np.linspace(2*MPI,2.5,209)]
        total = np.zeros(2,dtype=int)
        above_old_edge = 0
        moments = [[np.zeros((3,len(e)-1)) for _ in variables] for e in profile_edges]
        correlations = [[np.zeros((len(e)-1,len(me)-1)) for _,e,_ in variables] for me in edges]
        counts = [np.zeros(len(e)-1,dtype=int) for e in edges]
        for name in names:
            with uproot.open(registry['files'][name]['path']) as root:
                for a in root[registry['tree']].iterate(columns,library='np',step_size='32 MB'):
                    electron, proton, pion = (track(a,p,m) for p,m in [('e',ME),('p1',MP),('p2',MPI)])
                    detected_mass = np.sqrt(np.maximum(0, mass2(proton+pion)))
                    low_t = (-a['tprime'] >= low_t_edges[0]) & (-a['tprime'] < low_t_edges[1])
                    detected_counts[0] += np.histogram(detected_mass, detected_edges)[0]
                    detected_counts[1] += np.histogram(detected_mass[low_t], detected_edges)[0]
                    missing = -(electron+proton+pion)[:,1:]
                    missing[:,2] += np.sqrt(a['beam_energy']**2-ME**2)
                    positive = np.column_stack((np.sqrt(MPI**2+(missing**2).sum(axis=1)),missing))
                    for i, partner in enumerate((proton,pion)):
                        mass = np.sqrt(np.maximum(0,mass2(positive+partner)))
                        total[i] += np.isfinite(mass).sum()
                        if i == 1:
                            above_old_edge += np.count_nonzero(np.isfinite(mass) & (mass > 1.8))
                        counts[i] += np.histogram(mass,edges[i])[0]
                        for j,(key,bins,_) in enumerate(variables):
                            values = a[key] if key == 'x' else -a[key]
                            finite = np.isfinite(values) & np.isfinite(mass)
                            for order in range(3):
                                moments[i][j][order] += np.histogram(
                                    mass[finite], profile_edges[i], weights=values[finite]**order)[0]
                            correlations[i][j] += np.histogram2d(values,mass,bins=(bins,edges[i]))[0]
        for ax, hist in zip(detected_axes, detected_counts):
            ax.stairs(hist/max(hist.sum(), 1), detected_edges, label=label)
        for ax, bins, hist, n in zip(axes,edges,counts,total):
            ax.stairs(hist/max(n,1),bins,label=label)
        print(f'{label}: {above_old_edge:,} dipion entries above 1.8 GeV, '
              f'{total[1]-counts[1].sum():,} outside the extended histogram', flush=True)
        maps, panels = plt.subplots(2,2,figsize=(10,7),layout='constrained')
        for i in range(2):
            for j,(key,bins,xlabel) in enumerate(variables):
                panel = panels[i,j]
                hist = correlations[i][j]
                norm = hist.sum(axis=1,keepdims=True)
                fraction = np.divide(hist,norm,out=np.zeros_like(hist),where=norm>0)
                positive = np.ma.masked_less_equal(fraction, 0)
                mesh = panel.pcolormesh(edges[i],bins,positive,shading='flat', vmin=0)
                panel.axvline((1.232,.775)[i],color='white',ls='--',lw=1)
                panel.set(xlabel=mass_labels[i]+' (GeV)',ylabel=xlabel,
                          xlim=(1,1.4) if i==0 else (2*MPI,2.2),
                          ylim=((.1,.6) if key=='x' else (0,1.2)))
                counts, sums, squares = moments[i][j]
                keep = counts > 1
                mean = sums[keep]/counts[keep]
                variance = np.maximum(0, (squares[keep]-counts[keep]*mean**2)/(counts[keep]-1))
                axis = profile_axes[i,j]
                mass_centers = (profile_edges[i][1:]+profile_edges[i][:-1])/2
                axis.errorbar(mass_centers[keep], mean, yerr=np.sqrt(variance/counts[keep]),
                              fmt='o-', ms=3, capsize=2, label=label)
                axis.set(xlabel=mass_labels[i]+' (GeV)', ylabel='Mean '+xlabel,
                         ylim=(.1,.6) if key=='x' else (0,1.2),
                         xlim=(profile_edges[i][0], profile_edges[i][-1]))
                maps.colorbar(mesh,ax=panel,label='Fraction within kinematic slice')
        maps.suptitle(label+' selected combinations')
        maps.savefig(missing_pion/f'assumed_missing_pi_plus_correlations_{label}.png',dpi=300)
        plt.close(maps)
    for i, row in enumerate(profile_axes):
        for axis in row:
            axis.axvline((1.232,.775)[i],color='.5',ls='--',lw=1)
    profile_axes[0,0].legend()
    profiles.savefig(missing_pion/'assumed_missing_pi_plus_kinematic_means.png',dpi=300)
    plt.close(profiles)
    axes[0].set_xlim(1,1.6)
    axes[1].set_xlim(2*MPI,2.5)
    for ax, label, resonance in zip(axes,(r'$M(p\pi^+_{\rm assumed})$',r'$M(\pi^-\pi^+_{\rm assumed})$'),(1.232,.775)):
        resonance_label = r'$\Delta^{++}$ mass' if ax is axes[0] else r'$\rho^0$ mass'
        ax.axvline(resonance,color='.45',ls='--',label=resonance_label)
        ax.set(xlabel=label+' (GeV)',ylabel='Fraction of selected combinations per bin')
        ax.legend()
    fig.savefig(missing_pion/'assumed_missing_pi_plus.png',dpi=300)
    for ax, title in zip(detected_axes, ('All nominal bins', r'Lowest $-t^\prime$ bin')):
        ax.set(title=title, xlabel=r'$M(p\pi^-)$ (GeV)', ylabel='Fraction per bin')
        ax.legend()
    detected.savefig(missing_pion/'detected_proton_pion_mass.png', dpi=300)
    plt.close(detected)
    plt.close(fig)


    from lu_background_checks import polyethylene_check, run_background_checks
    from lu_model_checks import run_common_windows, run_model_checks

    polyethylene_check(out, registry, run_info, projections)
    run_background_checks(out, registry, groups, run_info, projections['minus_tprime'], rows)
    run_model_checks(out, groups, projections, slices, study_dir(out, "fit_model"))
    run_common_windows(out, registry, groups, projections, slices, study_dir(out, "exclusivity"), checks, rows)
    plot_period_lu(out, groups, projections)
    plot_kinematic_means(out, registry, projections)
    mass_cut_study(source, out, registry, groups, projections, checks)


def mass_cut_study(source, out, registry, groups, projections, nominal_rgb):
    import matplotlib.pyplot as plt
    import uproot
    from matplotlib.lines import Line2D
    from scipy.stats import chi2
    from kinematics import ME, MP, MPI, track, mass2

    selected = [{}, {}, {}, {}]
    common_q2 = {}
    columns = ['Q2','beam_energy','analysis_bin','runnum','evnum'] + [
        f'{particle}_{field}' for particle in ('e','p1','p2') for field in ('p','theta','phi')]
    for name in sorted(groups):
        with uproot.open(registry['files'][name]['path']) as root:
            a = root[registry['tree']].arrays(columns,library='np')
        electron, proton, pion = (track(a,key,m) for key,m in [('e',ME),('p1',MP),('p2',MPI)])
        missing = -(electron+proton+pion)[:,1:]
        missing[:,2] += np.sqrt(a['beam_energy']**2-ME**2)
        positive = np.column_stack((np.sqrt(MPI**2+(missing**2).sum(axis=1)),missing))
        events = groups[name]['events']
        for branch,key in [('analysis_bin','bin'),('runnum','runnum'),('evnum','evnum')]:
            if not np.array_equal(a[branch],events[key]):
                raise ValueError(f'{name}: event alignment mismatch')
        common_q2[name] = a['Q2'] > 1.5
        for index, (target, partner, threshold, below) in enumerate(zip(selected,(proton,pion,proton,pion),(1.12,1.1,1.12,1.1),(True,False,False,True))):
            squared = mass2(positive+partner)
            keep = np.isfinite(squared) & (squared >= 0)
            if index < 2:
                keep &= (squared < threshold**2) if below else (squared > threshold**2)
            else:
                keep &= (squared <= threshold**2) if below else (squared >= threshold**2)
            target[name] = keep

    common_q2_lu(out, groups, projections, common_q2)

    fig, axes = plt.subplots(2,2,figsize=(12,10),layout='constrained')
    results = {}
    titles = (r'$M(p\pi^+_{\rm assumed})<1.12$ GeV', r'$M(\pi^-\pi^+_{\rm assumed})>1.10$ GeV')
    complements = (titles[0].replace('<',r'\geq '), titles[1].replace('>',r'\leq '))
    for col, axis in enumerate(('xB','minus_tprime')):
        members, edges = projections[axis]
        edges = np.asarray(edges)
        nominal_rgc = json.loads((out/f'fits_{axis}.json').read_text())
        dilution_rows = json.loads((out/f'dilution_{axis}.json').read_text())['bins']
        nominal_dilution = {row['bin']: row for row in dilution_rows}
        samples = [
            {name: dict(events={k:v[masks[name]] for k,v in group['events'].items()},
                        states=group['states']) for name,group in groups.items()}
            for masks in (selected[col], selected[col+2])
        ]
        results[axis] = []
        comparisons = {scope: {} for scope in ('RGB','RGC')}
        for i, ids in enumerate(members):
            cuts = {}
            for row, (scope,names,nominal) in enumerate((
                ('RGB',PERIODS[:3],nominal_rgb[axis][i]),('RGC',PERIODS[3:],nominal_rgc[i])
            )):
                fits_by_cut = []
                for restricted in samples:
                    dilution = None
                    try:
                        sample = slices(restricted,names,ids)
                        factor = (1.,0.)
                        if scope=='RGC':
                            dilution = nominal_dilution[i+1]
                            if not 0 < dilution['df'] < 1:
                                raise ValueError('Dilution is outside the physical interval')
                            factor = (dilution['df'],dilution['stat_std'])
                        cut = fit(sample,factor,fixed_uu=(0.,0.))
                    except (ValueError,RuntimeError,np.linalg.LinAlgError) as error:
                        cut = dict(status='invalid',reason=str(error))

                    fits_by_cut.append(dict(fit=cut, dilution=dilution, dilution_source='nominal full sample' if scope=='RGC' else None))
                cuts[scope] = dict(mass_cut=fits_by_cut[0], complement=fits_by_cut[1])
                left, right = (entry['fit'] for entry in fits_by_cut)
                if left['status'] == right['status'] == 'valid':
                    for j in ((2,) if scope=='RGB' else (2,3)):
                        variance = left['errors'][j]**2 + right['errors'][j]**2
                        if scope=='RGC':
                            variance -= (2*dilution['stat_std']**2
                                         * left['dilution_derivative'][j]
                                         * right['dilution_derivative'][j])
                        if variance > 0 and np.isfinite(variance):
                            delta = left['values'][j]-right['values'][j]
                            comparisons[scope].setdefault(j, []).append((i+1, delta**2/variance))
                ax = axes[row,col]
                center = (edges[i]+edges[i+1])/2
                width = edges[i+1]-edges[i]
                for j, label, color in ([(2,'LU','tab:blue')] if row==0 else
                                         [(2,'LU','tab:blue'),(3,'UL','tab:orange')]):
                    for mode, result, marker, shift in (
                        ('Nominal',nominal,'o',-.07),(titles[col],fits_by_cut[0]['fit'],'s',0),
                        (complements[col],fits_by_cut[1]['fit'],'^',.07)):
                        if result['status']=='valid':
                            offset = shift + (.065 if j==3 else 0)
                            ax.errorbar(center+offset*width,result['values'][j],yerr=result['errors'][j],
                                        fmt=marker,mfc='white' if mode=='Nominal' else color,
                                        color=color,capsize=3,label=mode if row==0 else f'{label} {mode}')
            results[axis].append(dict(bin=i+1, fine_bins=ids, fits=cuts))
        for row, scope in enumerate(('RGB','RGC')):
            ax = axes[row,col]
            ax.axhline(0,color='.65',lw=1)
            ax.set(title=scope,ylim=(-.2,.2) if row==0 else (-.4,.4),
                   xlim=(.1,.6) if col==0 else (0,1.2),
                   xlabel=r'$x_B$' if col==0 else r"$-t'$ (GeV$^2$)",
                   ylabel=r'$F_{LU}^{\sin\phi}/F_{UU}$' if row==0 else r'$F_{xy}^{\sin\phi}$')
            handles,labels = ax.get_legend_handles_labels()
            unique = dict(zip(labels,handles))
            summary = {}
            for j in ((2,) if scope=='RGB' else (2,3)):
                contributions = comparisons[scope].get(j, [])
                label = 'LU' if j==2 else 'UL'
                if contributions:
                    statistic = sum(value for _, value in contributions)
                    ndf = len(contributions)
                    probability = float(chi2.sf(statistic, ndf))
                    summary[label] = dict(chi2=statistic, ndf=ndf, p_value=probability,
                                          bins=[b for b,_ in contributions])
                    caption = rf'{label} subsets: $\chi^2/\mathrm{{ndf}}={statistic:.2f}/{ndf}$, $p={probability:.3g}$'
                else:
                    caption = f'{label} subsets: comparison unavailable'
                unique[caption] = Line2D([], [], linestyle='none')
            ax.legend(unique.values(),unique.keys(),fontsize=7,ncol=2,
                      loc='upper center',bbox_to_anchor=(.5,-.17),frameon=False)
            results[axis][0].setdefault('subset_comparison', {})[scope] = summary
    fig.savefig(study_dir(out, 'missing_pion')/'assumed_missing_pi_plus_mass_cut_fits.png',dpi=300)
    plt.close(fig)
    save(study_dir(out, 'missing_pion')/'assumed_missing_pi_plus_mass_cut_fits.json',results)


def common_q2_lu(out, groups, projections, masks):
    """Apply the Fall 2019 Q² floor to both run groups using selected events."""
    restricted = {
        name: dict(events={key: value[masks[name]] for key, value in group['events'].items()},
                   states=group['states'])
        for name, group in groups.items()
    }
    results = {}
    for axis, (members, _) in projections.items():
        dilution = {row['bin']: row for row in json.loads(
            (out/f'dilution_{axis}.json').read_text())['bins']}
        results[axis] = []
        for b, ids in enumerate(members, 1):
            entry = dict(bin=b)
            for scope, periods in (('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])):
                try:
                    sample = slices(restricted, periods, ids)
                    factor = (1., 0.)
                    if scope == 'RGC':
                        row = dilution[b]
                        if not 0 < row['df'] < 1:
                            raise ValueError('Nominal dilution is outside the physical interval')
                        factor = (row['df'], row['stat_std'])
                    entry[scope] = fit(sample, factor, fixed_uu=(0., 0.))
                except ValueError as exc:
                    entry[scope] = dict(status='unavailable', reason=str(exc))
            results[axis].append(entry)
    save(study_dir(out, 'kinematics')/'rgb_rgc_common_q2_lu.json', dict(q2_min=1.5, projections=results))


def plot_period_lu(out, groups, projections):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from scipy.stats import chi2

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True, layout='constrained')
    labels = ('RGB Sp19', 'RGB Fa19', 'RGB Sp20', 'RGC Su22', 'RGC Fa22', 'RGC Sp23')
    markers = ('o', 's', '^', 'D', 'v', 'P')
    colors = ('tab:blue', 'tab:orange', 'tab:green', 'tab:purple', 'tab:red', 'tab:brown')
    results = {}
    for panel, axis in zip(axes, ('xB', 'minus_tprime')):
        members, edges = projections[axis]
        edges = np.asarray(edges)
        centers = (edges[1:] + edges[:-1]) / 2
        dilution = {row['bin']: row for row in json.loads(
            (out/f'dilution_{axis}.json').read_text())['bins']}
        fits_by_period = {}
        points_by_period = {}
        for period, label, marker, color, offset in zip(
                PERIODS, labels, markers, colors, np.linspace(-.14, .14, 6)):
            fits, points = [], {}
            for b, ids in enumerate(members, 1):
                try:
                    sample = slices(groups, [period], ids)
                    factor = (1., 0.)
                    if period in PERIODS[3:]:
                        row = dilution[b]
                        if not 0 < row['df'] < 1:
                            raise ValueError('Nominal dilution is outside the physical interval')
                        factor = (row['df'], row['stat_std'])
                    result = fit(sample, factor, fixed_uu=(0., 0.))
                except ValueError as exc:
                    result = dict(status='unavailable', reason=str(exc))
                fits.append(dict(bin=b, **result))
                if result['status'] == 'valid':
                    value, stat = result['values'][2], result['errors'][2]
                    if np.isfinite(value) and np.isfinite(stat) and stat > 0:
                        points[b] = (value, stat)
            fits_by_period[period] = fits
            points_by_period[period] = points
            bins = np.asarray(list(points), dtype=int) - 1
            panel.errorbar((centers + offset*np.diff(edges))[bins],
                           [point[0] for point in points.values()],
                           yerr=[point[1] for point in points.values()],
                           fmt=marker, color=color, capsize=2, label=label)
        comparisons = {}
        handles, captions = panel.get_legend_handles_labels()
        for scope, periods in (('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])):
            statistic, ndf, used = 0., 0, []
            for b in range(1, len(members) + 1):
                points = [points_by_period[p][b] for p in periods if b in points_by_period[p]]
                if len(points) < 2:
                    continue
                values, errors = np.asarray(points).T
                mean = np.average(values, weights=1/errors**2)
                statistic += np.sum(((values - mean)/errors)**2)
                ndf += len(points) - 1
                used.append(dict(bin=b, periods=len(points)))
            probability = float(chi2.sf(statistic, ndf)) if ndf else None
            comparisons[scope] = dict(chi2=float(statistic), ndf=ndf, p_value=probability, bins=used)
            caption = (rf'{scope} $\chi^2/\mathrm{{ndf}}={statistic:.2f}/{ndf}$, $p={probability:.3g}$'
                       if ndf else f'{scope} comparison unavailable')
            handles.append(Line2D([], [], linestyle='none'))
            captions.append(caption)
        results[axis] = {**fits_by_period, 'period_comparison': comparisons}
        panel.axhline(0, color='.65', lw=1)
        panel.set(xlim=(.1, .6) if axis == 'xB' else (0, 1.2), ylim=(-.2, .2),
                  xlabel=r'$x_B$' if axis == 'xB' else r"$-t'$ (GeV$^2$)")
        panel.legend(handles, captions, ncol=2, fontsize=8, loc='lower center',
                     bbox_to_anchor=(.5, 1), frameon=False)
    axes[0].set_ylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    fig.savefig(study_dir(out, 'period_consistency')/'rgb_periods_rgc_lu.png', dpi=300)
    plt.close(fig)
    save(study_dir(out, 'period_consistency')/'rgb_period_projected_fits.json', results)


def plot_kinematic_means(out, registry, projections):
    import matplotlib.pyplot as plt
    import uproot

    labels = (r'$Q^2$ (GeV$^2$)', r'$W$ (GeV)', r'$x_B$', r"$-t'$ (GeV$^2$)",
              r'$W/A$ (depolarization ratio)', r'$p_{\pi^-}$ (GeV)',
              r'$\theta_{\pi^-}$ (deg)', r'$p_p$ (GeV)', r'$\theta_p$ (deg)')
    branches = ['analysis_bin','Q2','W','x','tprime','DepW','DepA','p2_p','p2_theta','p1_p','p1_theta']
    summaries = {}
    for scope, names in (('RGB',PERIODS[:3]),('RGC',PERIODS[3:])):
        moments = np.zeros((3,len(labels),24))
        for name in names:
            with uproot.open(registry['files'][name]['path']) as root:
                for a in root[registry['tree']].iterate(branches,library='np',step_size='32 MB'):
                    with np.errstate(divide='ignore', invalid='ignore'):
                        depol = a['DepW']/a['DepA']
                    values = (a['Q2'],a['W'],a['x'],-a['tprime'],depol,a['p2_p'],
                              np.degrees(a['p2_theta']),a['p1_p'],np.degrees(a['p1_theta']))
                    bins = a['analysis_bin']-1
                    for j, value in enumerate(values):
                        keep = np.isfinite(value)
                        for order in range(3):
                            moments[order,j] += np.bincount(bins[keep],weights=value[keep]**order,
                                                            minlength=24)
        summaries[scope] = moments
    table = []
    for axis, (members, edges) in projections.items():
        edges = np.asarray(edges)
        centers = (edges[:-1]+edges[1:])/2
        fig, axes = plt.subplots(3,3,figsize=(12,9),sharex=True,layout='constrained')
        for j, panel in enumerate(axes.flat):
            for scope, marker, color, shift in (('RGB','s','tab:blue',-.04),('RGC','o','black',.04)):
                count, total, squares = np.array([
                    summaries[scope][:,j,np.asarray(ids)-1].sum(axis=1) for ids in members]).T
                keep = count > 1
                mean = total[keep]/count[keep]
                variance = np.maximum(0,(squares[keep]-count[keep]*mean**2)/(count[keep]-1))
                stat = np.sqrt(variance/count[keep])
                panel.errorbar((centers+shift*np.diff(edges))[keep],mean,yerr=stat,
                               fmt=marker,color=color,capsize=2,label=scope)
                for b, value, error in zip(np.flatnonzero(keep),mean,stat):
                    table.append(dict(axis=axis,bin=int(b+1),quantity=branches[1+j] if j<4 else labels[j],
                                      scope=scope,mean=float(value),standard_error=float(error),
                                      combinations=int(count[b])))
            panel.set(ylabel=labels[j],xlim=(.1,.6) if axis=='xB' else (0,1.2))
            if j==2:
                panel.set_ylim(.1,.6)
        axes[0,0].legend()
        fig.supxlabel(r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
        fig.savefig(study_dir(out, 'kinematics')/f'rgb_rgc_kinematics_{axis}.png',dpi=300)
        plt.close(fig)
    save(study_dir(out, 'kinematics')/'rgb_rgc_kinematic_means.json',table)


if __name__ == '__main__':
    main()
