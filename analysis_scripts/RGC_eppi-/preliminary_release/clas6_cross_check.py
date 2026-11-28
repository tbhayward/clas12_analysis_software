#!/usr/bin/env python3
"""Compare CLAS6 and RGC target-spin fits in the preliminary projections."""
import argparse
import json

from run_final_release import BASE, TP_GROUPS, XB, TP, load, PERIODS, fit, replica_bin
import numpy as np
import uproot
from selection import load_selected_inputs
from kinematics import MN, MP, MPI, bin_indices


def overlap(w, q2):
    return (w > 2.) & (w < 2.6) & (q2 > 1.) & (q2 < 5.)


def published(path):
    data = np.loadtxt(path, skiprows=5)
    w, q2, ctheta, phi, epsilon = data[:, 6:11].T
    q0 = (w*w-MN*MN-q2)/(2*w)
    energy = (w*w+MPI*MPI-MP*MP)/(2*w)
    tp = 2*np.sqrt(q0*q0+q2)*np.sqrt(np.maximum(0, energy*energy-MPI*MPI))*(1-ctheta)
    x = q2/(w*w-MN*MN+q2)
    bins = bin_indices(x, tp)+1
    good = (data[:, 1]==4) & overlap(w,q2) & (bins>0) & (abs(ctheta)<=1)
    good &= (epsilon>=0) & (epsilon<=1)
    return data[good], bins[good]


def clas6_fit(data):
    phi, eps = (2*np.pi-data[:, 9])%(2*np.pi), data[:, 10]
    designs = [np.column_stack([np.sqrt(2*eps*(1+eps))*np.sin(phi), eps*np.sin(2*phi)]),
               np.column_stack([np.sqrt(1-eps*eps), np.sqrt(2*eps*(1-eps))*np.cos(phi)])]
    results = {}
    for name, design, col in zip(('UL','LL'), designs, (17,15)):
        y, error = data[:, col:col+2].T
        keep = np.isfinite(y) & np.isfinite(error) & (error>0)
        x = design[keep]/error[keep,None]
        target = y[keep]/error[keep]
        beta, _, rank, _ = np.linalg.lstsq(x, target, rcond=None)
        result = dict(points=int(keep.sum()), status='insufficient support')
        if rank==2 and keep.sum()>2:
            cov = np.linalg.inv(x.T@x)
            result.update(status='valid', values=beta.tolist(), errors=np.sqrt(np.diag(cov)).tolist(),
                          covariance=cov.tolist(), chi2=float(np.sum((x@beta-target)**2)),
                          ndf=int(keep.sum()-2))
        results[name] = result
    return results


def main():
    from pathlib import Path
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--replicas', type=int, default=2000)
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    p.add_argument('--clas6-data', type=Path, default=BASE/'imports/exclpim.txt')
    a = p.parse_args()
    source = a.source
    registry_path = source/'channel_selection/selected_inputs.json'
    registry = load_selected_inputs(registry_path)
    groups, _, _, identity = load(registry_path, a.run_info,
        source/'dilution_factor/joint_period_method1.json', BASE/'channel_selection')
    material = json.loads((source/'dilution_factor/method1.json').read_text())
    if material['cutset_id'] != identity['cutset_id']:
        raise ValueError('Material normalization and selection cut sets disagree')
    published_rows, old_bins = published(a.clas6_data)
    inputs, masks = [], {}
    for item in material['inputs']:
        name = item['dataset']
        with uproot.open(registry['files'][name]['path']) as root:
            arrays = root[registry['tree']].arrays(['analysis_bin','W','Q2'], library='np')
        bins = arrays['analysis_bin']
        if np.bincount(bins, minlength=25)[1:25].tolist() != item['selected_counts']:
            raise ValueError(f'{name}: material counts do not match selection')
        keep = overlap(arrays['W'], arrays['Q2'])
        inputs.append(dict(item, selected_counts=np.bincount(bins[keep], minlength=25)[1:25].tolist()))
        if name in PERIODS[3:]:
            if not np.array_equal(bins, groups[name]['events']['bin']):
                raise ValueError(f'{name}: event alignment mismatch')
            masks[name] = keep
    projections = {
        'xB': (XB, [list(range(i*6+1,i*6+7)) for i in range(4)]),
        'minus_tprime': (TP[[0,1,2,4,6]], [[i*6+j+1 for i in range(4) for j in cols]
                                            for cols in TP_GROUPS]),
    }
    a.output.mkdir(parents=True, exist_ok=True)
    results = {}
    for axis, (edges, members) in projections.items():
        projected = [dict(item, selected_counts=[
            sum(item['selected_counts'][b-1] for b in ids) for ids in members]) for item in inputs]
        rows = []
        for i, ids in enumerate(members):
            old = clas6_fit(published_rows[np.isin(old_bins,ids)])
            sample = []
            for name in PERIODS[3:]:
                group = groups[name]
                mask = masks[name] & np.isin(group['events']['bin'], ids)
                if mask.any():
                    sample.append(dict(events={k:v[mask] for k,v in group['events'].items()},
                                       states=group['states']))
            row = dict(bin=i+1, clas6=old, rgc_events=sum(len(g['events']['bin']) for g in sample))
            if sample:
                try:
                    dilution, _ = replica_bin((dict(inputs=projected),i,a.replicas,20261128))
                    row['dilution'] = dilution
                    row['rgc'] = fit(sample,(dilution['df'], dilution['stat_std']),fixed_uu=(0.,0.))
                except (ValueError, RuntimeError, np.linalg.LinAlgError) as error:
                    row['rgc'] = dict(status='invalid', reason=str(error))
            print(axis, i+1, row['rgc_events'], 'RGC rows', old['UL']['points'], 'CLAS6 UL points', flush=True)
            rows.append(row)
        results[axis] = dict(edges=edges.tolist(), bins=rows)
        plot(a.output, axis, edges, rows)
    (a.output/'comparison.json').write_text(json.dumps(dict(identity=identity, projections=results),indent=2)+'\n')


def plot(output, axis, edges, rows):
    import matplotlib.pyplot as plt
    labels = [r'$F_{UL}^{\sin\phi}/F_{UU}$', r'$F_{UL}^{\sin2\phi}/F_{UU}$',
              r'$F_{LL}/F_{UU}$', r'$F_{LL}^{\cos\phi}/F_{UU}$']
    fig, axes = plt.subplots(2,2,figsize=(9,7),layout='constrained')
    centers = (edges[:-1]+edges[1:])/2
    shift = (edges[1:]-edges[:-1])*.08
    for j, ax in enumerate(axes.flat):
        ax.axhline(0,color='.65',lw=1)
        for label, marker, sign in [('CLAS6','s',-1),('RGC','o',1)]:
            points = []
            for i,row in enumerate(rows):
                if label=='CLAS6':
                    result = row['clas6']['UL' if j<2 else 'LL']
                    index = j%2
                else:
                    result = row.get('rgc',{})
                    index = j+3
                if result.get('status')=='valid':
                    points.append((centers[i]+sign*shift[i],result['values'][index],result['errors'][index]))
            if points:
                x,y,e = zip(*points)
                ax.errorbar(x,y,yerr=e,fmt=marker,capsize=3,label=label)
        ax.set(ylabel=labels[j], xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
        if ax.get_legend_handles_labels()[0]:
            ax.legend()
    fig.suptitle(r"CLAS6 and RGC $\pi^-$, $2<W<2.6$ GeV, $1<Q^2<5$ GeV$^2$")
    fig.savefig(output/f'clas6_rgc_{axis}.png',dpi=300)
    plt.close(fig)


if __name__=='__main__':
    main()
