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
    p.add_argument('--integrated', action='store_true')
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
    if a.integrated:
        integrated(a.output, published_rows, groups, masks, inputs, a.replicas)
        return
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


def integrated(output, data, groups, masks, inputs, replicas):
    """Fit 12 azimuth bins per sample, using bin-averaged harmonic responses."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from scipy.stats import chi2 as chi2_distribution

    counts = [dict(item, selected_counts=[sum(item['selected_counts'])]) for item in inputs]
    dilution, _ = replica_bin((dict(inputs=counts), 0, replicas, 20261128))
    df = dilution['df']
    if not 0 < df < 1:
        raise ValueError('Integrated overlap dilution is outside the physical interval')
    edges = np.linspace(0, 2*np.pi, 13)
    centers = (edges[1:]+edges[:-1])/2
    phi = (2*np.pi-data[:,9])%(2*np.pi)
    epsilon = data[:,10]
    old = [
        (phi, data[:,17], data[:,18],
         np.column_stack((np.sqrt(2*epsilon*(1+epsilon))*np.sin(phi), epsilon*np.sin(2*phi)))),
        (phi, data[:,15], data[:,16],
         np.column_stack((np.sqrt(1-epsilon**2), np.sqrt(2*epsilon*(1-epsilon))*np.cos(phi)))),
    ]
    # For RGC, estimate the undiluted lab-axis asymmetries in each phi bin
    # from the three conditional spin moments, retaining LU as a nuisance.
    from likelihood import basis
    blocks = [[] for _ in centers]
    for name in PERIODS[3:]:
        g = groups[name]
        states = g['states']
        weights = states[:,0]/states[:,0].sum()
        moments = weights@states[:,1:]
        cov = (states[:,1:]-moments).T@(weights[:,None]*(states[:,1:]-moments))
        a = {k:v[masks[name]] for k,v in g['events'].items()}
        spin = np.column_stack((a['h']*a['pb'], a['pt'], a['h']*a['pb']*a['pt']))
        harmonics = basis(*(a[k] for k in ('phi','rb','rc','rv','rw')),1.,1.,1.)[:,2:]
        indices = np.minimum(np.searchsorted(edges,a['phi'],side='right')-1,11)
        for j, block in enumerate(blocks):
            use = indices==j
            if use.any():
                block.append((spin[use]-moments,cov,harmonics[use]))
    rgc = [[],[]]
    for j, block in enumerate(blocks):
        if not block:
            continue
        information = sum(len(spin)*cov for spin,cov,_ in block)
        if np.linalg.matrix_rank(information)<3:
            continue
        variance = np.linalg.inv(information)
        asym = variance@sum(spin.sum(axis=0) for spin,_,_ in block)
        response = variance@sum(cov@np.vstack((h.sum(axis=0)*[1,0,0,0,0],
                                               h.sum(axis=0)*[0,1,1,0,0],
                                               h.sum(axis=0)*[0,0,0,1,1]))
                                for _,cov,h in block)
        for k, section in enumerate((slice(1,3),slice(3,5))):
            rgc[k].append((j,asym[k+1]/df,np.sqrt(variance[k+1,k+1])/df,response[k+1,section]))
    fig, axes = plt.subplots(1,2,figsize=(13,5),layout='constrained')
    results = dict(dilution=dilution)
    for k, (ax, observable) in enumerate(zip(axes,('UL','LL'))):
        x,y,error,design = old[k]
        bins = np.searchsorted(edges,x,side='right')-1
        points = []
        for j in range(12):
            use = (bins==j)&np.isfinite(y)&np.isfinite(error)&(error>0)
            if use.any():
                weights = 1/error[use]**2
                points.append((j,np.average(y[use],weights=weights),weights.sum()**-.5,
                               np.average(design[use],axis=0,weights=weights)))
        results[observable] = {}
        for label, sample, color, shift in (('CLAS6',points,'tab:red',-.035),('RGC',rgc[k],'black',.035)):
            if len(sample)<3:
                results[observable][label] = dict(status='insufficient support')
                continue
            j,y,error,design = zip(*sample)
            y,error,design = map(np.asarray,(y,error,design))
            matrix = design/error[:,None]
            beta,_,rank,_ = np.linalg.lstsq(matrix,y/error,rcond=None)
            if rank<2:
                results[observable][label] = dict(status='rank deficient')
                continue
            cov = np.linalg.inv(matrix.T@matrix)
            if label=='RGC':
                cov += np.outer(beta,beta)*(dilution['stat_std']/df)**2
            stat = np.sqrt(np.diag(cov))
            model = design@beta
            chi2 = np.sum(((y-model)/error)**2)
            ndf = len(y)-2
            ax.errorbar(centers[list(j)]+shift,y,yerr=error,fmt='o',color=color)
            ax.plot(centers[list(j)]+shift,model,color=color)
            results[observable][label] = dict(values=beta.tolist(), errors=stat.tolist(),
                covariance=cov.tolist(), chi2=float(chi2),ndf=ndf,phi_bins=list(j))
        ax.axhline(0,color='.7',lw=1)
        ax.set(xlabel=r'$\phi$ (rad)',ylabel=f'$A_{{{observable}}}$',xlim=(0,2*np.pi),ylim=(-1,1))
        ax.set_title('Target spin (UL)' if k==0 else 'Beam–target spin (LL)')
        fits = results[observable]
        modulations = (r'$\sin\phi$',r'$\sin 2\phi$') if k==0 else ('Constant',r'$\cos\phi$')
        legend = []
        for j, modulation in enumerate(modulations):
            entries = []
            for label in ('CLAS6','RGC'):
                result = fits[label]
                if 'values' in result:
                    entries.append(f"{label} {result['values'][j]:+.3f} ± {result['errors'][j]:.3f}")
                else:
                    entries.append(f'{label} unavailable')
            legend.append(modulation+': '+'   |   '.join(entries))
        if all('covariance' in fits[label] for label in ('CLAS6','RGC')):
            delta = np.asarray(fits['CLAS6']['values'])-fits['RGC']['values']
            covariance = np.asarray(fits['CLAS6']['covariance'])+fits['RGC']['covariance']
            statistic = float(delta@np.linalg.solve(covariance,delta))
            probability = float(chi2_distribution.sf(statistic,2))
            fits['comparison'] = dict(chi2=statistic,ndf=2,p_value=probability)
            legend.append(rf'Between samples: $\chi^2/\mathrm{{ndf}}={statistic:.2f}/2$, $p={probability:.3g}$')
        else:
            legend.append('Between-sample comparison unavailable')
        ax.legend([Line2D([],[],linestyle='none') for _ in legend],legend,
                  handlelength=0, handletextpad=0, fontsize=9)
    fig.suptitle(r'CLAS6 and RGC $\pi^-$ • $2<W<2.6$, $1<Q^2<5$,  $0.10\leq x_B<0.60$,  $0.05\leq-t^\prime<1.25$')
    axes[0].text(.03,.95,'CLAS6 (red)   RGC (black)',transform=axes[0].transAxes,va='top',fontsize=9)
    fig.savefig(output/'clas6_rgc_integrated_phi.png',dpi=300)
    plt.close(fig)
    (output/'integrated_phi.json').write_text(json.dumps(results,indent=2)+'\n')


def plot(output, axis, edges, rows):
    import matplotlib.pyplot as plt
    labels = [r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$',
              r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$',
              r'$F_{LL,\mathrm{lab}}/F_{UU}$',
              r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$']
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
                ax.errorbar(x,y,yerr=e,fmt=marker,capsize=3,label='CLAS6 (as published)' if label=='CLAS6' else label)
        ax.set(xlim=(.1,.6) if axis=='xB' else (0,1.2), ylim=(-1,1), ylabel=labels[j]+' (RGC)', xlabel=r'$x_B$' if axis=='xB' else r"$-t'$ (GeV$^2$)")
        if ax.get_legend_handles_labels()[0]:
            ax.legend()
    fig.suptitle(r"CLAS6 and RGC $\pi^-$, $2<W<2.6$ GeV, $1<Q^2<5$ GeV$^2$")
    fig.savefig(output/f'clas6_rgc_{axis}.png',dpi=300)
    plt.close(fig)


if __name__=='__main__':
    main()
