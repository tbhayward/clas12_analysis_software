#!/usr/bin/env python3
"""Unbinned helicity-conditional MLE for ep -> ep pi0.
Parameter order: FUUcosphi/FUU, FUUcos2phi/FUU, FLUsinphi/FUU.
Equal helicity luminosities; no target polarization or dilution. Optional joint
sideband fit uses a fixed helicity-summed contamination fraction per bin.
"""
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

# One numerical-library thread per worker prevents nested oversubscription.
for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                 'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'
#endfor

import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, LinearConstraint
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from channel_selection import PERIODS, XB, TP, write_json

NAMES=['FUU_cosphi','FUU_cos2phi','FLU_sinphi']

def design(a,period,overrides):
    pol=np.full(len(a),overrides[period]) if period in overrides else a['beam_pol']
    if period.startswith('rgk') and period not in overrides: pol=np.full(len(a),.83)
    valid=np.isin(a['helicity'],[-1,1])&np.isfinite(pol)&(pol>0)&(pol<=1)&(a['DepA']>0)
    a=a[valid]; pol=pol[valid]; phi=a['phi2']; A=a['DepA']
    z=np.column_stack((a['DepV']/A*np.cos(phi),a['DepB']/A*np.cos(2*phi),pol*a['DepW']/A*np.sin(phi)))
    return a,z,a['helicity'].astype(float)

def asym(z,p):
    d=1+z[:,:2]@p[:2]; n=z[:,2]*p[2]
    safe=np.maximum(d,1e-8); v=n/safe
    j=np.column_stack((-v*z[:,0]/safe,-v*z[:,1]/safe,z[:,2]/safe))
    return v,j

def constraints(epsmin,epsmax,npar):
    # Ensure the cross section remains positive on a dense azimuth/epsilon grid,
    # including for a fully polarized beam. Also check actual events after fit.
    e,phi=np.meshgrid(np.linspace(epsmin,epsmax,13),np.linspace(0,2*np.pi,73))
    z=np.column_stack((np.sqrt(2*e*(1+e)).ravel()*np.cos(phi).ravel(),e.ravel()*np.cos(2*phi).ravel(),np.sqrt(2*e*(1-e)).ravel()*np.sin(phi).ravel()))
    zz=z.copy(); zz[:,2]*=-1; z=np.vstack((z,zz))
    if npar==6:
        zero=np.zeros_like(z); z=np.vstack((np.column_stack((z,zero)),np.column_stack((zero,z))))
    #endif
    return LinearConstraint(z,-.999,np.inf)

def fit(data,sideband,correct):
    # Each tuple carries event design and bin/period-specific fixed contamination.
    npar=6 if correct else 3
    all_data=data+(sideband if correct else [])
    total=sum(len(h) for z,h,f in all_data)
    if not data or total<100: return dict(status='insufficient events')
    hsig=np.concatenate([h for z,h,f in data]);
    if len(hsig)<100: return dict(status='insufficient signal events')
    if len(np.unique(hsig))<2: return dict(status='missing one helicity state')
    if correct and sum(len(h) for z,h,f in sideband)<100: return dict(status='insufficient sideband events')
    def predictions(p):
        for z,h,f in all_data:
            a,j=asym(z,p[:3])
            if correct:
                b,k=asym(z,p[3:]); a=(1-f)*a+f*b; j=np.column_stack(((1-f)*j,f*k))
            #endif
            yield a,j,h
        #endfor
    def objective(p):
        value=0.; grad=np.zeros(npar)
        for a,j,h in predictions(p):
            q=1+h*a; safe=np.maximum(q,1e-8)
            # Smooth linear continuation below floor to guide infeasible trials.
            value+=np.sum(-np.log(safe)+np.maximum(1e-8-q,0)/1e-8)
            grad-=j.T@(h/safe)
        #endfor
        return value/total,grad/total
    # Fit over full physical epsilon range for reproducible common constraint.
    cons=constraints(0,1,npar)
    starts=[np.zeros(npar)]
    for a,b,c in ((.2,-.15,.15),(-.2,.15,.15),(.1,.1,-.15),(-.1,-.1,-.15)):
        starts.append(np.array([a,b,c]+([0,0,c] if correct else [])))
    #endfor
    opts=[minimize(objective,p,jac=True,method='SLSQP',constraints=[cons],bounds=[(-2,2)]*npar,options=dict(maxiter=250,ftol=1e-12)) for p in starts]
    good=[o for o in opts if o.success and np.min(cons.A@o.x)>=-.99901]
    if not good: return dict(status='optimizer failed',messages=[str(o.message) for o in opts])
    opt=min(good,key=lambda o:o.fun); p=opt.x
    fisher=np.zeros((npar,npar))
    for a,j,h in predictions(p):
        if np.any(np.abs(a)>=1): return dict(status='nonphysical event probabilities')
        fisher+=j.T@(j/np.maximum(1-a*a,1e-12)[:,None])
    #endfor
    eig=np.linalg.eigvalsh(fisher); rank=int(np.linalg.matrix_rank(fisher)); cond=float(eig[-1]/eig[0]) if eig[0]>0 else None
    # Do not silently pseudoinvert an unidentified fit.
    cov=np.linalg.inv(fisher) if rank==npar and eig[0]>0 and cond<1e12 else None
    boundary=bool(np.min(cons.A@p)<-.998)
    status='ok' if cov is not None and not boundary else ('boundary: profile required' if boundary else 'unidentified: profile required')
    return dict(status=status,parameters=p.tolist(),covariance=cov.tolist() if cov is not None else None,errors=np.sqrt(np.diag(cov)).tolist() if cov is not None else None,fisher_eigenvalues=eig.tolist(),fisher_condition=cond,rank=rank,nll=float(opt.fun*total+total*np.log(2)),start_nll=[float(o.fun*total) for o in good],boundary=boundary,n_signal=len(hsig),n_plus=int(np.sum(hsig==1)),n_minus=int(np.sum(hsig==-1)),n_sideband=sum(len(h) for z,h,f in sideband))

def fit_bin(periods, root, overrides, correction, bid, manifests):
    data=[]; side=[]; arrays=[]; fractions={}; counts={}; missing=False
    for period,m in manifests.items():
        info=m['bins'][bid-1]; f=info['background_fraction']
        with np.load(root/period/f'bin_{bid:03d}.npz') as file:
            a,z,h=design(file['signal'],period,overrides); s,zs,hs=design(file['sideband'],period,overrides)
        #endwith
        counts[period]=dict(signal=len(a),sideband=len(s),plus=int(np.sum(h==1)),minus=int(np.sum(h==-1)),polarization_source=('override' if period in overrides else ('provisional 0.83' if period.startswith('rgk') else 'ROOT beam_pol')),mean_epsilon=float(np.mean(a['epsilon'])) if len(a) else None,mean_Q2=float(np.mean(a['Q2'])) if len(a) else None)
        if not len(a): continue
        if len(np.unique(h))<2:
            print(f'{period} bin {bid}: skipped (missing helicity state)',flush=True); continue
        #endif
        fractions[period]=f; arrays.append(a)
        if correction and (f is None or len(s)<100 or len(np.unique(hs))<2): missing=True
        data.append((z,h,f if correction and f is not None else 0.))
        if correction and len(s): side.append((zs,hs,1.))
    #endfor
    res=dict(status='sideband unavailable') if missing else fit(data,side,correction)
    res.update(bin=bid,periods=counts,background_fractions=fractions,background_corrected=correction)
    if arrays:
        a=np.concatenate(arrays); res['means']={k:float(np.mean(a[k])) for k in ('x','Q2','minus_tprime','epsilon','W','y')}; res['epsilon_std']=float(np.std(a['epsilon']))
    #endif
    return res


def write_group(periods, qedges, rows, overrides, correction, out):
    out.mkdir(parents=True, exist_ok=True)
    write_json(out/'fits.json',dict(parameter_order=NAMES+([n+'_background' for n in NAMES] if correction else []),qedges=qedges,periods=periods,polarization_overrides=overrides,covariance_method='expected conditional Fisher; local approximation only',rows=rows))
    with (out/'fits.csv').open('w') as f:
        fields=['bin','status','n_signal','n_plus','n_minus','x','Q2','minus_tprime','epsilon','epsilon_std']+NAMES+[n+'_err' for n in NAMES]+[f'cov_{i}{j}' for i in range(3) for j in range(3)]
        writer=csv.DictWriter(f,fieldnames=fields); writer.writeheader()
        for r in rows:
            d={k:r.get(k) for k in fields}; d.update({k:v for k,v in r.get('means',{}).items() if k in fields})
            if r.get('parameters') is not None: d.update(zip(NAMES,r['parameters'][:3]))
            if r.get('errors') is not None: d.update(zip([n+'_err' for n in NAMES],r['errors'][:3]))
            if r.get('covariance') is not None: d.update({f'cov_{i}{j}':r['covariance'][i][j] for i in range(3) for j in range(3)})
            writer.writerow(d)
        #endfor
    #endwith
    for iq in range(len(qedges)-1):
        fig,axes=plt.subplots(3,4,figsize=(14,8),sharex=True)
        for j in range(4):
            for k,name in enumerate(NAMES):
                ax=axes[k,j]; ax.axhline(0,color='0.6',ls='--',lw=.8)
                rr=[r for r in rows[iq*24+j*6:iq*24+(j+1)*6] if r['status']=='ok']
                if rr: ax.errorbar([r['means']['minus_tprime'] for r in rr],[r['parameters'][k] for r in rr],yerr=[r['errors'][k] for r in rr],fmt='o',color='black',ms=4,capsize=2)
                ax.set_xlim(TP[0],TP[-1]); ax.tick_params(direction='in',top=True,right=True)
                if k==0: ax.set_title(f'{XB[j]:.2f} < xB < {XB[j+1]:.2f}')
                if j==0: ax.set_ylabel([r'$F_{UU}^{\cos\phi}/F_{UU}$',r'$F_{UU}^{\cos 2\phi}/F_{UU}$',r'$F_{LU}^{\sin\phi}/F_{UU}$'][k])
                if k==2: ax.set_xlabel(r'$-t\prime$ (GeV$^2$)')
            #endfor
        #endfor
        fig.suptitle(f'{out.name} | Q² bin {iq+1} | '+('sideband corrected' if correction else 'uncorrected preliminary')); fig.tight_layout(rect=(0,0,1,.96)); fig.savefig(out/f'ratios_q{iq+1}.pdf'); plt.close(fig)
    #endfor

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--selection',type=Path,default=Path('output/channel_selection')); p.add_argument('--output',type=Path,default=Path('output/asymmetries')); p.add_argument('--periods',nargs='+',choices=PERIODS,default=list(PERIODS)); p.add_argument('--combine-energy',action='store_true'); p.add_argument('--sideband',action='store_true'); p.add_argument('--polarization',action='append',default=[],metavar='PERIOD=VALUE'); p.add_argument('--workers',type=int,default=10); args=p.parse_args(); overrides={}
    for item in args.polarization:
        key,value=item.split('=',1); value=float(value)
        if key not in PERIODS or not 0<value<=1: p.error('invalid polarization override')
        overrides[key]=value
    #endfor
    groups={}
    for period in dict.fromkeys(args.periods):
        energy=PERIODS[period]; key=('10p6' if energy>10.5 else str(energy).replace('.','p')) if args.combine_energy else period
        groups.setdefault(key,[]).append(period)
    #endfor
    if not 1 <= args.workers <= 10: p.error('workers must be between 1 and 10')
    configurations = {}
    jobs = []
    for key, periods in groups.items():
        manifests = {p: json.loads((args.selection/p/'selection.json').read_text()) for p in periods}
        qedges = manifests[periods[0]]['qedges']
        if any(m['qedges'] != qedges for m in manifests.values()):
            raise ValueError('Inconsistent Q2 binning')
        #endif
        configurations[key] = (periods, qedges, {})
        for bid in range(1, 24*(len(qedges)-1)+1):
            # Only send the relevant bin metadata; each worker reads its own NPZ files.
            bin_meta = {p: {'bins': {bid-1: m['bins'][bid-1]}} for p,m in manifests.items()}
            jobs.append((key, bid, (periods, args.selection, overrides, args.sideband, bid, bin_meta)))
        #endfor
    #endfor
    workers = min(args.workers, len(jobs))
    print(f'Fitting {len(jobs)} energy/period-bin combinations with {workers} workers', flush=True)
    def record(key, bid, result):
        configurations[key][2][bid] = result
        print(key, bid, result['status'], flush=True)
    if workers == 1:
        for key, bid, params in jobs:
            record(key, bid, fit_bin(*params))
        #endfor
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('spawn')) as pool:
            futures = {pool.submit(fit_bin, *params): (key, bid) for key,bid,params in jobs}
            for future in as_completed(futures):
                key, bid = futures[future]
                record(key, bid, future.result())
            #endfor
        #endwith
    #endif
    for key, (periods, qedges, results) in configurations.items():
        rows = [results[bid] for bid in sorted(results)]
        write_group(periods, qedges, rows, overrides, args.sideband,
                    args.output/('sideband' if args.sideband else 'raw')/key)
    #endfor

if __name__=='__main__': main()
