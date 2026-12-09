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
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from channel_selection import PERIODS, XB, TP, NX, NT, NBINS, write_json

NAMES=['FUU_cosphi','FUU_cos2phi','FLU_sinphi']

def design(a,period,overrides):
    pol=np.full(len(a),overrides[period]) if period in overrides else a['beam_pol']
    if period.startswith('rgk') and period not in overrides: pol=np.full(len(a),.83)
    valid=np.isin(a['helicity'],[-1,1])&np.isfinite(pol)&(pol>0)&(pol<=1)&(a['DepA']>0)
    a=a[valid]; pol=pol[valid]; phi=a['phi2']; A=a['DepA']
    z=np.column_stack((a['DepV']/A*np.cos(phi),a['DepB']/A*np.cos(2*phi),pol*a['DepW']/A*np.sin(phi)))
    return a,z,a['helicity'].astype(float)

# Match the existing pi+ RGA UU/LU comparison likelihood.
# Reference: extract_structure_function_ratios.py, _make_rga_uu_lu_nll
# and _fit_rga_uu_lu; equal helicity charges here give P = factor/(2*UU).
PARAMETER_LIMITS = (-1.5, 1.5)
INITIAL = (0.0, 0.0, 0.05)
CROSS_SECTION_FLOOR = 1.e-10
PROBABILITY_FLOOR = 1.e-300
INVALID_NLL = 1.e100


def event_probability(z, h, p):
    uu = 1.0 + z[:, :2] @ p[:2]
    factor = uu + h * z[:, 2] * p[2]
    denominator = 2.0 * uu
    if (np.any(~np.isfinite(factor)) or np.any(factor <= CROSS_SECTION_FLOOR)
            or np.any(~np.isfinite(denominator))
            or np.any(denominator <= CROSS_SECTION_FLOOR)):
        return None
    #endif
    probability = factor / denominator
    if (np.any(~np.isfinite(probability)) or np.any(probability <= 0.0)
            or np.any(probability > 1.0 + 1.e-10)):
        return None
    #endif
    return probability


def make_nll(data, sideband, correct):
    all_data = data + (sideband if correct else [])
    def nll(*pars):
        p = np.asarray(pars)
        if not np.all(np.isfinite(p)):
            return INVALID_NLL
        #endif
        total = 0.0
        for z, h, f in all_data:
            # Preserve the existing optional fixed-fraction sideband model.
            if correct and f == 1.0:
                prob = event_probability(z, h, p[3:])
            else:
                prob = event_probability(z, h, p[:3])
                if correct and f > 0.0:
                    bg = event_probability(z, h, p[3:])
                    if prob is None or bg is None:
                        return INVALID_NLL
                    #endif
                    prob = (1.0 - f) * prob + f * bg
                #endif
            #endif
            if prob is None:
                return INVALID_NLL
            #endif
            total -= float(np.sum(np.log(np.maximum(prob, PROBABILITY_FLOOR))))
        #endfor
        return total
    return nll


def fit(data, sideband, correct, fixed_uu=(0.0, 0.0)):
    from iminuit import Minuit
    npar = 6 if correct else 3
    names = NAMES + ([n + '_background' for n in NAMES] if correct else [])
    total = sum(len(h) for z, h, f in data + (sideband if correct else []))
    if not data or total < 100: return dict(status='insufficient events')
    hsig = np.concatenate([h for z, h, f in data])
    if len(hsig) < 100: return dict(status='insufficient signal events')
    if len(np.unique(hsig)) < 2: return dict(status='missing one helicity state')
    if correct and sum(len(h) for z, h, f in sideband) < 100:
        return dict(status='insufficient sideband events')
    #endif
    nll = make_nll(data, sideband, correct)
    free = [i for i in range(npar) if fixed_uu is None or i % 3 == 2]
    free_names = [names[i] for i in free]
    template = np.array(INITIAL * (2 if correct else 1))
    if fixed_uu is not None:
        template[0::3], template[1::3] = fixed_uu
    #endif
    def expand(pars):
        p = template.copy(); p[free] = pars
        return p
    def reduced_nll(*pars):
        return nll(*expand(pars))
    def run(start, retry=False):
        m = Minuit(reduced_nll, *np.asarray(start)[free], name=free_names)
        m.errordef = Minuit.LIKELIHOOD
        m.print_level = 0
        m.strategy = 2 if retry else 1
        m.limits = [PARAMETER_LIMITS] * len(free)
        if retry:
            m.migrad(ncall=20000)
            if not m.valid:
                m.simplex(ncall=20000)
                m.migrad(ncall=20000)
            #endif
        else:
            m.migrad()
        #endif
        m.hesse()
        return m
    def good(m):
        return (bool(m.valid) and m.covariance is not None
                and np.isfinite(m.fval) and m.fval < INVALID_NLL
                and all(np.isfinite(m.errors[n]) and m.errors[n] > 0 for n in free_names)
                and np.all(np.isfinite(np.asarray(m.covariance))))
    m = run(INITIAL * (2 if correct else 1))
    attempted = [m]
    if not good(m):
        previous = expand(list(m.values))
        zero_lu = previous.copy(); zero_lu[2::3] = 0.0
        only_lu = np.zeros(npar); only_lu[2::3] = previous[2::3]
        for seed in (np.zeros(npar), zero_lu, only_lu):
            attempted.append(run(seed, retry=True))
        #endfor
    #endif
    valid = [candidate for candidate in attempted if good(candidate)]
    finite = [candidate for candidate in attempted if np.isfinite(candidate.fval) and candidate.fval < INVALID_NLL]
    if not finite:
        return dict(status='optimizer failed')
    #endif
    best = min(valid or finite, key=lambda candidate: candidate.fval)
    p = expand(list(best.values))
    reduced_cov = np.asarray(best.covariance) if good(best) else None
    cov = None
    errors = None
    if reduced_cov is not None:
        cov = np.zeros((npar,npar)); cov[np.ix_(free,free)] = reduced_cov
        errors = np.zeros(npar); errors[free] = [float(best.errors[n]) for n in free_names]
    #endif
    eig = np.linalg.eigvalsh(reduced_cov) if reduced_cov is not None else None
    condition = float(eig[-1] / eig[0]) if eig is not None and eig[0] > 0 else None
    warnings = []
    if best.fmin.has_parameters_at_limit: warnings.append('parameter_at_limit')
    if not best.fmin.has_accurate_covar: warnings.append('inaccurate_covariance')
    if not best.fmin.has_posdef_covar: warnings.append('nonpositive_definite_covariance')
    if condition is not None and condition > 1.e8: warnings.append('weak_parameter_identification')
    # A limit warning is diagnostic only; do not suppress otherwise valid fits.
    return dict(status='ok' if good(best) else 'invalid Minuit fit',
                parameters=p.tolist(), covariance=cov.tolist() if cov is not None else None,
                errors=errors.tolist() if errors is not None else None,
                fixed_parameters={names[i]:float(p[i]) for i in range(npar) if i not in free},
                free_parameter_order=free_names,
                covariance_condition=condition, warnings=warnings,
                minuit_valid=bool(best.valid), minuit_accurate=bool(best.fmin.has_accurate_covar),
                edm=float(best.fmin.edm) if np.isfinite(best.fmin.edm) else None,
                boundary=bool(best.fmin.has_parameters_at_limit), nll=float(best.fval),
                start_nll=[float(candidate.fval) if np.isfinite(candidate.fval) else None for candidate in attempted],
                n_signal=len(hsig), n_plus=int(np.sum(hsig==1)), n_minus=int(np.sum(hsig==-1)),
                n_sideband=sum(len(h) for z,h,f in sideband))

def fit_bin(periods, root, overrides, correction, bid, manifests, fixed_uu):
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
    res=dict(status='sideband unavailable') if missing else fit(data,side,correction,fixed_uu)
    res.update(bin=bid,periods=counts,background_fractions=fractions,background_corrected=correction)
    if arrays:
        a=np.concatenate(arrays); res['means']={k:float(np.mean(a[k])) for k in ('x','Q2','minus_tprime','epsilon','W','y')}; res['epsilon_std']=float(np.std(a['epsilon'])); res['epsilon_quantiles']=np.quantile(a['epsilon'],[.05,.5,.95]).tolist(); res['Q2_quantiles']=np.quantile(a['Q2'],[.05,.5,.95]).tolist()
    #endif
    return res


def write_group(periods, qedges, rows, overrides, correction, out, fixed_uu):
    out.mkdir(parents=True, exist_ok=True)
    write_json(out/'fits.json',dict(parameter_order=NAMES+([n+'_background' for n in NAMES] if correction else []),qedges=qedges,xedges=XB.tolist(),tpedges=TP.tolist(),periods=periods,fixed_uu=fixed_uu,uncertainty_note='HESSE conditional on fixed UU; zero errors for fixed parameters are not measurements',polarization_overrides=overrides,covariance_method='Minuit HESSE; pi+ RGA UU/LU comparison conventions',parameter_limits=list(PARAMETER_LIMITS),likelihood_support='observed event factors and conditional probabilities; no epsilon-phi grid',rows=rows))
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
        fig,axes=plt.subplots(3,1,figsize=(7,9),sharex=True,squeeze=False)
        for k,name in enumerate(NAMES):
            ax=axes[k,0]; ax.axhline(0,color='0.6',ls='--',lw=.8)
            rr=[r for r in rows[iq*NBINS:(iq+1)*NBINS] if r['status']=='ok']
            if fixed_uu is not None and k < 2:
                ax.axhline(fixed_uu[k],color='tab:blue',ls=':'); ax.text(.05,.90,'Fixed (not fitted)',transform=ax.transAxes,fontsize=9)
            elif rr: ax.errorbar([r['means']['x'] for r in rr],[r['parameters'][k] for r in rr],yerr=[r['errors'][k] for r in rr],fmt='o',color='black',ms=4,capsize=2)
            ax.set_xlim(XB[0],XB[-1]); ax.tick_params(direction='in',top=True,right=True)
            ax.set_ylim((-1.0,1.0) if k<2 else (-0.4,0.4))
            ax.set_ylabel([r'$F_{UU}^{\cos\phi}/F_{UU}$',r'$F_{UU}^{\cos 2\phi}/F_{UU}$',r'$F_{LU}^{\sin\phi}/F_{UU}$'][k])
            if k==2: ax.set_xlabel(r'$x_B$')
        #endfor
        fig.suptitle(f'{out.name} | {qedges[iq]:g}–{qedges[iq+1]:g} GeV² Q² | '+('sideband corrected' if correction else 'uncorrected preliminary')); fig.tight_layout(rect=(0,0,1,.96)); fig.savefig(out/f'ratios_q{iq+1}.pdf'); plt.close(fig)
    #endfor
    for path in out.glob('ratios_q*.pdf'):
        suffix = path.stem.removeprefix('ratios_q')
        if suffix.isdigit() and int(suffix) >= len(qedges): path.unlink()
    #endfor


# Joint L/T mode: compact longitudinal fraction at epsilon=1, u=R/(1+R).
# d is the LU ratio at epsilon=1 (a normalization parameter, not a BSA).
def profile_lt(eps, zlu, h, uu, grid_points=101, strata=None):
    from scipy.optimize import brentq, minimize_scalar
    eps, zlu, h, uu = map(np.asarray, (eps,zlu,h,uu))
    cache = {}
    groups = [np.arange(len(h))] if strata is None else [np.flatnonzero(strata==j) for j in range(3)]
    def profile(u):
        u = float(u)
        if u in cache: return cache[u]
        den = (1-u)+u*eps
        # eps=0 gives zero LU analyzing power; use the continuous zero-LU
        # convention at the limiting u=1 point only if zlu is also zero.
        if np.any((den<=0)&(zlu!=0)):
            return (np.inf,0.)
        #endif
        k = np.divide(zlu, den*uu, out=np.zeros_like(zlu), where=den>0)
        nll=0.; normalizations=[]
        for idx in groups:
            if not len(idx):
                normalizations.append(None); continue
            #endif
            v=h[idx]*k[idx]
            vmax=float(np.max(np.abs(k[idx])))
            if vmax==0:
                d=0.
            else:
                lim=(1.-1.e-12)/vmax
                def score(d): return float(np.sum(v/(1+d*v)))
                sl,sr=score(-lim),score(lim)
                if sl<=0: d=-lim
                elif sr>=0: d=lim
                else: d=brentq(score,-lim,lim,xtol=1.e-12)
                #endif
            #endif
            nll+=float(len(idx)*np.log(2.)-np.sum(np.log1p(d*v)))
            normalizations.append(float(d))
        #endfor
        result=(nll,normalizations[0] if strata is None else normalizations)
        cache[u] = result
        return result
    #enddef
    grid = np.linspace(0.,1.,grid_points)
    nlls = np.array([profile(u)[0] for u in grid])
    candidates = [0.,1.]
    for lo,hi in ((grid[0],grid[1]),(grid[-2],grid[-1])):
        opt=minimize_scalar(lambda u:profile(u)[0],bounds=(lo,hi),method="bounded",options={"xatol":1.e-10})
        candidates.append(float(opt.x))
    #endfor
    for i in range(1,len(grid)-1):
        if nlls[i] <= nlls[i-1] and nlls[i] <= nlls[i+1] and (nlls[i]<nlls[i-1] or nlls[i]<nlls[i+1]):
            opt = minimize_scalar(lambda u:profile(u)[0],bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1.e-10})
            candidates.append(float(opt.x))
        #endif
    #endfor
    candidates.append(float(grid[np.argmin(nlls)]))
    best = min(candidates,key=lambda u:profile(u)[0]); minimum,d = profile(best)
    # Resolve numerically indistinguishable endpoint minima as endpoints.
    for endpoint in (0.,1.):
        if profile(endpoint)[0] <= minimum+1.e-9:
            best=endpoint; minimum,d=profile(best); break
        #endif
    #endfor
    def ratio(u): return float(u/(1-u)) if u<1 else None
    def intervals(level):
        points = sorted(set(grid.tolist()+candidates+[best]))
        def delta(u): return 2*(profile(u)[0]-minimum)-level
        roots=[]
        for a,b in zip(points[:-1],points[1:]):
            fa,fb=delta(a),delta(b)
            if fa==0: roots.append(a)
            if fa*fb<0: roots.append(brentq(delta,a,b,xtol=1.e-10))
            if fb==0: roots.append(b)
        #endfor
        bounds=sorted(set([0.,1.]+roots)); pieces=[]
        for a,b in zip(bounds[:-1],bounds[1:]):
            if delta((a+b)/2)<=0:
                if pieces and abs(pieces[-1][1]-a)<1.e-10: pieces[-1][1]=b
                else: pieces.append([a,b])
            #endif
        #endfor
        return [dict(u_low=float(a),u_high=float(b),R_low=ratio(a),R_high=ratio(b),upper_unbounded=bool(b==1.)) for a,b in pieces]
    #enddef
    ci68,ci95=intervals(1.),intervals(3.841458820694124)
    # A flat profile does not identify R; do not report a spurious best value.
    flat = bool(np.max(nlls)-np.min(nlls)<1.e-8)
    if flat: status='unidentified'
    elif best==1.: status='infinite-limit minimum'
    elif best==0.: status='zero-boundary minimum'
    else: status='interior minimum'
    #endif
    return dict(status=status,u_best=None if flat else float(best),R_best=None if flat else ratio(best),
                c_ref=d,c_T=None if flat or best==1. else (float(d/(1-best)) if strata is None else [None if v is None else float(v/(1-best)) for v in d]),
                nll=float(minimum),delta_2nll_R0=float(max(0.,2*(profile(0.)[0]-minimum))),
                delta_2nll_Rinf=float(max(0.,2*(profile(1.)[0]-minimum))),
                intervals68=ci68,intervals95=ci95,
                profile=[dict(u=float(u),R=ratio(u),c_ref=profile(u)[1],delta_2nll=float(max(0.,2*(profile(u)[0]-minimum)))) for u in sorted(set(grid.tolist()+[best]))])
#enddef


def fit_lt_bin(periods, root, overrides, bid, fixed_uu, grid_points):
    arrays=[]; zs=[]; hs=[]; counts={}; energies={}
    for period in periods:
        with np.load(root/period/f'bin_{bid:03d}.npz') as file:
            a,z,h=design(file['signal'],period,overrides)
        #endwith
        valid=np.isfinite(a['epsilon'])&(a['epsilon']>=0)&(a['epsilon']<=1)&np.all(np.isfinite(z),axis=1)
        a,z,h=a[valid],z[valid],h[valid]
        counts[period]=dict(n=int(len(a)),n_plus=int(np.sum(h==1)),n_minus=int(np.sum(h==-1)))
        if not len(a): continue
        key='10p6' if PERIODS[period]>10.5 else str(PERIODS[period]).replace('.','p')
        energies.setdefault(key,[]).append(a)
        arrays.append(a); zs.append(z); hs.append(h)
    #endfor
    summaries={}
    for key,parts in energies.items():
        a=np.concatenate(parts)
        summaries[key]=dict(n=int(len(a)),means={k:float(np.mean(a[k])) for k in ('x','Q2','minus_tprime','epsilon')},epsilon_quantiles=np.quantile(a['epsilon'],[.05,.5,.95]).tolist())
    #endfor
    result=dict(bin=bid,n_signal=sum(c['n'] for c in counts.values()),periods=counts,energies=summaries)
    if arrays:
        a=np.concatenate(arrays); z=np.concatenate(zs); h=np.concatenate(hs)
        result.update(means={k:float(np.mean(a[k])) for k in ('x','Q2','minus_tprime','epsilon')},n_plus=int(np.sum(h==1)),n_minus=int(np.sum(h==-1)))
    #endif
    if result['n_signal']<100 or len(summaries)<2 or len(np.unique(h))<2:
        return result|dict(status='insufficient events or energy coverage')
    #endif
    uu=1.+z[:,:2]@np.asarray(fixed_uu)
    if np.any(uu<=CROSS_SECTION_FLOOR):
        return result|dict(status='invalid fixed UU denominator')
    #endif
    if np.any((a['epsilon']==0)&(z[:,2]!=0)):
        return result|dict(status='inconsistent epsilon=0 analyzing power')
    #endif
    if not np.any(z[:,2]): return result|dict(status='zero analyzing power')
    # Retain all tprime values; these strata partition the normalization only.
    strata=np.searchsorted([.25,.65],a['minus_tprime'],side='right')
    result['tprime_stratum_counts']=np.bincount(strata,minlength=3).tolist()
    result['tprime_quantiles']=np.quantile(a['minus_tprime'],[0,.05,.5,.95,1]).tolist()
    shared=profile_lt(a['epsilon'],z[:,2],h,uu,grid_points,strata)
    pooled=profile_lt(a['epsilon'],z[:,2],h,uu,grid_points)
    return result|shared|dict(pooled=pooled,delta_2nll_pooled_vs_shared=max(0.,2*(pooled['nll']-shared['nll'])))
#enddef


def run_lt(args, overrides, fixed_uu):
    periods=list(dict.fromkeys(args.periods))
    manifests={p:json.loads((args.selection/p/'selection.json').read_text()) for p in periods}
    qedges=manifests[periods[0]]['qedges']; n=NBINS*(len(qedges)-1)
    for p,m in manifests.items():
        if m.get('xedges')!=XB.tolist() or m.get('tpedges')!=TP.tolist() or m['qedges']!=qedges or len(m['bins'])!=n:
            raise ValueError(f'{p}: inconsistent selection binning; rerun channel_selection.py')
        #endif
    #endfor
    jobs=[(periods,args.selection,overrides,bid,fixed_uu,args.profile_points) for bid in range(1,n+1)]
    workers=min(args.workers,n); results={}
    print(f'Joint L/T: {n} bins with {workers} workers',flush=True)
    def record(r):
        results[r['bin']]=r; print('LT',r['bin'],r['status'],r.get('R_best'),flush=True)
    if workers==1:
        for job in jobs: record(fit_lt_bin(*job))
        #endfor
    else:
        with ProcessPoolExecutor(max_workers=workers,mp_context=get_context('spawn')) as pool:
            futures=[pool.submit(fit_lt_bin,*job) for job in jobs]
            for future in as_completed(futures): record(future.result())
            #endfor
        #endwith
    #endif
    rows=[results[i] for i in sorted(results)]
    out=args.output/'raw'; out.mkdir(parents=True,exist_ok=True)
    write_json(out/'lt_fits.json',dict(qedges=qedges,xedges=XB.tolist(),tpedges=TP.tolist(),periods=periods,fixed_uu=fixed_uu,polarization_overrides=overrides,rgk_default_polarization=.83,model='common R; three independent LU normalizations in unrestricted tprime strata; pooled one-normalization comparison',tprime_strata=[None,.25,.65,None],tprime_selection='all finite reconstructed values',background_corrected=False,profile_levels_2delta_nll=[1.,3.841458820694124],interval_note='nominal profile intervals; null R_high means no finite upper bound; null R_best means infinite-limit or unidentified, see status',rows=rows))
    with (out/'lt_fits.csv').open('w') as f:
        fields=['bin','status','n_signal','n_plus','n_minus','x','Q2','minus_tprime','epsilon','u_best','R_best','c_ref','c_T','delta_2nll_R0','delta_2nll_Rinf','R68_low','R68_high','R68_upper_unbounded','R95_low','R95_high','R95_upper_unbounded','pooled_R_best','pooled_status','pooled_R68_low','pooled_R68_high','pooled_R68_upper_unbounded','pooled_R95_low','pooled_R95_high','pooled_R95_upper_unbounded','delta_2nll_pooled_vs_shared']
        writer=csv.DictWriter(f,fieldnames=fields); writer.writeheader()
        for r in rows:
            d={k:r.get(k) for k in fields}; d.update(r.get('means',{})); d.update(pooled_R_best=r.get('pooled',{}).get('R_best'),pooled_status=r.get('pooled',{}).get('status'))
            for level in (68,95):
                ci=r.get(f'intervals{level}',[])
                if ci: d.update({f'R{level}_low':ci[0]['R_low'],f'R{level}_high':ci[-1]['R_high'],f'R{level}_upper_unbounded':ci[-1]['upper_unbounded']})
                pooled_ci=r.get('pooled',{}).get(f'intervals{level}',[])
                if pooled_ci: d.update({f'pooled_R{level}_low':pooled_ci[0]['R_low'],f'pooled_R{level}_high':pooled_ci[-1]['R_high'],f'pooled_R{level}_upper_unbounded':pooled_ci[-1]['upper_unbounded']})
                #endif
            #endfor
            writer.writerow(d)
        #endfor
    #endwith
    ticks=[0.,1/3,1/2,2/3,5/6,1.]; labels=['0','0.5','1','2','5',r'$\infty$']
    for iq in range(len(qedges)-1):
        fig,axes=plt.subplots(2,3,figsize=(13,7),squeeze=False,sharex=True) if NX==6 else plt.subplots(NX,NT,figsize=(5,2.9*NX),squeeze=False,sharex=True)
        for j,ax in enumerate(axes.flat):
            r=rows[iq*NBINS+j]; ix,it=divmod(j,NT)
            ax.set_title(f'{XB[ix]:.2f}–{XB[ix+1]:.2f}, all −t′',fontsize=10)
            if 'profile' in r:
                ax.plot([p['u'] for p in r['profile']],[p['delta_2nll'] for p in r['profile']],color='black',label='Shared R, 3 LU norms')
                ax.plot([p['u'] for p in r['pooled']['profile']],[p['delta_2nll'] for p in r['pooled']['profile']],color='tab:orange',ls='--',label='Pooled, 1 LU norm')
                ax.legend(fontsize=7,loc='lower right')
                for level in (1.,3.841458820694124): ax.axhline(level,ls='--',color='0.6',lw=.8)
                #endfor
                if r['u_best'] is not None: ax.axvline(r['u_best'],color='tab:blue',lw=1)
                ax.set_ylim(0, max(4.2,min(12.,max(p['delta_2nll'] for p in r['profile']+r['pooled']['profile'])*1.05)))
            #endif
            ax.text(.03,.96,f"N={r['n_signal']:,}\n{r['status']}",transform=ax.transAxes,va='top',fontsize=8)
            ax.set_xlim(0,1); ax.set_xticks(ticks,labels); ax.tick_params(direction='in',top=True,right=True)
            if it==0: ax.set_ylabel(r'$2\Delta\mathrm{NLL}$')
            if j>=len(axes.flat)-axes.shape[1]: ax.set_xlabel(r'$\sigma_L/\sigma_T$ (nonlinear axis)')
        #endfor
        fig.suptitle(f'Joint event-level L/T | Q² = {qedges[iq]:g}–{qedges[iq+1]:g} GeV² | fixed UU = {fixed_uu}')
        fig.tight_layout(rect=(0,0,1,.96)); fig.savefig(out/f'lt_profiles_q{iq+1}.pdf'); plt.close(fig)
    #endfor
    for path in out.glob('lt_profiles_q*.pdf'):
        suffix=path.stem.removeprefix('lt_profiles_q')
        if suffix.isdigit() and int(suffix)>=len(qedges): path.unlink()
    #endfor
    # Old independent-energy products are reproducible and incompatible with this binning.
    # Restrict deletion to known generated filenames in known analysis directories.
    import re
    old_groups=set(PERIODS)|{'10p6','10p2','8p477','6p395'}
    for mode in ('raw','sideband'):
        base=args.output/mode
        if base.is_symlink(): continue
        for key in old_groups:
            folder=base/key
            if not folder.is_dir() or folder.is_symlink(): continue
            for path in folder.iterdir():
                if path.is_file() and (path.name in ('fits.json','fits.csv') or re.fullmatch(r'ratios_q[0-9]+\.pdf',path.name)): path.unlink()
            #endfor
            if not any(folder.iterdir()): folder.rmdir()
        #endfor
        (base/'overlap.json').unlink(missing_ok=True)
        if base.is_dir() and not any(base.iterdir()): base.rmdir()
    #endfor
    print(f'Joint L/T results: {out / "lt_fits.json"}',flush=True)
#enddef


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--selection',type=Path,default=Path('output/channel_selection')); p.add_argument('--output',type=Path,default=Path('output/asymmetries')); p.add_argument('--periods',nargs='+',choices=PERIODS,default=list(PERIODS)); p.add_argument('--combine-energy',action='store_true'); p.add_argument('--individual-periods',action='store_true'); p.add_argument('--lt',action='store_true',help='Joint event-level L/T fit (default)'); p.add_argument('--profile-points',type=int,default=101); p.add_argument('--sideband',action='store_true'); p.add_argument('--polarization',action='append',default=[],metavar='PERIOD=VALUE'); p.add_argument('--workers',type=int,default=10); p.add_argument('--fixed-uu',nargs=2,type=float,default=[0.,0.],metavar=('COSPHI','COS2PHI')); p.add_argument('--float-uu',action='store_true'); args=p.parse_args(); overrides={}
    fixed_uu = None if args.float_uu else tuple(args.fixed_uu)
    if fixed_uu is not None and not all(np.isfinite(v) and PARAMETER_LIMITS[0]<=v<=PARAMETER_LIMITS[1] for v in fixed_uu): p.error('fixed UU values must be finite and within parameter limits')
    for item in args.polarization:
        key,value=item.split('=',1); value=float(value)
        if key not in PERIODS or not 0<value<=1: p.error('invalid polarization override')
        overrides[key]=value
    #endfor
    if not 1 <= args.workers <= 10: p.error('workers must be between 1 and 10')
    if sum((args.lt,args.combine_energy,args.individual_periods))>1: p.error('choose one fit mode')
    if not (args.combine_energy or args.individual_periods):
        if args.sideband or args.float_uu: p.error('joint L/T currently supports fixed UU and uncorrected signal only')
        if args.profile_points<21: p.error('profile-points must be at least 21')
        run_lt(args,overrides,fixed_uu)
        return
    #endif
    from iminuit import Minuit  # required only for existing independent fits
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
        for period, manifest in manifests.items():
            if (manifest.get('xedges') != XB.tolist() or manifest.get('tpedges') != TP.tolist()
                    or len(manifest['bins']) != NBINS*(len(manifest['qedges'])-1)):
                raise ValueError(f'{period}: selection binning does not match current scripts; rerun channel_selection.py')
            #endif
        #endfor
        if any(m['qedges'] != qedges for m in manifests.values()):
            raise ValueError('Inconsistent Q2 binning')
        #endif
        configurations[key] = (periods, qedges, {})
        for bid in range(1, NBINS*(len(qedges)-1)+1):
            # Only send the relevant bin metadata; each worker reads its own NPZ files.
            bin_meta = {p: {'bins': {bid-1: m['bins'][bid-1]}} for p,m in manifests.items()}
            jobs.append((key, bid, (periods, args.selection, overrides, args.sideband, bid, bin_meta, fixed_uu)))
        #endfor
    #endfor
    if len({tuple(v[1]) for v in configurations.values()}) != 1: raise ValueError("Inconsistent Q2 binning across energies")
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
                    args.output/('sideband' if args.sideband else 'raw')/key, fixed_uu)
    #endfor
    overlap=[]
    for bid in sorted(next(iter(configurations.values()))[2]):
        entry={"bin":bid,"energies":{}}
        for key, (_, _, results) in configurations.items():
            r=results[bid]
            entry["energies"][key]={k:r.get(k) for k in ("status","n_signal","means","epsilon_std","epsilon_quantiles","Q2_quantiles","parameters","errors")}
        #endfor
        eps=[r["means"]["epsilon"] for r in entry["energies"].values() if r["status"]=="ok" and r["means"] is not None]
        entry["epsilon_mean_span_valid"]=max(eps)-min(eps) if len(eps)>1 else None
        overlap.append(entry)
    #endfor
    write_json(args.output/('sideband' if args.sideband else 'raw')/'overlap.json',dict(qedges=next(iter(configurations.values()))[1],xedges=XB.tolist(),tpedges=TP.tolist(),fixed_uu=fixed_uu,bins=overlap))

if __name__=='__main__': main()
