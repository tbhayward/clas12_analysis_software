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
        fig,axes=plt.subplots(3,NX,figsize=(14,8),sharex=True,squeeze=False)
        for j in range(NX):
            for k,name in enumerate(NAMES):
                ax=axes[k,j]; ax.axhline(0,color='0.6',ls='--',lw=.8)
                rr=[r for r in rows[iq*NBINS+j*NT:iq*NBINS+(j+1)*NT] if r['status']=='ok']
                if fixed_uu is not None and k < 2:
                    ax.axhline(fixed_uu[k],color='tab:blue',ls=':'); ax.text(.05,.90,'Fixed (not fitted)',transform=ax.transAxes,fontsize=9)
                elif rr: ax.errorbar([r['means']['minus_tprime'] for r in rr],[r['parameters'][k] for r in rr],yerr=[r['errors'][k] for r in rr],fmt='o',color='black',ms=4,capsize=2)
                ax.set_xlim(TP[0],TP[-1]); ax.tick_params(direction='in',top=True,right=True)
                ax.set_ylim((-1.0, 1.0) if k < 2 else (-0.4, 0.4))
                if k==0: ax.set_title(f'{XB[j]:.2f} < xB < {XB[j+1]:.2f}')
                if j==0: ax.set_ylabel([r'$F_{UU}^{\cos\phi}/F_{UU}$',r'$F_{UU}^{\cos 2\phi}/F_{UU}$',r'$F_{LU}^{\sin\phi}/F_{UU}$'][k])
                if k==2: ax.set_xlabel(r'$-t\prime$ (GeV$^2$)')
            #endfor
        #endfor
        fig.suptitle(f'{out.name} | {qedges[iq]:g}–{qedges[iq+1]:g} GeV² Q² | '+('sideband corrected' if correction else 'uncorrected preliminary')); fig.tight_layout(rect=(0,0,1,.96)); fig.savefig(out/f'ratios_q{iq+1}.pdf'); plt.close(fig)
    #endfor
    for path in out.glob('ratios_q*.pdf'):
        suffix = path.stem.removeprefix('ratios_q')
        if suffix.isdigit() and int(suffix) >= len(qedges): path.unlink()
    #endfor


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--selection',type=Path,default=Path('output/channel_selection')); p.add_argument('--output',type=Path,default=Path('output/asymmetries')); p.add_argument('--periods',nargs='+',choices=PERIODS,default=list(PERIODS)); p.add_argument('--combine-energy',action='store_true'); p.add_argument('--sideband',action='store_true'); p.add_argument('--polarization',action='append',default=[],metavar='PERIOD=VALUE'); p.add_argument('--workers',type=int,default=10); p.add_argument('--fixed-uu',nargs=2,type=float,default=[0.,0.],metavar=('COSPHI','COS2PHI')); p.add_argument('--float-uu',action='store_true'); args=p.parse_args(); overrides={}
    fixed_uu = None if args.float_uu else tuple(args.fixed_uu)
    if fixed_uu is not None and not all(np.isfinite(v) and PARAMETER_LIMITS[0]<=v<=PARAMETER_LIMITS[1] for v in fixed_uu): p.error('fixed UU values must be finite and within parameter limits')
    from iminuit import Minuit  # fail before starting workers if dependency is missing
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
