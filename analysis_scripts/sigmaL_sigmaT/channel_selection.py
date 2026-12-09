#!/usr/bin/env python3
"""Diagnostic ep -> ep pi0 selection. Mass-only candidates are NOT final MLE input.
Dependencies: numpy scipy matplotlib uproot. All angles in radians, energies GeV.
Caches are chunked, versioned by input stat and script hash; outputs are local.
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
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr, gammainc
from scipy.stats import gamma
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

MP, MPI, ME = .9382720813, .1349768, .00051099895
XB = np.array([.10,.15,.20,.25,.35,.45,.60])
TP = np.array([None,None], dtype=object)  # no momentum-transfer limits
NX, NT = len(XB)-1, 1
NBINS = NX * NT
PERIODS = dict(rga_fa18_inb=10.604,rga_fa18_out=10.604,
               rga_sp18_inb=10.594,rga_sp18_out=10.594,rga_sp19_inb=10.2,
               rgk_sp24_out_8477=8.477,rgk_sp24_out_6395=6.395)
BRANCHES = ['runnum','evnum','helicity','beam_pol','fiducial_status','detector1',
            'Q2','W','x','y','phi2','t1','Mh_gammagamma','Mx2_1','Mx2_2','DepA','DepB','DepV','DepW'] + [
            f'{p}_{v}' for p in ('e','p1','p2') for v in ('p','theta','phi')]
FIELDS = ['runnum','evnum','helicity','beam_pol','Q2','W','x','y','phi2','t1','Mh_gammagamma',
          'Mx2_1','Mx2_2','t_meson','tmin_exact','minus_tprime','p_miss','mx2_full','epsilon','DepA','DepB','DepV','DepW','bin']
DTYPE = np.dtype([(k,'i8' if k in ('runnum','evnum','helicity','bin') else 'f8') for k in FIELDS])

def write_json(path, data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    tmp.replace(path)

def source_name(period):
    return f'{period.rsplit("_",1)[0] if period.startswith("rgk") else period}_{round(PERIODS[period]*1000)}MeV_epi0.root'

def track(a,p,m):
    v,th,ph = (a[f'{p}_{k}'] for k in ('p','theta','phi'))
    return np.column_stack((np.sqrt(v*v+m*m),v*np.sin(th)*np.cos(ph),v*np.sin(th)*np.sin(ph),v*np.cos(th)))

def mass2(v):
    return v[:,0]**2-np.sum(v[:,1:]**2,axis=1)

def kallen(a,b,c):
    return a*a+b*b+c*c-2*(a*b+a*c+b*c)

def tmin_exact(q2,w):
    s=w*w
    eg=(s-MP*MP-q2)/(2*w)
    ep=(s+MPI*MPI-MP*MP)/(2*w)
    q=np.sqrt(np.maximum(kallen(s,-q2,MP*MP),0))/(2*w)
    p=np.sqrt(np.maximum(kallen(s,MPI*MPI,MP*MP),0))/(2*w)
    return np.where(w>=MP+MPI,-q2+MPI*MPI-2*eg*ep+2*q*p,np.nan)

def bin_indices(x,tp,q2,qedges):
    ix,iq=[np.searchsorted(edges,v,side='right')-1 for edges,v in ((XB,x),(qedges,q2))]
    it=np.zeros_like(ix)
    valid=(ix>=0)&(ix<NX)&(it>=0)&(it<NT)&(iq>=0)&(iq<len(qedges)-1)&np.isfinite(x)&np.isfinite(tp)&np.isfinite(q2)
    return np.where(valid,iq*NBINS+ix*NT+it,-1)

def derive(a,energy,qedges):
    e,p,pi=track(a,'e',ME),track(a,'p1',MP),track(a,'p2',MPI)
    beam=np.zeros_like(e); beam[:,0]=energy; beam[:,3]=np.sqrt(energy**2-ME**2)
    q=beam-e; missing=q-p-pi; missing[:,0]+=MP
    tm=mass2(q-pi); t0=tmin_exact(a['Q2'],a['W']); tp=t0-tm
    # Fixed nominal pion mass matches charged-pion convention; measured mass is selection only.
    eps=a['DepB']/a['DepA']
    values=dict(a,t_meson=tm,tmin_exact=t0,minus_tprime=tp,p_miss=np.linalg.norm(missing[:,1:],axis=1),mx2_full=mass2(missing),epsilon=eps,bin=bin_indices(a['x'],tp,a['Q2'],qedges))
    good=(a['fiducial_status']==3)&(a['Q2']>1)&(a['W']>2)&(a['y']>0)&(a['y']<.8)&(values['bin']>=0)&(a['DepA']>0)&(eps>=0)&(eps<=1)
    good &= np.logical_and.reduce([np.isfinite(values[k]) for k in FIELDS])
    out=np.empty(np.count_nonzero(good),dtype=DTYPE)
    for k in FIELDS:
        out[k]=values[k][good]
    #endfor
    return out

def cache_period(source,folder,energy,qedges,args):
    import uproot
    folder.mkdir(parents=True,exist_ok=True)
    st=source.stat(); sig=dict(source=str(source.resolve()),size=st.st_size,mtime=st.st_mtime_ns,energy=energy,qedges=qedges.tolist(),xedges=XB.tolist(),tpedges=TP.tolist(),tprime_selection="all finite reconstructed values",max_entries=args.max_entries,code=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    manifest=folder/'manifest.json'
    if manifest.exists() and not args.rebuild_cache:
        old=json.loads(manifest.read_text())
        if old['signature']==sig and all((folder/n).exists() for n in old['chunks']):
            return old
        #endif
    #endif
    manifest.unlink(missing_ok=True)
    chunks=[]; n=0
    with uproot.open(source) as f:
        tree=f['PhysicsEvents']; absent=set(BRANCHES)-set(tree.keys())
        if absent: raise ValueError(f'{source}: missing {sorted(absent)}')
        for a in tree.iterate(BRANCHES,library='np',step_size='100 MB',entry_stop=args.max_entries):
            r=derive(a,energy,qedges); name=f'chunk_{len(chunks):05d}.npy'; np.save(folder/name,r); chunks.append(name); n+=len(r)
            print(f'{source.name}: cached {n:,}',flush=True)
        #endfor
    meta=dict(signature=sig,chunks=chunks,rows=n); write_json(manifest,meta)
    for path in folder.glob("chunk_*.npy"):
        if path.name not in chunks and path.stem.removeprefix("chunk_").isdigit(): path.unlink()
    #endfor
    return meta

def deviance(y,m):
    m=np.maximum(m,1e-12); term=m-y
    nz=y>0; term[nz]+=y[nz]*np.log(y[nz]/m[nz])
    return np.sign(m-y)*np.sqrt(2*np.maximum(term,0))

def peak_model(edges,p,kind,background=True):
    if kind=='momentum':
        ns,mode,shape,nb,gap=p
        s=ns*np.diff(gammainc(shape,edges/(mode/(shape-1))))
        b=nb*np.diff(gammainc(3,edges/((mode+gap)/2)))
    else:
        ns,mu,sigma,nb,slope=p
        s=ns*np.diff(ndtr((edges-mu)/sigma))
        u=(edges-edges[0])/(edges[-1]-edges[0]); b=nb*np.diff(u+slope*(u*u-u))
    #endif
    return s,b if background else np.zeros_like(s)

def fit_peak(values,kind,truncated=False,nsigma=3):
    if kind=='pi0':
        lo,hi=(.11,.16) if truncated else (.06,.30); mu=.135; sig=.009; ml,mh=.115,.155; sl,sh=.002,.035
    elif kind=='proton':
        lo,hi=-.3,2.4; mu=MP**2; sig=.13; ml,mh=.60,1.16; sl,sh=.015,.40
    else:
        lo,hi=0,.6
    #endif
    edges=np.linspace(lo,hi,101 if kind!='momentum' else 121); y,_=np.histogram(values,edges); n=int(y.sum())
    result=dict(kind=kind,usable=False,entries=n,range=[lo,hi],truncated=bool(truncated))
    if n<100: return result|dict(reason='fewer than 100 entries'),edges,y
    if kind=='momentum':
        lower=[0,.005,1.2,0,.035]; upper=[n*10,.25,20,n*10,.6]; starts=[[n*.8,m,s,n*.2,.15] for m in (.035,.08,.13) for s in (3,6)]
    else:
        lower=[0,ml,sl,0,-.99]; upper=[n*10,mh,sh,n*10,.99]; starts=[[n*.8,mu,sig*f,n*.2,0] for f in (.6,1,1.5)]
    #endif
    # Truncated input: fit a truncated Gaussian only; no claim of background purity.
    def predict(p):
        s,b=peak_model(edges,p,kind,not truncated); return s+b
    if truncated:
        opt=least_squares(lambda p:deviance(y,predict([*p,0,0])),starts[1][:3],bounds=(lower[:3],upper[:3]))
        p=np.r_[opt.x,0,0]
    else:
        opts=[least_squares(lambda p:deviance(y,predict(p)),s,bounds=(lower,upper),max_nfev=1500) for s in starts]
        opt=min(opts,key=lambda o:np.dot(o.fun,o.fun)); p=opt.x
    #endif
    if kind=='momentum':
        cut=[0,float(gamma.ppf(ndtr(nsigma),p[2],scale=p[1]/(p[2]-1)))]
    else:
        cut=[max(lo,p[1]-nsigma*p[2]),min(hi,p[1]+nsigma*p[2])]
    #endif
    ok=bool(opt.success and p[0]>20 and p[1]>lower[1]+.001*(upper[1]-lower[1]) and p[1]<upper[1]-.001*(upper[1]-lower[1]) and p[2]>lower[2]+.001*(upper[2]-lower[2]) and p[2]<upper[2]-.001*(upper[2]-lower[2]) and cut[1]<=hi)
    result.update(usable=ok,parameters=p.tolist(),cut=cut,deviance=float(np.dot(opt.fun,opt.fun)),reason='preliminary' if ok else 'fit failed or parameter at bound')
    return result,edges,y

def plot_fit(ax,fit,edges,y):
    ax.stairs(y,edges,color='black',lw=1); ax.tick_params(labelsize=8,direction='in',top=True,right=True)
    if 'parameters' in fit:
        s,b=peak_model(edges,fit['parameters'],fit['kind'],not fit['truncated']); x=(edges[1:]+edges[:-1])/2
        ax.plot(x,s+b,color='tab:red',lw=1.3); ax.plot(x,b,'--',color='tab:blue',lw=1); ax.plot(x,s,':',color='tab:green',lw=1)
        for v in fit['cut']: ax.axvline(v,color='tab:green',ls='--',lw=.9)
        #endfor
    #endif
    ax.text(.97,.95,f"N = {fit['entries']:,}\n"+('' if fit['usable'] else 'UNRESOLVED')+('\nTRUNCATED INPUT' if fit['truncated'] else ''),transform=ax.transAxes,ha='right',va='top',fontsize=8)
    if fit['kind']=='pi0': ax.set_xlim(.06,.30)

def select_period(cache,meta,out,qedges,args):
    """Preliminary fixed cuts; overlay final selection on independent mass-only diagnostics."""
    from matplotlib.colors import LogNorm
    out.mkdir(parents=True,exist_ok=True)
    (out/'diagnostics.json').unlink(missing_ok=True)
    chunks=[np.load(cache/n,mmap_mode='r') for n in meta['chunks']]
    wide=any(np.any((c['Mh_gammagamma']<.1099)|(c['Mh_gammagamma']>.1601)) for c in chunks)
    if args.mass_mode=='wide' and not wide:
        raise ValueError('Wide mass mode requested but no entries outside 0.11–0.16 GeV')
    #endif
    truncated=args.mass_mode=='truncated' or (args.mass_mode=='auto' and not wide)
    if truncated:
        print(f'{out.name}: truncated mass input; Gaussian only; no sideband correction possible',flush=True)
    #endif
    specs=[('full_missing_mass','mx2_full',r'$M_X^2(ep\pi^0)$ (GeV$^2$)',(-.15,.15),0.),
           ('missing_pion','Mx2_1',r'$M_X^2(ep)$ (GeV$^2$)',(-.5,.5),MPI**2),
           ('missing_momentum','p_miss',r'$p_{\rm miss}$ (GeV)',(0.,.6),0.),
           ('missing_proton','Mx2_2',r'$M_X^2(e\pi^0)$ (GeV$^2$)',(-.3,2.4),MP**2)]
    pairs=[('full_missing_mass_vs_momentum','mx2_full','p_miss',specs[0][2],specs[2][2],specs[0][3],specs[2][3]),
           ('missing_pion_vs_missing_proton','Mx2_1','Mx2_2',specs[1][2],specs[3][2],specs[1][3],specs[3][3]),
           ('delta_t_vs_momentum','delta_t','p_miss',r'$t_\pi-t_p$ (GeV$^2$)',specs[2][2],(-1.,1.),specs[2][3])]
    # Accumulate inclusive 2D histograms without retaining a second full event sample.
    hist2=[np.zeros((120,120),dtype=np.int64) for _ in pairs]
    records=[]
    final=out.parent.parent/"channel_selection"/out.name if args.selection_output is None else args.selection_output/out.name
    final.mkdir(parents=True,exist_ok=True)
    (final/"selection.json").unlink(missing_ok=True)
    selected_records=[]
    for iq in range(len(qedges)-1):
        figs=[plt.subplots(2,3,figsize=(12,7),squeeze=False) for _ in range(5)] if NX==6 else [plt.subplots(NX,NT,figsize=(8,2.8*NX),squeeze=False) for _ in range(5)]
        for j in range(NBINS):
            bid=iq*NBINS+j
            a=np.concatenate([c[c['bin']==bid] for c in chunks]) if chunks else np.empty(0,DTYPE)
            f,edges,y=fit_peak(a['Mh_gammagamma'],'pi0',truncated,args.nsigma)
            ax=figs[0][1].flat[j]
            plot_fit(ax,f,edges,y)
            ax.set_xlabel(r'$M_{\gamma\gamma}$ (GeV)',fontsize=9)
            ax.set_title(f'Bin {j+1}: {XB[j//NT]:.2f}–{XB[j//NT+1]:.2f}, all −t′',fontsize=9)
            current=a[(a['Mh_gammagamma']>=f['cut'][0])&(a['Mh_gammagamma']<=f['cut'][1])] if f['usable'] else a[:0]
            def exclusive_mask(events):
                return (np.abs(events['mx2_full']) < args.mx2_max) & (events['p_miss'] < args.pmiss_max)
            signal=current[exclusive_mask(current)]
            side=a[:0]
            frac=None
            if f['usable'] and not truncated:
                side=a[(a['Mh_gammagamma']>=max(.18,f['cut'][1])) & (a['Mh_gammagamma']<.25)]
                side=side[exclusive_mask(side)]
                post,_,_=fit_peak(a[exclusive_mask(a)]['Mh_gammagamma'],'pi0',False,args.nsigma)
                if post['usable']:
                    ns,mu,sig,nb,slope=post['parameters']; l,h=f['cut']; u,v=(l-.06)/.24,(h-.06)/.24
                    ss=ns*(ndtr((h-mu)/sig)-ndtr((l-mu)/sig)); bb=nb*((v-u)+slope*(v*v-v-u*u+u))
                    frac=float(bb/max(ss+bb,1e-12))
                #endif
            #endif
            np.savez_compressed(final/f'bin_{bid+1:03d}.npz',signal=signal,sideband=side)
            selected_records.append(dict(bin=bid+1,cuts=[f],signal=len(signal),sideband=len(side),background_fraction=frac,mass_selected=len(current),after_full_mass=int(np.sum(np.abs(current['mx2_full'])<args.mx2_max))))
            stats={}
            for k,(name,field,label,limits,reference) in enumerate(specs,1):
                ax=figs[k][1].flat[j]; v=current[field]
                counts,edges=np.histogram(v,bins=120,range=limits)
                ax.stairs(counts,edges,color='black',lw=1)
                ax.stairs(np.histogram(signal[field],bins=edges)[0],edges,color='tab:blue',lw=1.2)
                for boundary in ({'mx2_full':[-args.mx2_max,args.mx2_max],'p_miss':[args.pmiss_max]}.get(field,[])):
                    ax.axvline(boundary,color='tab:green',ls='--',lw=1)
                #endfor
                ax.axvline(reference,color='tab:red',ls='--',lw=1)
                ax.set_xlim(*limits); ax.set_xlabel(label,fontsize=9)
                ax.tick_params(labelsize=8,direction='in',top=True,right=True)
                ax.set_title(f'Bin {j+1}: {XB[j//NT]:.2f}–{XB[j//NT+1]:.2f}, all −t′',fontsize=9)
                ax.text(.97,.95,f'N = {len(v):,}\nIn range = {counts.sum():,}',transform=ax.transAxes,ha='right',va='top',fontsize=8)
                stats[name]=dict(entries=len(v),in_range=int(counts.sum()),quantiles=np.quantile(v,[.01,.05,.16,.5,.84,.95,.99]).tolist() if len(v) else None)
            #endfor
            for k,(_,xf,yf,_,_,xr,yr) in enumerate(pairs):
                x=current['t_meson']-current['t1'] if xf=='delta_t' else current[xf]
                h,_,_=np.histogram2d(x,current[yf],bins=120,range=[xr,yr]); hist2[k]+=h.astype(np.int64)
            #endfor
            # Diagnostic-only files deliberately cannot be read as final signal samples.
            np.savez_compressed(out/f'candidate_bin_{bid+1:03d}.npz',candidates=current)
            records.append(dict(bin=bid+1,initial=len(a),mass_selected=len(current),selected=len(signal),mass_fit=f,diagnostics=stats))
        #endfor
        for (fig,axes),kind in zip(figs,['mass']+[x[0] for x in specs]):
            fig.suptitle(f'{out.name} | {kind} | Q² bin {iq+1} | '+('baseline' if kind=='mass' else f'black: mass only; blue: final selection'))
            fig.tight_layout(rect=(0,0,1,.97)); fig.savefig(out/f'{kind}_q{iq+1}.pdf'); plt.close(fig)
        #endfor
    #endfor
    for h,(name,_,_,xl,yl,xr,yr) in zip(hist2,pairs):
        fig,ax=plt.subplots(figsize=(8,6)); norm=LogNorm(vmin=1,vmax=max(2,int(h.max())))
        im=ax.pcolormesh(np.linspace(*xr,121),np.linspace(*yr,121),np.ma.masked_less_equal(h.T,0),norm=norm,cmap='viridis',shading='flat')
        fig.colorbar(im,ax=ax,label='Events'); ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(f'{out.name} | mass selection only | all kinematic bins'); ax.tick_params(direction='in',top=True,right=True)
        fig.tight_layout(); fig.savefig(out/f'{name}.pdf'); plt.close(fig)
    #endfor
    write_json(out/'diagnostics.json',dict(period=out.name,energy=meta['signature']['energy'],qedges=qedges.tolist(),xedges=XB.tolist(),tpedges=TP.tolist(),tprime_selection="all finite reconstructed values",truncated=truncated,nsigma=args.nsigma,selection_stage='mass_only_not_for_mle',quantile_levels=[.01,.05,.16,.5,.84,.95,.99],bins=records,cache_signature=meta['signature']))
    write_json(final/'selection.json',dict(period=out.name,energy=meta['signature']['energy'],qedges=qedges.tolist(),xedges=XB.tolist(),tpedges=TP.tolist(),tprime_selection="all finite reconstructed values",truncated=truncated,nsigma=args.nsigma,selection_stage='preliminary_fixed_cuts',mx2_max=args.mx2_max,pmiss_max=args.pmiss_max,bins=selected_records,cache_signature=meta['signature']))
    # Remove stale numbered products from previous, finer binning only.
    for folder, pattern, prefix, limit in ((out, 'candidate_bin_*.npz', 'candidate_bin_', len(records)),
                                            (final, 'bin_*.npz', 'bin_', len(records))):
        for path in folder.glob(pattern):
            suffix = path.stem.removeprefix(prefix)
            if suffix.isdigit() and int(suffix) > limit: path.unlink()
        #endfor
    #endfor
    for kind in ['mass'] + [x[0] for x in specs]:
        for path in out.glob(f'{kind}_q*.pdf'):
            suffix = path.stem.removeprefix(f'{kind}_q')
            if suffix.isdigit() and int(suffix) >= len(qedges): path.unlink()
        #endfor
    #endfor
    print(f"{out.name}: {sum(r['signal'] for r in selected_records):,} final selected events",flush=True)
    print(f"{out.name}: {sum(r['initial'] for r in records):,} baseline -> {sum(r['mass_selected'] for r in records):,} mass-selected candidates",flush=True)

def process_period(period, q, args):
    cache = args.cache_dir / period
    meta = cache_period(args.input_dir / source_name(period), cache, PERIODS[period], q, args)
    select_period(cache, meta, args.output / period, q, args)


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--input-dir',type=Path,default=Path('/volatile/clas12/thayward/pi0_sigmaL_sigmaT')); p.add_argument('--cache-dir',type=Path,default=Path('/volatile/clas12/thayward/cache/pi0_sigmaL_sigmaT')); p.add_argument('--output',type=Path,default=Path('output/channel_diagnostics')); p.add_argument('--periods',nargs='+',choices=PERIODS,default=list(PERIODS)); p.add_argument('--q2-edges',nargs='+',type=float,default=[1.0,1.5,2.0,2.5,3.0,4.0]); p.add_argument('--mass-mode',choices=['auto','truncated','wide'],default='auto'); p.add_argument('--nsigma',type=float,default=2); p.add_argument('--max-entries',type=int); p.add_argument('--rebuild-cache',action='store_true'); p.add_argument('--mx2-max',type=float,default=.03); p.add_argument('--pmiss-max',type=float,default=.25); p.add_argument('--selection-output',type=Path,default=Path('output/channel_selection')); p.add_argument('--workers',type=int,default=10); args=p.parse_args(); q=np.array(args.q2_edges)
    if not all(np.isfinite(v) and v>0 for v in (args.mx2_max,args.pmiss_max)): p.error('Exclusivity thresholds must be positive and finite')
    if args.output.resolve()==args.selection_output.resolve(): p.error('Diagnostic and selection outputs must differ')
    if len(q)<2 or not np.all(np.diff(q)>0): p.error('Q2 edges must increase')
    if not np.isfinite(args.nsigma) or args.nsigma<=0: p.error('nsigma must be positive')
    if args.output.resolve()==Path('output/channel_selection').resolve(): p.error('Use a separate diagnostic output directory')
    if not 1 <= args.workers <= 10: p.error('workers must be between 1 and 10')
    periods = list(dict.fromkeys(args.periods))
    workers = min(args.workers, len(periods))
    print(f'Processing {len(periods)} periods with {workers} workers', flush=True)
    if workers == 1:
        for period in periods:
            process_period(period, q, args)
        #endfor
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('spawn')) as pool:
            futures = {pool.submit(process_period, period, q, args): period for period in periods}
            for future in as_completed(futures):
                future.result()
                print(f'{futures[future]}: complete', flush=True)
            #endfor
        #endwith
    #endif

if __name__=='__main__': main()
