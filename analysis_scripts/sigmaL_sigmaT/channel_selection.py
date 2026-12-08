#!/usr/bin/env python3
"""Preliminary ep -> ep pi0 selection. Run before fit_asymmetries.py.
Dependencies: numpy scipy matplotlib uproot. All angles in radians, energies GeV.
Caches are chunked, versioned by input stat and script hash; outputs are local.
"""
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
XB = np.array([.10,.25,.35,.45,.60])
TP = np.array([.05,.25,.45,.65,.85,1.05,1.25])
PERIODS = dict(rga_fa18_inb=10.604,rga_fa18_out=10.604,
               rga_sp18_inb=10.594,rga_sp18_out=10.594,rga_sp19_inb=10.2,
               rgk_sp24_out_8477=8.477,rgk_sp24_out_6395=6.395)
BRANCHES = ['runnum','evnum','helicity','beam_pol','fiducial_status','detector1',
            'Q2','W','x','y','phi2','t1','Mh_gammagamma','Mx2_2','DepA','DepB','DepV','DepW'] + [
            f'{p}_{v}' for p in ('e','p1','p2') for v in ('p','theta','phi')]
FIELDS = ['runnum','evnum','helicity','beam_pol','Q2','W','x','y','phi2','t1','Mh_gammagamma',
          'Mx2_2','t_meson','tmin_exact','minus_tprime','p_miss','mx2_full','epsilon','DepA','DepB','DepV','DepW','bin']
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
    ix,it,iq=[np.searchsorted(edges,v,side='right')-1 for edges,v in ((XB,x),(TP,tp),(qedges,q2))]
    valid=(ix>=0)&(ix<4)&(it>=0)&(it<6)&(iq>=0)&(iq<len(qedges)-1)&np.isfinite(x)&np.isfinite(tp)&np.isfinite(q2)
    return np.where(valid,iq*24+ix*6+it,-1)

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
    st=source.stat(); sig=dict(source=str(source.resolve()),size=st.st_size,mtime=st.st_mtime_ns,energy=energy,qedges=qedges.tolist(),max_entries=args.max_entries,code=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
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
    meta=dict(signature=sig,chunks=chunks,rows=n); write_json(manifest,meta); return meta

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
    out.mkdir(parents=True,exist_ok=True)
    (out/'selection.json').unlink(missing_ok=True)
    chunks=[np.load(cache/n,mmap_mode='r') for n in meta['chunks']]
    wide=any(np.any((c['Mh_gammagamma']<.1099)|(c['Mh_gammagamma']>.1601)) for c in chunks)
    if args.mass_mode=='wide' and not wide: raise ValueError('Wide mass mode requested but no entries outside 0.11–0.16 GeV; reprocess input or use truncated mode')
    truncated=args.mass_mode=='truncated' or (args.mass_mode=='auto' and not wide)
    if truncated: print(f'{out.name}: truncated mass input; no sideband correction possible',flush=True)
    records=[]; selections=[]
    for iq in range(len(qedges)-1):
        figs=[plt.subplots(4,6,figsize=(18,11),sharex=False) for _ in range(3)]
        for j in range(24):
            bid=iq*24+j; a=np.concatenate([c[c['bin']==bid] for c in chunks]) if chunks else np.empty(0,DTYPE)
            current=a; cuts=[]; massfit=None
            for k,(kind,field,label) in enumerate([('pi0','Mh_gammagamma',r'$M_{\gamma\gamma}$ (GeV)'),('proton','Mx2_2',r'$M_X^2(e\pi^0)$ (GeV$^2$)'),('momentum','p_miss',r'$p_{\rm miss}$ (GeV)')]):
                f,edges,y=fit_peak(current[field],kind,truncated and k==0,args.nsigma); cuts.append(f)
                ax=figs[k][1].flat[j]; plot_fit(ax,f,edges,y); ax.set_xlabel(label,fontsize=9); ax.set_title(f'Bin {j+1}: {XB[j//6]:.2f}–{XB[j//6+1]:.2f}, {TP[j%6]:.2f}–{TP[j%6+1]:.2f}',fontsize=9)
                if k==0: massfit=f
                current=current[(current[field]>=f['cut'][0])&(current[field]<=f['cut'][1])] if f['usable'] else current[:0]
            #endfor
            # Apply identical exclusivity cuts to a high-mass sideband, not independently tuned cuts.
            side=a[:0]; frac=None
            if all(f['usable'] for f in cuts) and not truncated:
                side=a[(a['Mh_gammagamma']>=max(.18,massfit['cut'][1]))&(a['Mh_gammagamma']<.25)]
                for f,field in zip(cuts[1:],['Mx2_2','p_miss']):
                    side=side[(side[field]>=f['cut'][0])&(side[field]<=f['cut'][1])]
                #endfor
                # Refit mass AFTER exclusivity to estimate the actual selected contamination.
                exclusive=a
                for f,field in zip(cuts[1:],['Mx2_2','p_miss']):
                    exclusive=exclusive[(exclusive[field]>=f['cut'][0])&(exclusive[field]<=f['cut'][1])]
                #endfor
                post,_,_=fit_peak(exclusive['Mh_gammagamma'],'pi0',False,args.nsigma)
                if post['usable']:
                    ns,mu,sig,nb,slope=post['parameters']; l,h=massfit['cut']; u,v=(l-.06)/.24,(h-.06)/.24
                    s=ns*(ndtr((h-mu)/sig)-ndtr((l-mu)/sig)); b=nb*((v-u)+slope*(v*v-v-u*u+u)); frac=float(b/max(s+b,1e-12))
                #endif
            #endif
            np.savez_compressed(out/f'bin_{bid+1:03d}.npz',signal=current,sideband=side)
            records.append(dict(bin=bid+1,cuts=cuts,signal=len(current),sideband=len(side),background_fraction=frac))
        #endfor
        for (fig,axes),kind in zip(figs,['mass','missing_proton','missing_momentum']):
            fig.suptitle(f'{out.name} | {kind} | Q² bin {iq+1}'); fig.tight_layout(rect=(0,0,1,.97)); fig.savefig(out/f'{kind}_q{iq+1}.pdf'); plt.close(fig)
        #endfor
    #endfor
    write_json(out/'selection.json',dict(period=out.name,energy=meta['signature']['energy'],qedges=qedges.tolist(),truncated=truncated,nsigma=args.nsigma,preselection='fiducial_status==3; Q2>1; W>2; 0<y<0.8; finite; analysis bins',bins=records,cache_signature=meta['signature']))

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--input-dir',type=Path,default=Path('/volatile/clas12/thayward/pi0_sigmaL_sigmaT')); p.add_argument('--cache-dir',type=Path,default=Path('/volatile/clas12/thayward/cache/pi0_sigmaL_sigmaT')); p.add_argument('--output',type=Path,default=Path('output/channel_selection')); p.add_argument('--periods',nargs='+',choices=PERIODS,default=list(PERIODS)); p.add_argument('--q2-edges',nargs='+',type=float,default=[1,100]); p.add_argument('--mass-mode',choices=['auto','truncated','wide'],default='auto'); p.add_argument('--nsigma',type=float,default=3); p.add_argument('--max-entries',type=int); p.add_argument('--rebuild-cache',action='store_true'); args=p.parse_args(); q=np.array(args.q2_edges)
    if len(q)<2 or not np.all(np.diff(q)>0): p.error('Q2 edges must increase')
    for period in args.periods:
        cache=args.cache_dir/period; meta=cache_period(args.input_dir/source_name(period),cache,PERIODS[period],q,args); select_period(cache,meta,args.output/period,q,args)
    #endfor

if __name__=='__main__': main()
