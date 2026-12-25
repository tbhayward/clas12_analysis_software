#!/usr/bin/env python3
"""Draw seven pi+ ratios with supplied cumulative beam-axis BDM predictions."""
import csv
import math
import os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR', '/tmp/rgc_prl_matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

def read(path):
    with path.open() as stream:
        return list(csv.DictReader(line for line in stream if not line.startswith('#')))

data = [r for r in read(ROOT / 'data/measurements.csv') if r['channel'] == 'pip']
model_dir = ROOT / 'data/bdm_v20_beam'
models = [read(model_dir / name) for name in ('s2_odd.csv', 's3_even.csv', 's4_pole.csv')]
full = read(model_dir / 'full_reference.csv')
obs = [
 ('u1','A_UU_cosphi',r'$F_{UU}^{\cos\phi}/F_{UU}$'),
 ('u2','A_UU_cos2phi',r'$F_{UU}^{\cos2\phi}/F_{UU}$'),
 ('lu1','A_LU_sinphi',r'$F_{LU}^{\sin\phi}/F_{UU}$'),
 ('ul1','A_UL_sinphi',r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$'),
 ('ul2','A_UL_sin2phi',r'$F_{UL,\mathrm{lab}}^{\sin2\phi}/F_{UU}$'),
 ('ll0','A_LL',r'$F_{LL,\mathrm{lab}}/F_{UU}$'),
 ('ll1','A_LL_cosphi',r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$'),
]
keys = ('xB','Q2','minus_tprime')
assert all(len(rows) == 64 for rows in models + [full])
for model in models:
    assert all(all(abs(float(a[k])-float(b[k])) < 1e-7 for k in keys) for a,b in zip(model,full))
for a,b in zip(models[-1],full):
    for _,key,_ in obs:
        assert abs(float(a[key])-float(b[key])) < 1.1e-5, (key,a[key],b[key])
# The decomposition supplies central curves only. The full CSV provides the replica bounds.
models[-1] = full
assert all(float(r[c+'_lo'])+float(r[c+'_hi']) >= 0 for r in full for _,c,_ in obs)
assert all(len([r for r in data if r['observable']==ob and int(r['x_index'])==i]) == 6 for ob,_,_ in obs for i in range(4))
styles = [('#b8372c','-.',r'Longitudinal + chiral-odd'),
          ('#78509a','--',r'$+$ chiral-even'),
          ('#0074b5','-',r'$+$ pion pole (full)')]
labels = [r'$0.10<x_B<0.25$', r'$0.25<x_B<0.35$',r'$0.35<x_B<0.45$',r'$0.45<x_B<0.60$']
xb = [.2,.3,.4,.5]
ranges = {'u1':(-.4,.8,.2),'u2':(-.8,.6,.2),'lu1':(-.2,.3,.1),'ul1':(-.3,.3,.1),'ul2':(-.4,.1,.1),'ll0':(.2,1.,.2),'ll1':(-.4,.8,.2)}
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':14,'xtick.labelsize':13,'ytick.labelsize':13,'axes.unicode_minus':True})
(ROOT/'figures').mkdir(exist_ok=True)
for ob,col,ylabel in obs:
    selected = [r for r in data if r['observable'] == ob]
    lo,hi,step = ranges[ob]
    lower = [float(r['value'])-max(float(r['stat']),float(r['syst'])) for r in selected]
    upper = [float(r['value'])+max(float(r['stat']),float(r['syst'])) for r in selected]
    for rows in models:
        lower += [float(r[col])-float(r.get(col+'_lo',0)) for r in rows]
        upper += [float(r[col])+float(r.get(col+'_hi',0)) for r in rows]
    lo = min(lo, math.floor((min(lower)+1e-10)/step)*step)
    hi = max(hi, math.ceil((max(upper)-1e-10)/step)*step)
    fig,axes = plt.subplots(2,2,figsize=(8.4,6.5),sharex=True,sharey=True,gridspec_kw={'wspace':0,'hspace':0})
    for i,ax in enumerate(axes.flat):
        for j,(rows,(color,linestyle,_)) in enumerate(zip(models,styles)):
            rr=sorted((r for r in rows if abs(float(r['xB'])-xb[i])<1e-7),key=lambda r:float(r['minus_tprime']))
            x=np.array([float(r['minus_tprime']) for r in rr]);y=np.array([float(r[col]) for r in rr])
            if j==2:
                low=np.array([float(r[col+'_lo']) for r in rr]);high=np.array([float(r[col+'_hi']) for r in rr])
                ax.fill_between(x,y-low,y+high,color=color,alpha=.17,linewidth=0,zorder=1)
            ax.plot(x,y,color=color,linestyle=linestyle,lw=1.8,zorder=2)
        rr=sorted((r for r in selected if int(r['x_index'])==i),key=lambda r:float(r['x']))
        for r in rr:
            x=float(r['x']);y=float(r['value']);err=float(r['syst'])
            ax.add_patch(Rectangle((x-.025,y-err),.05,2*err,facecolor='0.35',edgecolor='none',alpha=.25,zorder=3))
        ax.errorbar([float(r['x']) for r in rr],[float(r['value']) for r in rr],yerr=[float(r['stat']) for r in rr],fmt='o',color='black',mfc='black',ms=4,lw=.9,capsize=2,zorder=4)
        ax.axhline(0,color='0.7',lw=.7,ls='--',zorder=0)
        ax.set_xlim(0,1.25);ax.set_ylim(lo,hi);ax.set_yticks(np.round(np.arange(lo,hi+step/2,step),5));ax.set_xticks(np.arange(.2,1.21,.2))
        ax.tick_params(direction='in',top=True,right=True,labelbottom=i>=2,labelleft=i%2==0)
        if i==0: ax.get_yticklabels()[0].set_visible(False)
        ax.text(.035,.025,labels[i],transform=ax.transAxes,va='bottom',fontsize=13,bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=1))
    fig.supxlabel(r"$-t'$ (GeV$^2$)",y=.145,fontsize=18)
    fig.supylabel(ylabel,x=.025,y=(.255+.98)/2,fontsize=18,verticalalignment='center')
    handles=[Line2D([0],[0],color=c,ls=ls,lw=1.8,label=label) for c,ls,label in styles]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.055),ncol=3,frameon=False,fontsize=11,columnspacing=1.2,handlelength=2.4)
    fig.legend(handles=[Line2D([0],[0],color='black',marker='o',mfc='black',ls='none',label='CLAS12 (stat.)'),Patch(facecolor='0.35',alpha=.25,label='Point-to-point syst.')],loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False,fontsize=11)
    fig.subplots_adjust(left=.13,right=.98,bottom=.255,top=.98,wspace=0,hspace=0)
    fig.savefig(ROOT / f'figures/highlight_{ob}.png',dpi=250)
    plt.close(fig)
    print(ob, f'{lo:g} to {hi:g}')
