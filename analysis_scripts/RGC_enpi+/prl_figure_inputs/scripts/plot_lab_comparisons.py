#!/usr/bin/env python3
"""Rebuild the pi+ comparisons from supplied data and baseline-v17 predictions."""
import csv, math, os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/rgc_prl_matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
ROOT=Path(__file__).resolve().parent.parent

def read(name):
 with (ROOT/'data'/name).open() as f:
  return list(csv.DictReader(line for line in f if not line.startswith('#')))
lab=read('pip_lab_v17.csv'); photon=read('pip_photon_full_model.csv'); gk=read('gk_pip.csv')
data=[r for r in read('measurements.csv') if r['channel']=='pip']
xb=[0.2,0.3,0.4,0.5]
labels=[r'$0.10<x_B<0.25$',r'$0.25<x_B<0.35$',r'$0.35<x_B<0.45$',r'$0.45<x_B<0.60$']
colors=['#1673ae','#dc6c0b','#009a75','#b45a91']; marks=['o','s','^','D']
obs=[('u1','A_UU_cosphi',r'$F_{UU}^{\cos\phi}/F_{UU}$'),('u2','A_UU_cos2phi',r'$F_{UU}^{\cos2\phi}/F_{UU}$'),('lu1','A_LU_sinphi',r'$F_{LU}^{\sin\phi}/F_{UU}$'),('ul1','A_UL_sinphi',r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$'),('ul2','A_UL_sin2phi',r'$F_{UL,\mathrm{lab}}^{\sin2\phi}/F_{UU}$'),('ll0','A_LL',r'$F_{LL,\mathrm{lab}}/F_{UU}$'),('ll1','A_LL_cosphi',r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$')]
assert len(lab)==len(photon)==64 and len(data)==168
for a,b in zip(lab,photon):
 for key in ['xB','Q2','minus_tprime','A_LU_sinphi','A_UU_cosphi','A_UU_cos2phi','sigL_over_sigT']:
  assert abs(float(a[key])-float(b[key]))<1e-8, key
 for _,key,_ in obs:
  assert float(a[key+'_lo'])>=0 and float(a[key+'_hi'])>=0
assert all(len([r for r in data if r['observable']==o[0] and int(r['x_index'])==i])==6 for o in obs for i in range(4))
plt.rcParams.update({'font.size':10,'axes.labelsize':11,'xtick.labelsize':9,'ytick.labelsize':9,'figure.facecolor':'white','savefig.facecolor':'white'})
def curve(ax, rows, xindex, col, color, style='-', band=True):
 rr=sorted([r for r in rows if abs(float(r['xB'])-xb[xindex])<1e-7],key=lambda r:float(r['minus_tprime']))
 x=np.array([float(r['minus_tprime']) for r in rr]); y=np.array([float(r[col]) for r in rr])
 if band:
  lo=np.array([float(r[col+'_lo']) for r in rr]);hi=np.array([float(r[col+'_hi']) for r in rr])
  ax.fill_between(x,y-lo,y+hi,color=color,alpha=.17,linewidth=0)
 ax.plot(x,y,color=color,lw=1.7,ls=style)
def points(ax, ob, i, c, marker):
 rr=sorted([r for r in data if r['observable']==ob and int(r['x_index'])==i],key=lambda r:float(r['x']))
 x=np.array([float(r['x']) for r in rr]);y=np.array([float(r['value']) for r in rr]);e=np.array([math.hypot(float(r['stat']),float(r['syst'])) for r in rr])
 ax.errorbar(x,y,yerr=e,fmt=marker,color=c,mfc='white',mew=1,ms=4.5,lw=0.9,capsize=2,ls='none',zorder=4)
def axis(ax,label,small=False):
 ax.axhline(0,color='0.65',lw=.7,ls='--');ax.set_xlim(0,1.25);ax.set_xlabel(r"$-t'$ (GeV$^2$)");ax.set_ylabel(label);ax.tick_params(direction='in',top=True,right=True);ax.grid(alpha=.1)
 if small: ax.yaxis.label.set_size(10)
def watermark(fig): fig.text(.5,.5,'PRELIMINARY',ha='center',va='center',rotation=28,fontsize=68,color='red',alpha=.065,zorder=10)
# Seven observables with all x_B bins
fig,axes=plt.subplots(3,3,figsize=(13.6,10));axes=axes.flat
for j,(ob,col,label) in enumerate(obs):
 ax=axes[j];axis(ax,label,True)
 for i in range(4):curve(ax,lab,i,col,colors[i]);points(ax,ob,i,colors[i],marks[i])
ax=axes[7];ax.axis('off')
handles=[Line2D([0],[0],marker=marks[i],color=colors[i],markerfacecolor='white',lw=1.7,label=labels[i]) for i in range(4)]
handles += [Line2D([0],[0],color='black',lw=1.7,label='BDM, beam-axis target'),Line2D([0],[0],marker='o',color='black',markerfacecolor='white',ls='none',label='Data, stat. and point-to-point syst.')]
ax.legend(handles=handles,loc='center left',frameon=False,fontsize=10)
axes[8].axis('off');fig.suptitle(r'Exclusive $\pi^+$ electroproduction: lab-frame predictions',fontsize=16)
fig.tight_layout(rect=[0,0,1,.96]);watermark(fig);fig.savefig(ROOT/'figures/comparison.png',dpi=260);plt.close(fig)
# Separate xB panels, GK predictions remain photon-axis
for i in range(4):
 fig,axes=plt.subplots(3,3,figsize=(12.8,9.6));axes=axes.flat
 for j,(ob,col,label) in enumerate(obs):
  ax=axes[j];axis(ax,label,True);curve(ax,lab,i,col,'#70459d');points(ax,ob,i,'#156fa5','o')
  if ob in ['lu1','ul1','ul2','ll0','ll1']:
   gr=sorted([r for r in gk if abs(float(r['xB'])-xb[i])<1e-7],key=lambda r:float(r['minus_tprime']))
   ax.plot([float(r['minus_tprime']) for r in gr],[float(r[ob]) for r in gr],color='0.27',ls='--',lw=1.5)
 axes[7].axis('off');axes[8].axis('off')
 axes[7].legend(handles=[Line2D([0],[0],color='#70459d',lw=2,label='BDM: beam-axis target'),Line2D([0],[0],color='0.27',ls='--',lw=1.5,label='GK: photon-axis target'),Line2D([0],[0],color='#156fa5',marker='o',ls='none',markerfacecolor='white',label='Data, combined uncertainty')],loc='center left',frameon=False,fontsize=9)
 q2=float([r['Q2'] for r in lab if abs(float(r['xB'])-xb[i])<1e-7][0]);fig.suptitle(labels[i]+rf'    BDM $x_B={xb[i]:.1f}$, $Q^2={q2:.1f}\,\mathrm{{GeV}}^2$',fontsize=15)
 fig.tight_layout(rect=[0,0,1,.96]);watermark(fig);fig.savefig(ROOT/f'figures/comparison_{i+1}.png',dpi=240);plt.close(fig)
# Direct frame comparison, supplied full models at the same representative kinematics
fig,axes=plt.subplots(2,2,figsize=(10.6,7.4))
for ax,(ob,col,label) in zip(axes.flat,[obs[3],obs[4],obs[5],obs[6]]):
 axis(ax,label.replace(r',\mathrm{lab}', ''))
 for i in range(4):curve(ax,lab,i,col,colors[i],band=False);curve(ax,photon,i,col,colors[i],style='--',band=False)
axes.flat[0].legend(handles=[Line2D([0],[0],color=colors[i],label=labels[i]) for i in range(4)],frameon=False,fontsize=8,loc='best')
fig.legend(handles=[Line2D([0],[0],color='black',lw=1.7,label='Beam-axis target'),Line2D([0],[0],color='black',lw=1.7,ls='--',label='Photon-axis target')],loc='lower center',ncol=2,frameon=False)
fig.suptitle('BDM target-axis comparison at representative kinematics',fontsize=14);fig.tight_layout(rect=[0,.07,1,.95]);watermark(fig);fig.savefig(ROOT/'figures/target_axis_bdm.png',dpi=250);plt.close(fig)
print('Generated six PNGs. Lab and photon grids and spin-independent quantities agree.')
