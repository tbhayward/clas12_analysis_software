from pathlib import Path
source=Path(__file__).with_name('plot_lab_comparisons.py')
exec(compile(source.read_text().split('# Seven observables')[0],str(source),'exec'))
from matplotlib.patches import Rectangle, Patch

# STIX supplies a cohesive serif text and mathematical alphabet that remains
# legible when the figures are reduced to a single PRL column.
plt.rcParams.update({
 'font.family': 'STIXGeneral',
 'mathtext.fontset': 'stix',
 'font.size': 14,
 'xtick.labelsize': 13,
 'ytick.labelsize': 13,
 'axes.unicode_minus': True,
})
# CPHI release ranges and tick spacing. Expand where needed to show every
# statistical bar, systematic box and supplied theory uncertainty band.
ranges={'u1':(-.4,.8,.2),'u2':(-.8,.6,.2),'lu1':(-.2,.3,.1),'ul1':(-.3,.3,.1),'ul2':(-.4,.1,.1),'ll0':(.2,1.0,.2),'ll1':(-.4,.8,.2)}
for ob,col,label in obs:
 lo,hi,step=ranges[ob]
 selected=[r for r in data if r['observable']==ob]
 lower=[float(r['value'])-max(float(r['stat']),float(r['syst'])) for r in selected]
 upper=[float(r['value'])+max(float(r['stat']),float(r['syst'])) for r in selected]
 lower += [float(r[col])-float(r[col+'_lo']) for r in lab]
 upper += [float(r[col])+float(r[col+'_hi']) for r in lab]
 if ob!='ll0':lo=min(lo,math.floor((min(lower)+1e-10)/step)*step)
 hi=max(hi,math.ceil((max(upper)-1e-10)/step)*step)
 assert min(lower)>=lo-1e-8 and max(upper)<=hi+1e-8, (ob,min(lower),max(upper),lo,hi)
 fig,axes=plt.subplots(2,2,figsize=(8.4,6.2),sharex=True,sharey=True,gridspec_kw={'wspace':0,'hspace':0})
 for i,ax in enumerate(axes.flat):
  curve(ax,lab,i,col,'black')
  rr=sorted([r for r in selected if int(r['x_index'])==i],key=lambda r:float(r['x']))
  for r in rr:
   x=float(r['x']);y=float(r['value']);sys=float(r['syst'])
   ax.add_patch(Rectangle((x-.025,y-sys),.05,2*sys,facecolor='0.35',edgecolor='none',alpha=.25,zorder=2))
  xx=[float(r['x']) for r in rr]; yy=[float(r['value']) for r in rr]; ee=[float(r['stat']) for r in rr]
  ax.errorbar(xx,yy,yerr=ee,fmt='o',color='black',mfc='black',ms=4,lw=.9,capsize=2,zorder=4)
  ax.axhline(0,color='0.7',lw=.7,ls='--');ax.set_xlim(0,1.25);ax.set_ylim(lo,hi);ax.set_yticks(np.round(np.arange(lo,hi+step/2,step),5));ax.set_xticks(np.arange(.2,1.21,.2));ax.tick_params(direction='in',top=True,right=True,labelbottom=i>=2,labelleft=i%2==0)
  if i==0: ax.get_yticklabels()[0].set_visible(False)
  ax.text(.035,.025,labels[i],transform=ax.transAxes,va='bottom',fontsize=13,bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=1))
 fig.supxlabel(r"$-t'$ (GeV$^2$)",y=.13,fontsize=18);fig.supylabel(label,x=.025,y=(.23+.98)/2,fontsize=18,verticalalignment="center")
 fig.legend(handles=[Line2D([0],[0],color='black',marker='o',mfc='black',ls='none',label='CLAS12 (stat.)'),Patch(facecolor='0.35',alpha=.25,label='Point-to-point syst.'),Line2D([0],[0],color='black',label='BDM')],loc='lower center',bbox_to_anchor=(.5,.015),ncol=3,frameon=False,fontsize=13)
 fig.subplots_adjust(left=.13,right=.98,bottom=.23,top=.98,wspace=0,hspace=0);fig.savefig(ROOT/f'figures/highlight_{ob}.png',dpi=250);plt.close(fig)
 print(ob,round(lo,2),round(hi,2),step)
