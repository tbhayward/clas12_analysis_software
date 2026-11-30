"""Reproduce the ND3 polarization scale audit, appendix, and comparison figure."""

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'asymmetry_extraction'))
from inputs import PERIODS, read_rows, states_for


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release', type=Path, required=True, help='Release directory containing provenance.json')
    parser.add_argument('--note', type=Path, required=True, help='Local analysis note directory')
    parser.add_argument('--run-info', type=Path, default=BASE / 'imports/clas12_run_info_ND3_source.csv')
    args = parser.parse_args()
    csv_path = args.run_info
    note = args.note
    roster = json.loads((args.release / 'provenance.json').read_text())
    data = read_rows(csv_path)
    periods={'summer2022':'Su22','fall2022':'Fa22','spring2023':'Sp23'}
    beams={'Su22':(.8384,.0086,.0216),'Fa22':(.8372,.0045,.0291),'Sp23':(.804,.0061,.047)}
    calibration={'Su22':{.239:(.20,.03),.167:(.14,.04)},
                 'Fa22':{.275:(.23,.02),.299:(.25,.02)},
                 'Sp23':{.324:(.26,.03),.174:(.14,.03)}}
    sample_labels=['RGB Sp19','RGB Fa19','RGB Sp20','RGC Su22','RGC Fa22','RGC Sp23']
    rosters={}
    appendix=[]
    for sample, label in zip(PERIODS, sample_labels, strict=True):
        sample_inputs = roster['samples'][sample]
        _, records = states_for(sample, sample_inputs['source_run_numbers'], data)
        for run, record in records.items():
            qp = record['q_plus']
            qm = record['q_minus']
            pt = record['pt']
            e = es = 0.
            if sample.startswith('RGC'):
                p = periods[sample.split('_')[1]]
                rosters[run] = p
                b = record['pb']
                mag,prod_stat=calibration[p][abs(pt)]
                e=math.copysign(mag,pt); es=prod_stat/b
                assert abs(e-pt*b)<.0006
            appendix.append((label,run,qp,qm,e,pt,es))
        rows=[x for x in appendix if x[0]==label]
        assert math.isclose(sum(x[2]+x[3] for x in rows),sample_inputs['charge'],rel_tol=1e-10)
    if any(run >= 17769 for run, period in rosters.items() if period == 'Sp23'):
        raise ValueError('Spring 2023 roster contains outbending runs')
    with open(note / 'calculations/polarization_run_comparison.csv') as f:
        dis={int(r['run']):r for r in csv.DictReader(f)}
    groups=defaultdict(list)
    opposite_sign=[]
    coverage={}
    for run,p in rosters.items():
        _,qp,qm,pt,_=data[run]
        q=qp+qm
        if run not in dis:
            status='no DIS result'
        else:
            d=dis[run]
            assert p==d['period']
            m,err=float(d['DIS_PbPt']),float(d['DIS_error'])
            status = 'used'
            groups[p,math.copysign(1,pt),abs(pt)].append((run,q,m,err))
            if m*pt < 0:
                opposite_sign.append((p,run,pt,m,err))
        coverage[run]=status
    summary=[]
    for (p,sign,pt),rows in sorted(groups.items(),key=lambda a:(list(periods.values()).index(a[0][0]),-a[0][1],a[0][2])):
        b,bstat,bsys=beams[p]
        mag,sigma=calibration[p][pt]
        q=sum(q for _,q,_,_ in rows); e=sign*mag
        d=sum(q*m for _,q,m,_ in rows)/q
        dstat=math.sqrt(sum((q*err)**2 for _,q,m,err in rows))/q
        shift=d-e
        prod=math.hypot(sigma,shift)/mag
        pt_rel=math.hypot(prod,math.hypot(bstat,bsys)/b)
        summary.append(dict(period=p,elastic=e,elastic_stat=sigma,dis=d,dis_stat=dstat,
            difference=shift,product_scale=prod,target_scale=pt_rel,charge=q,
            rows=[dict(run=r,charge=qr,dis=m,dis_stat=er) for r,qr,m,er in rows]))
    def combine(rows):
        return {k:math.sqrt(sum(r['charge']*r[k]**2 for r in rows)/sum(r['charge'] for r in rows)) for k in ('product_scale','target_scale')}
    all_scales=combine(summary)
    by_period={p:combine([r for r in summary if r['period']==p]) for p in beams}
    vision=next(r for r in summary if r['period']=='Sp23' and r['elastic']<0)
    variance_fraction=vision['charge']*vision['target_scale']**2/sum(r['charge']*r['target_scale']**2 for r in summary)
    report = dict(
        metadata_sha256=sha256(csv_path.read_bytes()).hexdigest(), source_roster_metadata_sha256=roster['identity']['metadata_sha256'], groups=summary, by_period=by_period, combined=all_scales,
        unmatched_counts={p:sum(rosters[r]==p and s=='no DIS result' for r,s in coverage.items()) for p in beams},
        included_opposite_sign=opposite_sign, spring_negative_variance_fraction=variance_fraction)
    Path(note / 'calculations/nd3_polarization_recheck.json').write_text(json.dumps(report, indent=2)+'\n')
    with open(note / 'sections/polarization_appendix.tex','w') as f:
        f.write(r'''\section{Run-by-run charges and target polarization}\label{app:polarization_runs}
The tables list all runs in the likelihood normalization, including runs with zero selected combinations. The charges are the accepted helicity charges in nC. RGB uses half the accepted total charge for each helicity and $P_t=0$. For RGC, $P_t$ is the value supplied to the likelihood and $P_bP_t$ is its assigned elastic calibration rounded to the precision of Table~\ref{tab:pt_by_period}. The statistical uncertainty is the elastic product uncertainty divided by $P_b$. The beam and elastic--DIS scale uncertainties are given separately in Sec.~\ref{sec::polarization}.

\begingroup\small
''')
        for label in sample_labels:
            f.write(r'''\begin{longtable}{rrrrrr}
\caption{Charge and target-polarization inputs for '''+label+r'''.}\\
\toprule
Run & $Q^+$ (nC) & $Q^-$ (nC) & $P_bP_t$ & $P_t$ & $\sigma_{P_t,\mathrm{stat}}$ \\
\midrule\endfirsthead
\toprule
Run & $Q^+$ (nC) & $Q^-$ (nC) & $P_bP_t$ & $P_t$ & $\sigma_{P_t,\mathrm{stat}}$ \\
\midrule\endhead
\bottomrule\endlastfoot
''')
            for l,run,qp,qm,e,pt,es in appendix:
                if l==label:
                    f.write(f'{run} & {qp:.1f} & {qm:.1f} & {e:.2f} & {pt:.3f} & {es:.3f} '+r'\\'+'\n')
            f.write(r'\end{longtable}'+'\n')
        f.write(r'\endgroup'+'\n')

    opposite_runs={r[1] for r in report['included_opposite_sign']}
    fig, axes=plt.subplots(3,1,figsize=(9.2,7.2),sharey=True,layout='constrained')
    for ax,p in zip(axes,('Su22','Fa22','Sp23')):
        ax.axhline(0, color='.7', lw=1)
        for sign, color in ((1,'#1f77b4'),(-1,'#c44e52')):
            rows=[(r,g['elastic']) for g in report['groups'] if g['period']==p and sign*g['elastic']>0 for r in g['rows']]
            ax.plot([r['run'] for r,_ in rows], [v for _,v in rows], linestyle='none',
                    marker='_', markersize=6, mew=1.5, color='black', label='Assigned elastic' if sign==1 else None)
            same_sign=[r for r,_ in rows if r['run'] not in opposite_runs]
            ax.errorbar([r['run'] for r in same_sign], [r['dis'] for r in same_sign],
                        yerr=[r['dis_stat'] for r in same_sign], fmt='o', ms=3, lw=.8,
                        color=color, capsize=1.1, label='DIS, positive target' if sign==1 else 'DIS, negative target')
        for period,run,_,value,error in report['included_opposite_sign']:
            if period==p:
                ax.errorbar(run,value,yerr=error,fmt='x',color='.45',ms=5,
                            label='DIS sign disagreement' if p=='Su22' else None)
        ax.set_title(p,loc='left',fontsize=11)
        ax.set_ylabel(r'$P_bP_t$')
        ax.ticklabel_format(axis='x', style='plain',useOffset=False)
    axes[-1].set_xlabel('Run number')
    axes[0].legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.12),frameon=False,fontsize=9)
    fig.savefig(note / 'figures/asymmetry_extraction/polarizations/nd3_dis_elastic_comparison.png',dpi=220)


if __name__ == '__main__':
    main()
