#!/usr/bin/env python3
"""Summarize the tight and loose exclusivity fits in the release binning."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


LABELS = {
    'LU_sin_phi': r'$F_{LU}^{\sin\phi}/F_{UU}$',
    'UL_lab_sin_phi': r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$',
    'UL_lab_sin_2phi': r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$',
    'LL_lab': r'$F_{LL,\mathrm{lab}}/F_{UU}$',
    'LL_lab_cos_phi': r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$',
}
VARIATIONS = {'nominal': (r'Nominal ($2\sigma$)', 'o', 'black', 0.),
              'tight': (r'Tight ($1\sigma$)', '^', '#0072B2', -.16),
              'loose': (r'Loose ($3\sigma$)', 's', '#D55E00', .16)}


def amplitude(row, name):
    if row['status'] != 'valid':
        raise ValueError(f'{name}: expected a valid fit, found {row["status"]}')
    i = row['names'].index(name)
    return dict(value=row['values'][i], stat=row['errors'][i], events=row['events'])


def comparison(scope, axis, number, name, nominal, tight, loose):
    shifts = {k:r['value']-nominal['value'] for k,r in [('tight',tight),('loose',loose)]}
    if not all(np.isfinite(list(r.values())).all() and r['stat'] > 0 for r in (nominal,tight,loose)):
        raise ValueError(f'{scope} {axis} bin {number}: invalid value or error')
    rms = float(np.hypot(*shifts.values())/np.sqrt(2.))
    diagnostic = {}
    for k, r in [('tight',tight),('loose',loose)]:
        scale = float(np.sqrt(abs(r['stat']**2-nominal['stat']**2)))
        shift = abs(shifts[k])
        diagnostic[k] = dict(statistical_scale=scale, value=shift/scale if scale else None,
                             passes=shift >= scale if scale or shift else None)
    return dict(scope=scope,axis=axis,bin=number,observable=name,
                nominal=nominal,tight=tight,loose=loose,shifts=shifts,
                rms=rms,systematic_over_stat=rms/nominal['stat'],barlow=diagnostic)


def collect(release, variations, provenance):
    with (release/'measurements.csv').open() as stream:
        rows = {int(r['bin']):dict(value=float(r['value']),stat=float(r['stat']),events=int(r['events']))
                for r in csv.DictReader(stream) if r['scope']=='RGB' and r['axis']=='2D'}
    tight, loose = (variations[k] for k in ('1sigma','3sigma'))
    if sorted(rows) != list(range(1,25)):
        raise ValueError('Expected all 24 RGB release bins')
    result = []
    for a,b in zip(tight['rgb_2d'],loose['rgb_2d'],strict=True):
        number = a['bin']
        if b['bin'] != number:
            raise ValueError('Varied RGB fit bins disagree')
        result.append(comparison('RGB','2D',number,'LU_sin_phi',rows.pop(number),
                                amplitude(a,'LU_sin_phi'),amplitude(b,'LU_sin_phi')))
    if rows:
        raise ValueError('Missing varied RGB fit bins')
    for axis,(members, _) in provenance['projections'].items():
        nominal = json.loads((release/f'fits_{axis}.json').read_text())
        for fit,a,b in zip(nominal,tight['projections'][axis],loose['projections'][axis],strict=True):
            number = fit['bin']
            if a['bin'] != number or b['bin'] != number or fit['fine_bins'] != members[number-1]:
                raise ValueError(f'{axis}: mismatched nominal and varied bins')
            for name in LABELS:
                result.append(comparison('RGC',axis,number,name,amplitude(fit,name),
                                         amplitude(a['RGC'],name),amplitude(b['RGC'],name)))
    return result


def plot(out, scope, records):
    columns = {'LU_sin_phi': records} if scope=='RGB' else {
        name:[r for r in records if r['observable']==name] for name in LABELS}
    fig, axes = plt.subplots(3,len(columns),figsize=(10.5 if scope=='RGB' else 14,7.0),
                             squeeze=False,sharex='col',layout='constrained')
    for col,(name,bins) in enumerate(columns.items()):
        top, middle, lower = axes[:,col]
        x = np.arange(1,len(bins)+1)
        for kind,(label, marker,color,shift) in VARIATIONS.items():
            top.errorbar(x+shift,[r[kind]['value'] for r in bins],
                         yerr=[r[kind]['stat'] for r in bins],fmt=marker,
                         color=color,ms=4,capsize=2,label=label)
        top.set_title(LABELS[name])
        top.axhline(0,color='.65',lw=.8)
        for xpos, row in zip(x,bins):
            outcomes = [b['passes'] for b in row['barlow'].values()]
            options = dict(marker='x' if None in outcomes and not any(outcomes) else 'o',
                           mfc='black' if any(outcomes) else 'white',mec='black',ms=4,ls='none')
            middle.plot(xpos,row['rms'],**options)
            lower.plot(xpos,row['systematic_over_stat'],**options)
        middle.set_ylim(bottom=0.)
        lower.axhline(1,color='.65',lw=.8,ls='--')
        lower.set_ylim(bottom=0.)
        if scope=='RGB':
            lower.set(xticks=x,xlabel=r'RGB bin (six $-t^\prime$ bins per $x_B$ interval)')
            cuts = (6.5,12.5,18.5)
        else:
            lower.set(xticks=x,xticklabels=[1,2,3,4]*2,
                      xlabel=r"$x_B$ bins  |  $-t'$ bins")
            cuts = (4.5,)
        for ax in (top,middle,lower):
            ax.set_xlim(.5,len(x)+.5)
            ax.grid(axis='y',alpha=.16)
            for boundary in cuts:
                ax.axvline(boundary,color='.8',lw=.8)
    axes[0,0].set_ylabel('Fitted ratio')
    axes[1,0].set_ylabel(r'$\delta_{\mathrm{ch}}$')
    axes[2,0].set_ylabel(r'$\delta_{\mathrm{ch}}/\sigma_{\mathrm{stat}}$')
    handles, labels = axes[0,0].get_legend_handles_labels()
    handles += [Line2D([],[],marker='o',ls='none',color='black',mfc=fill,ms=4)
                for fill in ('black','white')]
    labels += [r'Either variation: $B\geq1$', r'Both variations: $B<1$']
    fig.legend(handles,labels,loc='outside upper center',ncol=5,frameon=False,fontsize=9)
    fig.savefig(out/f'channel_selection_{scope.lower()}.png',dpi=250)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release',required=True,type=Path)
    args = parser.parse_args()
    release = args.release
    out = release/'internal/exclusivity'
    provenance = json.loads((release/'provenance.json').read_text())
    variations = json.loads((out/'exclusivity_sigma_lu.json').read_text())
    if variations['identity'] != provenance['identity']:
        raise ValueError('Nominal and varied fits use different inputs')
    records = collect(release,variations,provenance)
    (out/'channel_selection_systematics.json').write_text(json.dumps(dict(
        identity=provenance['identity'], selections={k:variations[k]['cutset_id'] for k in ('1sigma','3sigma')},
        xB_edges=provenance['xB_edges'], fine_tprime_edges=provenance['fine_tprime_edges'],
        projections=provenance['projections'], rows=records),indent=2,allow_nan=False)+'\n')
    for scope in ('RGB','RGC'):
        plot(out,scope,[r for r in records if r['scope']==scope])


if __name__ == '__main__':
    main()
