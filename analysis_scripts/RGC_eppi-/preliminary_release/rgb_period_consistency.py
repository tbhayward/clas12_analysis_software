#!/usr/bin/env python3
"""Compare the three RGB periods in the 24 beam-spin release bins."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2


PERIODS = {
    'RGB_spring2019_D2': 'RGB Sp19',
    'RGB_fall2019_D2': 'RGB Fa19',
    'RGB_spring2020_D2': 'RGB Sp20',
}
OBSERVABLE = 'LU_sin_phi'
FIXED = {'UU_cos_phi': 0., 'UU_cos_2phi': 0.}


def read_fits(fit_directory, provenance):
    audit = json.loads((fit_directory/'input_audit.json').read_text())
    identity = provenance['identity']
    fit_identity = audit['identity']
    if fit_identity['cutset_id'] != identity['cutset_id']:
        raise ValueError('RGB period fits and release use different event selections')
    for period in PERIODS:
        if fit_identity['files'][period] != identity['files'][period]:
            raise ValueError(f'{period}: RGB period fit uses a different selected file')
        for key in ('source_run_numbers', 'charge', 'bin_counts'):
            if audit['datasets'][period][key] != provenance['samples'][period][key]:
                raise ValueError(f'{period}: RGB period fit uses different {key}')
    x_edges = provenance['xB_edges']
    t_edges = provenance['fine_tprime_edges']
    bins = []
    for number in range(1, (len(x_edges)-1)*(len(t_edges)-1)+1):
        fits = {}
        for period in PERIODS:
            result = json.loads((fit_directory/'fits'/f'{period}_bin{number:02d}.json').read_text())
            expected_events = provenance['samples'][period]['bin_counts'][number-1]
            if (result['bin'] != number or result['scope'] != period
                    or result['events'] != expected_events or result['status'] != 'valid'
                    or result['fixed_parameters'] != FIXED or result['free_parameters'] != [OBSERVABLE]):
                raise ValueError(f'{period}, bin {number}: incompatible nominal fit')
            index = result['names'].index(OBSERVABLE)
            value, stat = result['values'][index], result['errors'][index]
            if stat <= 0 or not np.isfinite([value, stat]).all():
                raise ValueError(f'{period}, bin {number}: invalid fit value or error')
            fits[period] = dict(value=value, stat=stat, events=expected_events)
        values = np.array([r['value'] for r in fits.values()])
        errors = np.array([r['stat'] for r in fits.values()])
        mean = np.average(values, weights=errors**-2)
        statistic = np.sum(((values-mean)/errors)**2)
        bins.append(dict(bin=number, fits=fits, chi2=float(statistic), ndf=len(fits)-1))
    return dict(cutset_id=identity['cutset_id'], selected_rgb_files={p:identity['files'][p] for p in PERIODS},
                xB_edges=x_edges, minus_tprime_edges=t_edges, bins=bins)


def compatibility(bins):
    statistic = sum(r['chi2'] for r in bins)
    ndf = sum(r['ndf'] for r in bins)
    return dict(chi2=statistic, ndf=ndf, p_value=float(chi2.sf(statistic,ndf)))


def plot(output, results):
    x_edges = results['xB_edges']
    t_edges = results['minus_tprime_edges']
    centers = (np.array(t_edges[1:])+t_edges[:-1])/2
    fig, axes = plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True,layout='constrained')
    fits = [r for b in results['bins'] for r in b['fits'].values()]
    extent = max(.2, max(abs(r['value'])+r['stat'] for r in fits)*1.08)
    for i, ax in enumerate(axes.flat):
        bins = results['bins'][i*len(centers):(i+1)*len(centers)]
        test = compatibility(bins)
        ax.axhline(0,color='.65',lw=1)
        for j, (period,label) in enumerate(PERIODS.items()):
            points = [b['fits'][period] for b in bins]
            ax.errorbar(centers+(j-1)*.015,[r['value'] for r in points],
                        yerr=[r['stat'] for r in points],fmt=('o','s','^')[j],
                        color=('tab:blue','tab:orange','tab:green')[j],capsize=3,label=label)
        title = '$'+rf'{x_edges[i]:.2f}\leq x_B < {x_edges[i+1]:.2f}$'
        statistic = rf"$\chi^2/\mathrm{{ndf}}={test['chi2']:.1f}/{test['ndf']}$, $p={test['p_value']:.2f}$"
        ax.set(title=title+'\n'+statistic, xlim=(t_edges[0],t_edges[-1]),ylim=(-extent,extent))
    axes.flat[0].legend(ncol=3,loc='upper left',frameon=False,fontsize=9)
    fig.supxlabel(r"$-t'$ (GeV$^2$)")
    fig.supylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    fig.savefig(output/'rgb_period_lu_2d.png',dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release',required=True,type=Path,
                        help='Completed preliminary release with provenance.json')
    parser.add_argument('--fit-directory',type=Path,
                        help='Saved fine-bin asymmetry_extraction directory. Omit to redraw the saved result.')
    args = parser.parse_args()
    out = args.release/'internal/period_consistency'
    results_path = out/'rgb_period_lu_2d.json'
    if args.fit_directory:
        provenance = json.loads((args.release/'provenance.json').read_text())
        results = read_fits(args.fit_directory,provenance)
        results['compatibility'] = compatibility(results['bins'])
        out.mkdir(parents=True,exist_ok=True)
        results_path.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    else:
        results = json.loads(results_path.read_text())
    plot(out,results)
    print(results['compatibility'])


if __name__ == '__main__':
    main()
