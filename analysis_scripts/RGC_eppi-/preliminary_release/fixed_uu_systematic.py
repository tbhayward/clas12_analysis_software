#!/usr/bin/env python3
"""Compare fixed unpolarized harmonics in the preliminary separation of RGB and RGC."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
from pathlib import Path

from run_final_release import BASE, NAMES, PERIODS, fit, load, slices, study_dir

import numpy as np
import uproot


MODELS = ('step1_2', 'step1_2_3')
THEORY_XB = (.2, .3, .4, .5)


def inputs(theory, groups):
    centers = {}
    for scope, periods in (('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])):
        events = [groups[p]['events'] for p in periods]
        bins = np.concatenate([e['bin'] for e in events])
        t = -np.concatenate([e['tprime'] for e in events])
        counts = np.bincount(bins,minlength=25)[1:25]
        if np.any(counts==0):
            raise ValueError(f'{scope}: missing a fine bin')
        centers[scope] = np.bincount(bins,weights=t,minlength=25)[1:25]/counts
    models = {}
    for model in MODELS:
        with (theory/f'{model}.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        values = {}
        for scope, means in centers.items():
            grid = []
            for i, xb in enumerate(THEORY_XB):
                at_xb = sorted((r for r in rows if np.isclose(float(r['xB']),xb)),
                               key=lambda r:float(r['minus_tprime']))
                t = np.array([float(r['minus_tprime']) for r in at_xb])
                points = means[i*6:(i+1)*6]
                if len(t)<2 or not np.all((points>=t[0])&(points<=t[-1])):
                    raise ValueError(f'{model} {scope} xB bin {i+1}: theory input would require extrapolation')
                grid.extend(np.column_stack([
                    np.interp(points,t,[float(r[f'A_UU_{name}']) for r in at_xb])
                    for name in ('cosphi','cos2phi')]).tolist())
            values[scope] = grid
        models[model] = values
    return models, {scope:v.tolist() for scope,v in centers.items()}


def worker(job):
    scope, axis, number, model, sample, factor, fixed = job
    varied = []
    for group in sample:
        e = group['events']
        a, b = fixed[e['bin']-1].T
        # Divide the whole cross-section factor by its spin-independent term,
        # which cancels in the conditional probability. Only the polarized
        # depolarization factors remain, each divided by the same term.
        unpolarized = 1+a*e['rv']*np.cos(e['phi'])+b*e['rb']*np.cos(2*e['phi'])
        if np.any(unpolarized<=0):
            raise ValueError(f'{scope} {axis} bin {number}: nonpositive {model} input')
        events = dict(e)
        for dep in ('rv','rb','rc','rw'):
            events[dep] = e[dep]/unpolarized
        varied.append(dict(group,events=events))
    fit_result = fit(varied,factor,fixed_uu=(0.,0.))
    return dict(scope=scope,axis=axis,bin=number,model=model,fit=fit_result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',required=True,type=Path)
    parser.add_argument('--release',required=True,type=Path)
    parser.add_argument('--theory',type=Path,
                        default=BASE.parent/'pion_theory_comparisons/inputs/photon_referenced/pim')
    parser.add_argument('--run-info',type=Path,default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers',type=int,default=8)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    provenance = json.loads((args.release/'provenance.json').read_text())
    registry = args.source/'channel_selection/selected_inputs.json'
    tree = json.loads(registry.read_text())['tree']
    groups,_,_,identity = load(registry,
                               args.run_info,args.source/'dilution_factor/joint_period_method1.json',
                               BASE/'channel_selection')
    if identity != provenance['identity']:
        raise ValueError('Study and nominal release use different fit inputs')
    for period, group in groups.items():
        with uproot.open(identity['files'][period]['path']) as root:
            arr = root[tree].arrays(['analysis_bin','runnum','evnum','tprime'],library='np')
        e = group['events']
        if any(not np.array_equal(arr[k],e[v]) for k,v in
               [('analysis_bin','bin'),('runnum','runnum'),('evnum','evnum')]):
            raise ValueError(f'{period}: selected event order differs')
        e['tprime'] = arr['tprime']
    models, means = inputs(args.theory,groups)
    bins = [('RGB','2D',b,[b],(1.,0.)) for b in range(1,25)]
    for axis,(members,_) in provenance['projections'].items():
        dilution = json.loads((args.release/f'dilution_{axis}.json').read_text())['bins']
        bins.extend(('RGC',axis,b,ids,(dilution[b-1]['df'],dilution[b-1]['stat_std']))
                    for b,ids in enumerate(members,1))
    def tasks():
        for scope,axis,b,ids,factor in bins:
            periods = PERIODS[:3] if scope=='RGB' else PERIODS[3:]
            sample = slices(groups,periods,ids)
            for model in MODELS:
                yield scope,axis,b,model,sample,factor,np.asarray(models[model][scope])
    out = study_dir(args.release,'fit_model')
    print('Validated nominal inputs. Starting fixed-input fits.',flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = []
        for row in pool.map(worker,tasks()):
            results.append(row)
            print(row['scope'],row['axis'],row['bin'],row['model'],row['fit']['status'],flush=True)
    (out/'fixed_uu_systematic_fits.json').write_text(json.dumps(dict(
        identity=identity, models=models, mean_minus_tprime=means, theory_xB=THEORY_XB,
        theory_sha256={k:sha256((args.theory/f'{k}.csv').read_bytes()).hexdigest() for k in MODELS},
        fits=results),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
