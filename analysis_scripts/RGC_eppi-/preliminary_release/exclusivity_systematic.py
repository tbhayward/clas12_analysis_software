#!/usr/bin/env python3
"""Repeat the preliminary extraction at one and three Gaussian-equivalent widths."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from run_final_release import BASE, PERIODS, fit, replica_bin, save, slices
from determine_dilution_factor import load_inputs
from export import export_dataset
from inputs import read_rows, read_selected_group
from run_channel_selection import parallel
from selection import fingerprint, load_selected_inputs, seal


def variation(cuts, fits_root, width):
    from scipy.stats import gamma, norm

    result = json.loads(json.dumps(cuts))
    parent = result.pop('cutset_id')
    result.update(base_selection_sha256=fingerprint(), parent_cutset_id=parent,
                  exclusivity_sigma=width)
    for name, group in result['groups'].items():
        models = json.loads((fits_root/name/'fit_results.json').read_text())
        for i, row in enumerate(group['bins']):
            if not row['active']:
                continue
            for key, model in [('mass', models['mass'][i]), ('angle', models['angle_guides'][i])]:
                for side, sign in [('low', -1), ('high', 1)]:
                    nominal = model['mu'] + sign*2*model['sigma']
                    if abs(nominal-row[f'{key}_{side}']) > 1e-9:
                        raise ValueError(f'{name} bin {i+1}: mismatched {key} calibration')
                    row[f'{key}_{side}'] = model['mu'] + sign*width*model['sigma']
            model = models['momentum'][i]
            scale = model['mode']/(model['shape']-1)
            if row['momentum_low'] != 0 or abs(gamma.ppf(norm.cdf(2), model['shape'], scale=scale)
                                               - row['momentum_high']) > 1e-9:
                raise ValueError(f'{name} bin {i+1}: mismatched momentum calibration')
            row['momentum_high'] = float(gamma.ppf(norm.cdf(width), model['shape'], scale=scale))
    result['cutset_id'] = seal(result)
    return result


def main():
    from concurrent.futures import ProcessPoolExecutor
    from lu_model_checks import plot_exclusivity_comparison

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', required=True, type=Path, help='Completed nominal analysis')
    p.add_argument('--release', required=True, type=Path, help='Existing preliminary release')
    p.add_argument('--work', required=True, type=Path, help='Scratch directory for varied selected ROOT files')
    p.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    p.add_argument('--reuse-selection', action='store_true',
                   help='Reuse the saved 1 and 3 sigma selected files')
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--replicas', type=int, default=2000)
    args = p.parse_args()
    if args.workers < 1 or args.replicas < 2:
        p.error('Require positive workers and at least two replicas')

    import uproot

    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json')
    provenance = json.loads((args.release/'provenance.json').read_text())
    if provenance['identity']['cutset_id'] != registry['cutset_id']:
        raise ValueError('Release and source cuts disagree')
    identity = provenance['identity']
    if hashlib.sha256(args.run_info.read_bytes()).hexdigest() != identity['metadata_sha256']:
        raise ValueError('Release and varied fits must use the same run metadata')
    cuts = json.loads(Path(registry['cut_file']).read_text())
    projections = provenance['projections']
    nominal = json.loads((args.release/'internal/target_comparison/rgb_projected_fits.json').read_text())
    with (args.release/'measurements.csv').open() as stream:
        rows = [dict(r, bin=int(r['bin']), value=float(r['value']), stat=float(r['stat']))
                for r in csv.DictReader(stream)]
    if not args.reuse_selection:
        originals = {}
        for name, item in registry['files'].items():
            with uproot.open(item['path']) as root:
                report = json.loads(str(root['selection_manifest']))
            source = Path(report['source']['path'])
            stat = source.stat()
            if report['partial'] or (stat.st_size, stat.st_mtime_ns) != (
                    report['source']['size'], report['source']['mtime_ns']):
                raise ValueError(f'{name}: loose source no longer matches the nominal export')
            originals[name] = str(source)

    all_results = {}
    for width in (1, 3):
        work = (args.work/f'{width}sigma').resolve()
        work.mkdir(parents=True, exist_ok=True)
        cutfile = work/'nominal_cuts.json'
        payload = variation(cuts, Path(registry['cut_file']).parent/'fits', width)
        selected = work/'selected_inputs.json'
        if args.reuse_selection:
            saved_cuts = json.loads(cutfile.read_text())
            if saved_cuts['cutset_id'] != payload['cutset_id']:
                raise ValueError(f'{width} sigma selected files do not match the current calibration')
            saved_registry = json.loads(selected.read_text())
            if saved_registry['cutset_id'] != saved_cuts['cutset_id']:
                raise ValueError(f'{width} sigma selected registry has a different cut set')
        else:
            save(cutfile, payload)
            jobs = [(name, path, registry['tree'], str(cutfile), str(work), '100 MB', None)
                    for name, path in originals.items()]
            exports = parallel(export_dataset, jobs, args.workers)
            save(selected, dict(tree=registry['tree'], cut_file=cutfile.name, cutset_id=payload['cutset_id'],
                               files={r['dataset']: dict(path=r['selected_file'], selected_rows=r['selected_rows'],
                                                        unavailable_bins=r['unavailable_bins']) for r in exports}))
        varied, _, _, audit = load_inputs(selected, args.run_info)
        metadata = read_rows(args.run_info)
        groups = {name: read_selected_group(name, varied, metadata)[0] for name in PERIODS}
        results = {}
        for axis, (members, _) in projections.items():
            counts = [dict(r, selected_counts=[sum(r['selected_counts'][b-1] for b in ids)
                                               for ids in members]) for r in audit]
            jobs = [(dict(inputs=counts), i, args.replicas, 20261128) for i in range(len(members))]
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                factors = [r for r, _ in pool.map(replica_bin, jobs)]
            results[axis] = []
            for b, (ids, df) in enumerate(zip(members, factors), 1):
                entry = dict(bin=b, dilution=df)
                for scope, periods in [('RGB', PERIODS[:3]), ('RGC', PERIODS[3:])]:
                    try:
                        if scope == 'RGC' and not (df['df'] is not None and 0 < df['df'] < 1
                                                   and df['stat_std'] is not None):
                            raise ValueError('No physical varied dilution')
                        factor = (df['df'], df['stat_std']) if scope == 'RGC' else (1., 0.)
                        sample = slices(groups, periods, ids)
                    except ValueError as exc:
                        entry[scope] = dict(status='unavailable', reason=str(exc))
                    else:
                        entry[scope] = fit(sample, factor, fixed_uu=(0., 0.))
                results[axis].append(entry)
        fine = []
        for b in range(1, len(provenance['xB_edges'][:-1])*len(provenance['fine_tprime_edges'][:-1])+1):
            sample = slices(groups, PERIODS[:3], [b])
            fine.append(dict(bin=b, **fit(sample, (1., 0.), fixed_uu=(0., 0.))))
        all_results[f'{width}sigma'] = dict(cutset_id=payload['cutset_id'], projections=results, rgb_2d=fine)
        if not args.reuse_selection:
            save(work/'projected_fits.json', all_results[f'{width}sigma'])
        print(f'Completed {width} sigma projected and fine-bin fits', flush=True)

    directory = args.release/'internal/exclusivity'
    directory.mkdir(parents=True, exist_ok=True)
    save(directory/'exclusivity_sigma_lu.json', dict(identity=identity, **all_results))
    plot_exclusivity_comparison(directory/'exclusivity_sigma_lu.png', projections, nominal, rows,
                                [(r'$1\sigma$', all_results['1sigma']['projections']),
                                 (r'$3\sigma$', all_results['3sigma']['projections'])])


if __name__ == '__main__':
    main()
