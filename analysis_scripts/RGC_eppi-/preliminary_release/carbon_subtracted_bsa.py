#!/usr/bin/env python3
"""Extract an RGC beam-spin cross-check with helicity-by-helicity carbon subtraction."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from run_final_release import BASE, PERIODS, TP_GROUPS, save, study_dir
from candidate_cache import derive, save_json, select
from inputs import read_rows, read_selected_group
from kinematics import BRANCHES, TP, XB
from likelihood import NAMES, basis
from selection import load_selected_inputs

import numpy as np
from scipy.linalg import block_diag, cholesky, solve_triangular
from scipy.optimize import least_squares
import uproot


ND3 = PERIODS[3:]
CARBON = [period.removesuffix('_ND3') + '_C' for period in ND3]
CONTROL_WINDOWS = ((0., .4), (0., .3))
NPHI = 9
SPIN_STATES = ((-1, -1), (1, -1), (-1, 1), (1, 1))


def loose_source(registry, name):
    with uproot.open(registry['files'][name]['path']) as root:
        report = json.loads(str(root['selection_manifest']))
    path = Path(report['source']['path'])
    stat = path.stat()
    if (stat.st_size, stat.st_mtime_ns) != (report['source']['size'], report['source']['mtime_ns']):
        raise ValueError(f'{name}: loose file differs from the nominal selection manifest')
    return {**report['source'], 'tree': report['tree']}


def count_control(job):
    name, source, cache_path, cutset_id = job
    identity = dict(cutset_id=cutset_id, source=source, windows=[list(w) for w in CONTROL_WINDOWS])
    if cache_path.exists():
        old = json.loads(cache_path.read_text())
        if old['identity'] == identity:
            print(f'{name}: reusing sideband counts', flush=True)
            return name, old['counts']
    print(f'{name}: scanning loose sample for sideband normalization', flush=True)
    counts = np.zeros(len(CONTROL_WINDOWS), dtype=np.int64)
    with uproot.open(source['path']) as root:
        for a in root[source['tree']].iterate(BRANCHES, library='np', step_size='100 MB'):
            good, _ = select(a, name)
            mass, _, _ = derive({key: v[good] for key, v in a.items()})
            for i, (lo, hi) in enumerate(CONTROL_WINDOWS):
                counts[i] += np.count_nonzero((mass >= lo) & (mass < hi))
    save_json(cache_path, dict(identity=identity, counts=counts.tolist()))
    print(f'{name}: sideband counts {counts.tolist()}', flush=True)
    return name, counts.tolist()


def total_charge(records):
    return sum(run['q_plus'] + run['q_minus'] for run in records.values())


def normalization(counts, data, window):
    scales = []
    for nd, c in zip(ND3, CARBON):
        n, nc = counts[nd][window], counts[c][window]
        q, qc = total_charge(data[nd][1]), total_charge(data[c][1])
        if min(n, nc, q, qc) <= 0:
            raise ValueError(f'{nd}: empty or unexposed control region')
        alpha = (n/q)/(nc/qc)
        scales.append(dict(sample=nd, nd3_count=n, carbon_count=nc, nd3_charge=q, carbon_charge=qc,
                           alpha=alpha, stat=alpha*np.sqrt(1/n + 1/nc)))
    return scales


def phase_cells(events, members):
    eligible = np.isin(events['bin'], members)
    cells = (np.mod(events['phi'], 2*np.pi)*NPHI/(2*np.pi)).astype(int)
    return [eligible & (cells == j) for j in range(NPHI)]


def projected_rates(data, members, alphas):
    """Return signed rates and their covariance for each period and phi cell."""
    rates, designs, cells, covariance = [], [], [], []
    audit = []
    for nd, c, scale in zip(ND3, CARBON, alphas):
        ammonia, states = data[nd]
        carbon, c_states = data[c]
        exposures = []
        moments = []
        for h, s in SPIN_STATES:
            runs = [r for r in states.values() if s*r['pt'] > 0]
            q = np.array([r['q_plus' if h == 1 else 'q_minus'] for r in runs], dtype=float)
            if q.sum() <= 0:
                raise ValueError(f'{nd}: missing exposure for helicity {h}, target sign {s}')
            q /= q.sum()
            exposures.append(sum(r['q_plus' if h == 1 else 'q_minus'] for r in runs))
            moments.append(q @ np.array([[h*r['pb'], r['pt'], h*r['pb']*r['pt']] for r in runs]))
        exposures = np.asarray(exposures)
        c_exposures = np.array([sum(r['q_plus' if h == 1 else 'q_minus'] for r in c_states.values())
                                for h in (-1, 1)])
        if np.any(c_exposures <= 0):
            raise ValueError(f'{c}: missing carbon helicity exposure')
        # Each carbon helicity rate enters both ND3 target-spin states.
        carbon_helicity = np.array([0, 1, 0, 1])
        period_cov = []
        carbon_rates = []
        for j, (keep, c_keep) in enumerate(zip(phase_cells(ammonia, members), phase_cells(carbon, members))):
            if not keep.any():
                continue
            n = np.array([np.count_nonzero(keep & (ammonia['h'] == h) & (ammonia['pt']*s > 0))
                          for h, s in SPIN_STATES])
            nc = np.array([np.count_nonzero(c_keep & (carbon['h'] == h)) for h in (-1, 1)])
            rate_c = (nc/c_exposures)[carbon_helicity]
            rate = n/exposures - scale['alpha']*rate_c
            # One-count floor defines finite GLS weights in empty cells.
            v_c = (np.maximum(nc, 1)/c_exposures**2)[carbon_helicity]
            period_cov.append(np.diag(np.maximum(n, 1)/exposures**2)
                              + scale['alpha']**2*v_c[:, None]
                              *(carbon_helicity[:, None] == carbon_helicity[None, :]))
            carbon_rates.extend(rate_c)
            args = [ammonia[key][keep] for key in ('phi', 'rb', 'rc', 'rv', 'rw')]
            designs.extend(np.mean(basis(*args, *spin)[:, 2:], axis=0) for spin in moments)
            cells.extend([len(rates)]*len(SPIN_STATES))
            rates.append(rate)
            audit.append(dict(sample=nd, phi_bin=j+1, nd3_counts=n.tolist(), nd3_charge=exposures.tolist(),
                              carbon_counts=nc.tolist(), carbon_charge=c_exposures.tolist(), rate=rate.tolist()))
        if period_cov:
            covariance.append(block_diag(*period_cov)
                              + scale['stat']**2*np.outer(carbon_rates, carbon_rates))
    if not rates:
        return None
    return np.concatenate(rates), np.asarray(designs), np.asarray(cells), block_diag(*covariance), audit


def fit_projection(data, members, alphas):
    projected = projected_rates(data, members, alphas)
    if projected is None:
        return dict(status='empty')
    rates, design, cells, covariance, audit = projected
    cell_matrix = np.eye(cells.max()+1)[cells]
    normalizations = np.array([np.mean(rates[cells == i]) for i in range(cells.max()+1)])
    ndf = len(rates) - len(normalizations) - design.shape[1]
    if ndf <= 0 or np.sum(rates) <= 0:
        return dict(status='insufficient positive signal', spin_rates=audit)
    error = cholesky(covariance, lower=True)

    def residual(p):
        prediction = p[5:][cells]*(1 + design @ p[:5])
        return solve_triangular(error, prediction - rates, lower=True)

    def jacobian(p):
        derivative = np.column_stack((design*p[5:][cells, None],
                                      cell_matrix*(1 + design @ p[:5])[:, None]))
        return solve_triangular(error, derivative, lower=True)

    fit = least_squares(residual, np.r_[np.zeros(5), normalizations], jac=jacobian, x_scale='jac')
    if not fit.success or np.linalg.matrix_rank(fit.jac) < fit.jac.shape[1]:
        return dict(status='fit unavailable', spin_rates=audit)
    cov = np.linalg.inv(fit.jac.T @ fit.jac)
    return dict(status='valid', value=float(fit.x[0]), stat=float(np.sqrt(cov[0, 0])),
                coefficients=dict(zip(NAMES[2:], fit.x[:5].tolist())),
                chi2=float(fit.fun @ fit.fun), ndf=ndf,
                nonpositive_normalizations=int(np.count_nonzero(fit.x[5:] <= 0)),
                nonpositive_subtracted_rates=int(np.count_nonzero(rates <= 0)),
                spin_rates=audit)


def render(out, projections):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharey=True, layout='constrained')
    for ax, (key, payload) in zip(axes, projections.items()):
        edges = np.array(payload['edges'])
        centers = (edges[:-1] + edges[1:])/2
        for label, marker, shift, series in (
            ('ND₃', 'o', -.12, 'unsubtracted'),
            ('Carbon subtracted', 's', 0., 'subtracted'),
            ('Carbon subtracted, narrower control region', '^', .12, 'narrow_control'),
        ):
            good = [i for i, result in enumerate(payload[series]) if result['status'] == 'valid']
            if good:
                x = centers[good] + shift*np.diff(edges)[good]
                fits = [payload[series][i] for i in good]
                ax.errorbar(x, [r['value'] for r in fits], yerr=[r['stat'] for r in fits],
                            fmt=marker, capsize=3, label=label)
        ax.axhline(0, color='.65', linewidth=1)
        ax.set(xlim=(edges[0], edges[-1]), ylim=(-.4, .4),
               xlabel=r'$x_B$' if key == 'xB' else r"$-t'$ (GeV$^2$)")
    axes[0].set_ylabel(r'$F_{LU}^{\sin\phi}/F_{UU}$')
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc='outside upper center', ncol=3, frameon=False, fontsize=9)
    fig.savefig(out/'carbon_subtracted_bsa.png', dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--run-info', type=Path, default=BASE/'imports/clas12_run_info_ND3_source.csv')
    parser.add_argument('--workers', type=int, default=3, help='Parallel loose-file scans')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Require at least one worker')
    registry = load_selected_inputs(args.source/'channel_selection/selected_inputs.json')
    out = study_dir(args.output, 'carbon')
    metadata = read_rows(args.run_info)
    data = {}
    jobs = []
    for name in [*ND3, *CARBON]:
        group, records = read_selected_group(name, registry, metadata, unpolarized=name in CARBON)
        data[name] = (group['events'], records)
        jobs.append((name, loose_source(registry, name), out/f'{name}_bsa_sideband_counts.json',
                     registry['cutset_id']))
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        counts = dict(pool.map(count_control, jobs))
    nominal, narrow = (normalization(counts, data, i) for i in range(len(CONTROL_WINDOWS)))
    unsubtracted = [dict(alpha=0., stat=0.) for name in ND3]
    x_members = [list(range(i*6+1, i*6+7)) for i in range(4)]
    t_members = [[i*6+j+1 for i in range(4) for j in group] for group in TP_GROUPS]
    projections = {}
    for axis, edges, members in (
        ('xB', XB.tolist(), x_members),
        ('minus_tprime', TP[[group[0] for group in TP_GROUPS] + [len(TP)-1]].tolist(), t_members),
    ):
        projections[axis] = dict(edges=edges, fine_bins=members, **{
            label: [fit_projection(data, ids, scales) for ids in members]
            for label, scales in [('unsubtracted', unsubtracted), ('subtracted', nominal),
                                  ('narrow_control', narrow)]
        })
    save(out/'carbon_subtracted_bsa.json', dict(cutset_id=registry['cutset_id'],
         control_windows=CONTROL_WINDOWS, alphas=dict(subtracted=nominal, narrow_control=narrow),
         spin_states=SPIN_STATES, phi_edges=np.linspace(0, 2*np.pi, NPHI+1).tolist(),
         method='Charge-normalized selected counts with independent period and phi normalizations; '
                'five polarized basis terms, pooled ND3 depolarization and trigonometric moments in each cell; '
                'Poisson combination-count covariance with shared carbon and sideband normalization.',
         projections=projections))
    render(out, projections)
    print(f'Saved results in {out}')


if __name__ == '__main__':
    main()
