#!/usr/bin/env python3
"""Calculate the RGC pion-minus dilution factors from selected ROOT files.

The separate-period Method 1 results are cross-checks. The asymmetry fit uses
the common dilution fitted jointly to the three periods in each analysis bin.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy

from channel_selection import TP, XB, load_selected_inputs

HERE = Path(__file__).resolve().parent
PERIODS = ("summer2022", "fall2022", "spring2023")
LABELS = ("Su22", "Fa22", "Sp23")
TARGETS = ("ND3", "C", "CH2", "He", "ET", "CD2")
NUM_BINS = (len(XB) - 1) * (len(TP) - 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected-inputs", type=Path,
                        default=HERE / "output/channel_selection/selected_inputs.json")
    parser.add_argument("--run-info", type=Path, default=HERE / "imports/run_info.csv")
    parser.add_argument("--output", type=Path, default=HERE / "output/dilution_factor")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    # The ROOT registry also gives access to each file's original run coverage.
    registry, counts, charges, audit = load_inputs(args.selected_inputs, args.run_info)
    args.output.mkdir(parents=True, exist_ok=True)

    period_results = calculate_period_dilution(args, registry, counts, charges, audit)
    combined = fit_shared_dilution(period_results, args.output, args.workers)
    plot_dilution(args.output, period_results, combined)
    print(f"Dilution for the asymmetry fit: {args.output / 'joint_period_method1.json'}")


# Load the selected yields and their normalization charges.

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_charges(path):
    """Only correct ND3/control sections. Charge uses helicity +/- columns."""
    periods = dict(zip(LABELS, PERIODS))
    result = {}
    # Comment lines mark the period and target for the run rows that follow.
    key = None
    for number, raw in enumerate(Path(path).read_text().splitlines(), 1):
        line = raw.strip()
        if line.startswith('#'):
            m = re.fullmatch(r'#\s*RGC (Su22|Fa22|Sp23) (?:Inb )?(ND3|C|CH2|CD2|He|ET)(?: Runs)?', line)
            key = (periods[m[1]], m[2]) if m else None
        elif key and line:
            row = next(csv.reader([line]))
            run = int(row[0])
            # Sum the accepted charges for the two beam helicities.
            charge = float(row[2]) + float(row[3])
            if not np.isfinite(charge) or charge < 0:
                raise ValueError(f'Invalid charge at line {number}')
            values = result.setdefault(key, {})
            if run in values:
                raise ValueError(f'Duplicate run {run} in {key}')
            values[run] = charge
    return result


def load_inputs(path, charge_path):
    # Read the selection index and verify that its ROOT files belong to the same cut set.
    registry = load_selected_inputs(path)
    import uproot
    # The table is keyed by run period and target, then by the run number.
    charge_table = load_charges(charge_path)
    counts = {}
    charges = {}
    audit = []
    for period in PERIODS:
        counts[period], charges[period] = {}, {}
        for target in TARGETS:
            # Only Spring 2023 has a measured CD2 control in this campaign.
            if target == 'CD2' and period != 'spring2023':
                continue
            name = f'RGC_{period}_{target}'
            item = registry['files'][name]
            if item.get('unavailable_bins'):
                raise ValueError(f'{name}: unavailable nominal cuts')
            with uproot.open(item['path']) as root:
                # The exporter saved a small JSON report inside each selected ROOT file.
                manifest = json.loads(str(root['selection_manifest']))
                if manifest['partial'] or manifest['read_rows'] != manifest['source_entries']:
                    raise ValueError(f'{name}: incomplete source scan')
                # Read three branches: the bin, the run and the coordinate used for plotting.
                arrays = root[registry['tree']].arrays(['analysis_bin', 'runnum', 'tprime'], library='np')
            # These bin numbers start at one, leaving index zero unused in bincount.
            bins = arrays['analysis_bin']
            if np.any((bins < 1) | (bins > 24)):
                raise ValueError(f'{name}: invalid analysis bins')
            # Count entries by bin number and discard the unused zero slot.
            observed = np.bincount(bins, minlength=25)[1:25]
            if not np.array_equal(observed, np.asarray(manifest['counts'])[:, 1]):
                raise ValueError(f'{name}: selected counts differ from export manifest')
            # All runs present BEFORE exclusivity, including runs with zero selected rows.
            # Use the source run list in the manifest, even if some runs lost all candidates to the cuts.
            runs = sorted(int(r) for r in manifest['runs'])
            if not set(map(int, arrays['runnum'])).issubset(runs):
                raise ValueError(f'{name}: selected run missing from source coverage')
            table = charge_table[(period, target)]
            # Every run from the source must have a charge entry in the matching target section.
            missing = sorted(set(runs)-table.keys())
            if missing:
                raise ValueError(f'{name}: missing charge for source runs {missing}')
            if any(table[r] <= 0 for r in runs):
                raise ValueError(f'{name}: source contains runs with zero good charge')
            # Normalize with charge from every source run, even when its selected count is zero.
            total = sum(table[r] for r in runs)
            if total <= 0:
                raise ValueError(f'{name}: no normalization charge')
            # Use the actual selected mean -t' for plots. Save the sums too, so
            # the combined ND3 mean can be weighted by the selected counts.
            tprime_sums = np.bincount(bins, weights=-arrays["tprime"], minlength=25)[1:25]
            counts[period][target] = observed
            charges[period][target] = total
            audit.append(dict(dataset=name, charge=total, runs=runs,
                              run_charges={str(r): table[r] for r in runs},
                              selected_counts=observed.tolist(), selected_rows=int(observed.sum()),
                              selected_path=item['path'], source_entries=manifest['source_entries'],
                              minus_tprime_sums=tprime_sums.tolist(),
                              excluded_csv_runs=sorted(set(table)-set(runs))))
            print(f'{LABELS[PERIODS.index(period)]} {target}: {observed.sum():,} combinations, {len(runs)} source runs, charge {total:,.3f}', flush=True)
    return registry, counts, charges, audit


# Calculate Method 1 separately in each period for inspection.

def calculate_period_dilution(args, registry, counts, charges, audit):
    """Write the direct Method 1 values, statistical checks and target inputs."""
    replicas = 20_000
    seed = 20261124
    rates = rates_from_counts(counts, charges)
    ratio, nominal = evaluate(rates)
    ratio_draws, draws = resample(counts, charges, replicas, seed)
    # CSV rows are for inspection. The JSON keeps flags and notes as separate lists.
    rows, details = [], []
    for period, label in zip(PERIODS, LABELS):
        for b in range(24):
            summaries = {key: describe(nominal[period][key][b], draws[period][key][:, b])
                         for key in ['dilution', 'packing_fraction']}
            flags, notes = [], []
            for target, n in counts[period].items():
                if n[b] < 10:
                    notes.append(f'low_count_{target}')
            if period != 'spring2023' and counts['spring2023']['CH2'][b] < 10:
                flags.append('weak_transfer_CH2')
            for key, s in summaries.items():
                if s['value'] is None:
                    flags.append(key+'_undefined')
                elif not 0 < s['value'] < 1:
                    flags.append(key+'_outside_0_1')
                if s['finite_fraction'] < .99:
                    flags.append(key+'_unstable_replicas')
            # Sign changes make the Method 1 ratio unstable even if many draws are finite.
            denominator = draws[period]['denominator'][:, b]
            nominal_den = nominal[period]['denominator'][b]
            crossing = float(np.mean(denominator*nominal_den <= 0))
            if crossing > .01:
                flags.append('denominator_sign_unstable')
            row = dict(period=label, bin=b+1, xB_low=XB[b//6], xB_high=XB[b//6+1],
                       minus_tprime_low=TP[b%6], minus_tprime_high=TP[b%6+1])
            for key, s in summaries.items():
                row.update({key:s['value'], key+'_stat':s['stat_std'], key+'_q16':s['stat_q16'],
                            key+'_q84':s['stat_q84'], key+'_finite_fraction':s['finite_fraction']})
            row.update(denominator_crossing_fraction=crossing, ready_for_asymmetry=not bool(flags), flags='|'.join(flags), notes='|'.join(notes))
            rows.append(row)
            details.append(dict(period=period, bin=b+1, **summaries, flags=flags, notes=notes, ready_for_asymmetry=not bool(flags),
                                denominator_crossing_fraction=crossing))
    packing_summary = []
    # Replay the same seeded draws once for the integrated packing cross-check.
    rng = np.random.default_rng(seed)
    sampled_rates = {p: {t: rng.poisson(n, (replicas, 24))/charges[p][t]
                         for t,n in counts[p].items()} for p in PERIODS}
    for period, label in zip(PERIODS, LABELS):
        # Add the charge-normalized rates over bins within one period and target.
        integrated = {t: n.sum() for t, n in rates[period].items()}
        # Sum after each bin's transfer, rather than using a ratio of total yields.
        integrated['CD2'] = nominal[period]['effective_cd2_rate'].sum()
        # The integrated cell packing fraction is a cross-check, separate from the nominal dilution.
        central = method1(integrated)['packing_fraction']
        integrated_draw = {t: n.sum(axis=1) for t,n in sampled_rates[period].items()}
        integrated_draw['CD2'] = draws[period]['effective_cd2_rate'].sum(axis=1)
        sampled = method1(integrated_draw)['packing_fraction']
        packing_summary.append(dict(period=label, **describe(central, sampled)))
    transfer = [dict(bin=b+1, **describe(ratio[b], ratio_draws[:, b])) for b in range(24)]
    # Identical replicas are used in both period/bin covariance and transfer uncertainties.
    matrices = {key: np.concatenate([draws[p][key] for p in PERIODS], axis=1)
                for key in ['dilution', 'packing_fraction']}
    # Columns are period first, then bin. Use the same complete draws for every
    # matrix element to keep the correlations from the shared Sp23 transfer.
    covariance = {}
    valid_counts = {}
    for key, matrix in matrices.items():
        valid = np.all(np.isfinite(matrix), axis=1)
        valid_counts[key] = int(valid.sum())
        covariance[key] = np.cov(matrix[valid], rowvar=False) if valid.sum() > 1 else np.full((72, 72), np.nan)
    out = args.output
    write_csv(out/'method1.csv', rows)
    write_csv(out/'cd2_ch2_transfer.csv', transfer)
    write_csv(out/'packing_fraction_integrated.csv', packing_summary)
    payload = dict(schema='eppi_minus_dilution_method1_v1', source=SOURCE,
                   coefficients=COEFFICIENTS, cutset_id=registry['cutset_id'],
                   selected_inputs=str(args.selected_inputs.resolve()), run_info=str(args.run_info.resolve()),
                   run_info_sha256=digest(args.run_info), seed=seed, replicas=replicas,
                   normalization='Q+ + Q- summed over original pre-exclusivity ROOT run coverage',
                   transfer_prescription='Sp23 charge-normalized CD2/CH2 ratio separately in each bin',
                   packing='5.86/5 times bath packing fraction, Eq. 10. Cross-check only.',
                   uncertainty='Independent Poisson combination counts. Shared Sp23 replicas in all periods. Statistical only.',
                   covariance_order=[f'{p}:bin{b+1}' for p in PERIODS for b in range(24)],
                   covariance_complete_replicas=valid_counts, inputs=audit,
                   bins=details, transfer=transfer, packing_fraction_integrated=packing_summary)
    (out/'method1.json').write_text(json.dumps(clean(payload), indent=2, allow_nan=False)+'\n')
    np.savez_compressed(out/'statistical_covariance.npz', **covariance)
    flagged = sum(bool(row["flags"]) for row in rows)
    print(f"Separate-period Method 1: {flagged} flagged estimates out of {len(rows)}")
    return payload


# Fit one common dilution while allowing different rates in the three periods.

def fit_bin(inputs,b,fixed=None,start=None):
    # Fifteen target/period pairs plus the measured Sp23 CD2 sample.
    keys=[(p,t) for p in PERIODS for t in ['ND3','C','CH2','He','ET']]+[('spring2023','CD2')]
    # Turn the per-dataset reports into a lookup from (period, target) to count and charge.
    table={(i['dataset'].split('_')[1],i['dataset'].split('_')[2]):i for i in inputs}
    # Select one bin from each measured target and period.
    n=np.array([table[k]['selected_counts'][b] for k in keys],float)
    # The charge for a target and period is the same in all bins.
    q=np.array([table[k]['charge'] for k in keys])
    # Rescale the constraints to keep the optimizer away from tiny rate products.
    scale=max(np.max((n+.5)/q),1e-10)**2
    # The first 16 parameters are log expected counts. The last is the common DF.
    # Equate each period's material-balance expression to this same fitted DF.
    def constraint(z):
        # Exponentiating gives positive fitted means. Dividing by charge gives the fitted rates.
        r={k:v for k,v in zip(keys,np.exp(z[:16])/q)}
        # The CD2/CH2 transfer is calculated from the two fitted Spring 2023 rates.
        ratio=r[('spring2023','CD2')]/r[('spring2023','CH2')]
        out=[]
        for p in PERIODS:
            a,c,h,e=[r[(p,t)] for t in ['ND3','C','He','ET']]
            # Use the measured CD2 channel where available. Else multiply the local CH2 rate by the transfer.
            cd=r[('spring2023','CD2')] if p=='spring2023' else ratio*r[(p,'CH2')]
            # These two rate combinations are the signal and denominator terms in Method 1.
            s=cd+COEFFICIENTS['A']*c+COEFFICIENTS['B']*h+COEFFICIENTS['C']*e
            d=cd+COEFFICIENTS['D']*c+COEFFICIENTS['E']*h+COEFFICIENTS['F']*e
            # This expression is zero when the period obeys Method 1 with the common fitted dilution.
            out.append(((a-h)*s-z[16]*a*d)/scale)
        return np.array(out)
    # Minimize Poisson deviance divided by two. Zero observed counts remain usable.
    def objective(z):
        mu=np.exp(z[:16]);return float(np.sum(mu-n+xlogy(n,n)-xlogy(n,mu)))
    # Bound the common dilution to the physical interval. The fixed option is for numerical checks.
    bounds=[(-25, np.log(max(n.max()*100,1000)))]*16+([(fixed,fixed)] if fixed is not None else [(1e-5,.99999)])
    guesses=[start] if start is not None else [np.r_[np.log(n+.5),v] for v in [.25,.4,.6]]
    # Try several starting fractions and retain the best converged solution.
    solutions=[]
    for z in guesses:
        z=z.copy()
        # When testing a fixed dilution, start the optimizer at that value.
        if fixed is not None:z[16]=fixed
        result=minimize(objective,z,method='SLSQP',bounds=bounds,constraints=[dict(type='eq',fun=constraint)],options=dict(maxiter=600,ftol=1e-9))
        # Keep a solution only when the optimizer converged and all three equality constraints hold.
        if result.success and np.max(np.abs(constraint(result.x)))<1e-6:solutions.append(result)
    if not solutions:raise RuntimeError(f'Bin {b+1}: joint fit failed')
    # Among the successful starts, use the fit with the lowest objective.
    return min(solutions,key=lambda x:x.fun)

def replica_bin(job):
    data,b,replicas,seed=job
    best=fit_bin(data['inputs'],b)
    # Derive the random stream from the bin number, independent of worker order.
    rng=np.random.default_rng(np.random.SeedSequence([seed,b]))
    # Copy the count lists before replacing one bin with replica counts.
    inputs=[dict(i,selected_counts=list(i['selected_counts'])) for i in data['inputs']]
    draws=[];failed=0
    for trial in range(replicas):
        # Draw all target counts once. The Sp23 transfer then enters all periods coherently.
        for original,item in zip(data['inputs'],inputs):
            item['selected_counts'][b]=int(rng.poisson(original['selected_counts'][b]))
        try:
            # Start near the nominal optimum first, then retry with the normal seeds if needed.
            try:result=fit_bin(inputs,b,start=best.x)
            except RuntimeError:result=fit_bin(inputs,b)
            # Retry with the full set of seeds near a physical DF boundary.
            if result.x[16]<2e-5 or result.x[16]>1-2e-5:
                alternative=fit_bin(inputs,b)
                if alternative.fun<result.fun:result=alternative
            draws.append(float(result.x[16]))
        except RuntimeError:failed+=1
    if failed/replicas>.01:raise RuntimeError(f'Bin {b+1}: more than 1% replica fits failed')
    # Only successful replica fits enter the uncertainty summary.
    values=np.array(draws)
    row=dict(bin=b+1,df=float(best.x[16]),stat_std=float(values.std(ddof=1)),
                                        replica_q16=float(np.quantile(values,.16)),replica_q84=float(np.quantile(values,.84)),
                                        replica_mean=float(values.mean()),replicas_requested=replicas,replicas_successful=len(values),
                                        replicas_failed=failed,boundary_fraction=float(np.mean((values<2e-5)|(values>1-2e-5))),
                                        deviance=2*float(best.fun),ndf=2)
    return row,values


def fit_shared_dilution(data, output, workers):
    # Each worker fits one bin and its replicas. Sort output by bin after collecting.
    replicas = 2_000
    seed = 20261124
    rows = []
    samples = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(replica_bin,(data,b,replicas,seed)) for b in range(NUM_BINS)]
        for job in as_completed(jobs):
            row,values=job.result();rows.append(row);samples['bin_'+str(row['bin'])]=values
            print(f"Bin {row['bin']}: {row['df']:.4f} +/- {row['stat_std']:.4f}, {row['replicas_failed']} failed trials, boundary {row['boundary_fraction']:.3%}",flush=True)
    rows.sort(key=lambda r:r['bin'])
    Path(output).mkdir(exist_ok=True,parents=True)
    Path(output,'joint_period_method1.json').write_text(json.dumps(dict(status='joint_period_fit',cutset_id=data['cutset_id'],
        method='Joint Poisson fit with shared DF and period-specific target rates. Symmetric statistical error is the sample standard deviation of fits to independent Poisson count replicas, matching the pi+ reporting convention.',
        replicas=replicas,seed=seed,bins=rows),indent=2)+'\n')
    with Path(output,'joint_period_method1.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    np.savez_compressed(Path(output)/'joint_period_replicas.npz',**samples)
    return rows


# Method 1 material balance and statistics

COEFFICIENTS = dict(A=-0.765506, B=-0.000757116, C=-0.233737,
                    D=-0.170112, E=-0.863533, F=0.0336457, G=0.441609)
SOURCE = 'https://clasweb.jlab.org/wiki/images/7/72/Dilution_Factor_Determination_for_RG_C_10-16-26.pdf'


def divide(a, b):
    # Align the shapes of the numerator and denominator for element-by-element division.
    a, b = np.broadcast_arrays(a, b)
    # Keep undefined divisions visible as NaN instead of substituting a number.
    out = np.full(a.shape, np.nan)
    return np.divide(a, b, out=out, where=np.isfinite(b) & (b != 0))


def transfer_ratio(sp23):
    """Charge-normalized CD2/CH2 ratio, per bin, as proposed in Sec. III.3."""
    return divide(sp23['CD2'], sp23['CH2'])


def method1(rates, ratio=None):
    """Direct Method 1. Sp23 uses measured CD2, other periods use ratio*CH2.

    Packing fraction is a cross-check only. It does not enter the DF estimator.
    Return unconstrained estimates, leaving nonphysical results visible.
    """
    c = COEFFICIENTS
    # Use the measured or transferred CD2 rate before calculating the material balance.
    cd = rates['CD2'] if ratio is None else ratio*rates['CH2']
    signal = cd + c['A']*rates['C'] + c['B']*rates['He'] + c['C']*rates['ET']
    denominator = cd + c['D']*rates['C'] + c['E']*rates['He'] + c['F']*rates['ET']
    # Subtract helium from ND3 before dividing by the Method 1 denominator.
    amplitude = divide(rates['ND3'] - rates['He'], denominator)
    return dict(dilution=divide(amplitude*signal, rates['ND3']),
                packing_fraction=(5.86/5)*c['G']*amplitude,
                packing_fraction_bath=c['G']*amplitude,
                denominator=denominator, signal=signal, effective_cd2_rate=cd)


def rates_from_counts(counts, charges):
    return {p: {t: n/charges[p][t] for t, n in counts[p].items()} for p in PERIODS}


def evaluate(rates):
    ratio = transfer_ratio(rates['spring2023'])
    result = {p: method1(rates[p], None if p == 'spring2023' else ratio) for p in PERIODS}
    return ratio, result


def resample(counts, charges, replicas, seed):
    """Reuse each Sp23 replica across all periods, preserving transfer correlations."""
    rng = np.random.default_rng(seed)
    samples = {p: {t: rng.poisson(n, (replicas, 24)) for t, n in counts[p].items()} for p in PERIODS}
    ratio, result = evaluate(rates_from_counts(samples, charges))
    return ratio, result


def describe(nominal, draws):
    # Summarize finite replica values and also report how many were finite.
    valid = draws[np.isfinite(draws)]
    return dict(value=float(nominal) if np.isfinite(nominal) else None,
                stat_std=float(valid.std(ddof=1)) if len(valid) > 1 else None,
                stat_q16=float(np.quantile(valid, .16)) if len(valid) else None,
                stat_q84=float(np.quantile(valid, .84)) if len(valid) else None,
                finite_fraction=float(len(valid)/len(draws)))


# Walk nested output values so nonfinite floats can be written as JSON null.
def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, list):
        return [clean(v) for v in value]
    if isinstance(value, (float, np.floating)) and not np.isfinite(value):
        return None
    return value


def write_csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Plot the fit and direct estimates at the selected mean -t-prime.

def plot_dilution(output, period_results, combined):
    """Show the joint fit, period estimates and packing and transfer checks."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder = output / "figures"
    folder.mkdir(exist_ok=True)
    targets = {row["dataset"]: row for row in period_results["inputs"]}
    nd3 = [targets[f"RGC_{period}_ND3"] for period in PERIODS]
    counts = np.array([row["selected_counts"] for row in nd3])
    sums = np.array([row["minus_tprime_sums"] for row in nd3])
    # An empty bin has no measured coordinate. Leave it out instead of using a midpoint.
    means = divide(sums, counts)
    combined_mean = divide(sums.sum(axis=0), counts.sum(axis=0))
    cd2 = targets["RGC_spring2023_CD2"]
    cd2_mean = divide(cd2["minus_tprime_sums"], cd2["selected_counts"])
    colors = ("#0072B2", "#D55E00", "#009E73")

    for quantity, ylabel in (("dilution", "Dilution factor"),
                             ("packing_fraction", "Cell packing fraction"),
                             ("transfer", "Sp23 CD₂ / CH₂ rate ratio"),
                             ("joint_period_method1", "Dilution factor")):
        fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
        for ix, ax in enumerate(axes.flat):
            # Consecutive groups of six bins share a single xB interval.
            bins = slice(ix * 6, (ix + 1) * 6)
            if quantity == "joint_period_method1":
                values = combined[bins]
                ax.errorbar(combined_mean[bins], [r["df"] for r in values],
                            yerr=[r["stat_std"] for r in values], fmt="o",
                            color=colors[0], capsize=3, label="Combined RGC")
            elif quantity == "transfer":
                values = period_results["transfer"][bins]
                draw_intervals(ax, cd2_mean[bins], values, colors[0], "Sp23")
            else:
                for i, (period, color) in enumerate(zip(PERIODS, colors)):
                    rows = [r[quantity] for r in period_results["bins"] if r["period"] == period]
                    draw_intervals(ax, means[i, bins], rows[bins], color, LABELS[i])
            ax.set(title=f"{XB[ix]:.2f} ≤ xB < {XB[ix+1]:.2f}",
                   xlabel="−t′ (GeV²)", ylabel=ylabel, xlim=(TP[0], TP[-1]))
            ax.grid(color=".9")
        axes.flat[0].legend(frameon=False)
        fig.tight_layout()
        fig.savefig(folder / f"{quantity}.png", dpi=180)
        plt.close(fig)

    packing = period_results["packing_fraction_integrated"]
    fig, ax = plt.subplots(figsize=(6, 4))
    draw_intervals(ax, np.arange(len(packing)), packing, colors[0], "RGC")
    ax.set(xticks=range(len(packing)), xticklabels=LABELS, ylabel="Cell packing fraction")
    ax.grid(axis="y", color=".9")
    fig.tight_layout()
    fig.savefig(folder / "packing_fraction_integrated.png", dpi=180)
    plt.close(fig)


def draw_intervals(ax, x, rows, color, label):
    # The quantile interval can be asymmetric about the central estimate.
    y = np.array([row["value"] for row in rows], dtype=float)
    low = np.array([row["stat_q16"] for row in rows], dtype=float)
    high = np.array([row["stat_q84"] for row in rows], dtype=float)
    ax.plot(x, y, "o", color=color, label=label)
    ax.vlines(x, low, high, color=color)


if __name__ == "__main__":
    main()
