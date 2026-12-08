#!/usr/bin/env python3
"""Fit RGB and RGC separately in each of the 24 pion-minus bins.

RGB fits beam spin. RGC fits all five polarized ratios. Both can fit the two
unpolarized cosine ratios with --float-uu. Individual periods are also fitted.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import hashlib
import json
import os
from pathlib import Path

# Each worker runs one fit. Limit library threads so workers do not compete
# for additional cores during matrix multiplication.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from iminuit import Minuit

from channel_selection import TP, XB, load_selected_inputs

HERE = Path(__file__).resolve().parent
NUM_BINS = (len(XB) - 1) * (len(TP) - 1)
FIXED_UU = (0., 0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected-inputs", type=Path,
                        default=HERE / "output/channel_selection/selected_inputs.json")
    parser.add_argument("--dilution", type=Path,
                        default=HERE / "output/dilution_factor/joint_period_method1.json")
    parser.add_argument("--run-info", type=Path, default=HERE / "imports/run_info.csv")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--float-uu", action="store_true",
                        help="Fit both unpolarized cosine coefficients instead of fixing them at zero")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    # Give the alternate fit its own output so both versions can be compared.
    if args.output is None:
        folder = "asymmetry_extraction_free_uu" if args.float_uu else "asymmetry_extraction"
        args.output = HERE / "output" / folder
    fixed_uu = None if args.float_uu else FIXED_UU

    # Load event arrays once. The other returned objects hold per-bin dilution and record the input files.
    groups, dilution, audit, identity = load_inputs(args.selected_inputs, args.run_info, args.dilution)
    args.output.mkdir(parents=True, exist_ok=True)
    results = fit_all_bins(groups, dilution, audit, identity, args.output, args.workers, fixed_uu)
    write_results(args.output, results)
    plot_results(args.output, results, groups, args.float_uu)
    print(f"Ratios and fit status: {args.output}")


# Fit each bin. Workers reuse the same loaded events and run states.

def initialize_worker(groups, dilution, fixed_uu):
    global FIT_GROUPS, FIT_DILUTION, FIT_FIXED_UU
    FIT_GROUPS = groups
    FIT_DILUTION = dilution
    FIT_FIXED_UU = fixed_uu


def fit_one_bin(bin_number, scope):
    # Within RGB or RGC, share coefficients but keep each period's exposure separate.
    datasets = FIT_SCOPES[scope]
    groups = []
    for name in datasets:
        group = FIT_GROUPS[name]
        events = group["events"]
        in_bin = events["bin"] == bin_number
        if not np.any(in_bin):
            return {"bin": bin_number, "scope": scope, "status": "empty", "empty_period": name}
        # Use one Boolean mask on every event array so rows stay aligned.
        groups.append({"events": {key: values[in_bin] for key, values in events.items()},
                       "states": group["states"]})
    try:
        # RGB has no target-dependent coefficients and needs no ND3 dilution.
        dilution = (1., 0.) if scope.startswith("RGB") else FIT_DILUTION[bin_number]
        result = fit(groups, dilution, fixed_uu=FIT_FIXED_UU)
    except (ValueError, RuntimeError, np.linalg.LinAlgError) as error:
        result = {"status": "failed", "error": str(error)}
    return {"bin": bin_number, "scope": scope, **result}


def fit_all_bins(groups, dilution, audit, identity, output, workers, fixed_uu):
    identity["fixed_uu"] = {} if fixed_uu is None else dict(zip(NAMES[:2], fixed_uu))
    identity["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    # Save the inputs used to produce the fit files, including charges and counts.
    save_json(output / "input_audit.json", {"identity": identity, "datasets": audit})
    fit_dir = output / "fits"
    fit_dir.mkdir(exist_ok=True)
    results = []
    scopes = list(FIT_SCOPES)

    with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker,
                             initargs=(groups, dilution, fixed_uu)) as pool:
        # Submit one task per bin and scope. The pool supplies each task to an available worker.
        jobs = [pool.submit(fit_one_bin, b, scope)
                for b in range(1, NUM_BINS + 1) for scope in scopes]
        # Read results in completion order so a slow bin does not delay saving the others.
        for job in as_completed(jobs):
            result = job.result()
            results.append(result)
            scope, b = result["scope"], result["bin"]
            save_json(fit_dir / f"{scope}_bin{b:02d}.json", result)
            print(f"{len(results)}/{len(jobs)}: {scope} bin {b} {result['status']}", flush=True)
    # The workers can finish in any order. Keep the table sorted for comparisons.
    return sorted(results, key=lambda row: (scopes.index(row["scope"]), row["bin"]))


# Read selected ROOT data, run charges and polarization.

PERIODS=['RGB_spring2019_D2','RGB_fall2019_D2','RGB_spring2020_D2',
         'RGC_summer2022_ND3','RGC_fall2022_ND3','RGC_spring2023_ND3']

# The scope determines exactly which selected trees enter one likelihood.
FIT_SCOPES = {
    "RGB": PERIODS[:3],
    "RGC": PERIODS[3:],
    **{period: [period] for period in PERIODS},
}


# The old ROOT values for runs corrected from the NMR sign audit.
# Fall 2022 uses the opposite NMR sign after the solenoid flip.
LEGACY_ND3_POLARIZATION = {
    **dict.fromkeys((
        17058, 17059, 17060, 17061, 17063, 17065, 17227, 17229, 17230, 17231,
        17233, 17236, 17237, 17239, 17240, 17242, 17243, 17244, 17245, 17246,
        17248, 17249, 17252, 17253, 17254, 17255, 17258, 17261, 17262, 17263,
    ), 0.275),
    **dict.fromkeys((
        17264, 17265, 17266, 17268, 17269, 17270, 17271, 17272, 17273, 17274,
        17275, 17276, 17277, 17278, 17281, 17282, 17283, 17284, 17286, 17287,
        17288, 17289, 17290, 17292, 17293, 17294, 17295, 17296,
    ), -0.299),
}
NMR_CORRECTED_ND3_RUNS = tuple(LEGACY_ND3_POLARIZATION)
# Signed products in the pion analysis convention, mapped by numerical sign
# from Table 1 of Noémie Pilleux's Release_pdvcs_June_9.pdf.
ND3_ELASTIC_CALIBRATION = {
    'RGC_summer2022_ND3': {1: (.18, .02), -1: (-.15, .02)},
    'RGC_fall2022_ND3': {1: (.21, .02), -1: (-.22, .02)},
    'RGC_spring2023_ND3': {1: (.19, .02), -1: (-.18, .03)},
}
_PREVIOUS_ND3_PT = {
    'RGC_summer2022_ND3': {1: .239, -1: -.167},
    'RGC_fall2022_ND3': {1: .275, -1: -.299},
    'RGC_spring2023_ND3': {1: .324, -1: -.174},
}


def validate_target_polarization(name, runs, stored, expected):
    """Validate selected ROOT metadata, including audited pre-update values."""
    # Compare the stored and run-info polarizations with a small absolute rounding tolerance.
    matches = np.isclose(stored, expected, atol=5e-4, rtol=0)
    # Allow the documented legacy ROOT values when the run table carries the updated calibration.
    if name in ND3_ELASTIC_CALIBRATION and not np.all(matches):
        for sign, (product, _) in ND3_ELASTIC_CALIBRATION[name].items():
            beam = _ND3_PERIOD_BEAM[name]
            updated = np.isclose(expected, product / beam, atol=5e-4, rtol=0)
            matches |= updated & np.isclose(
                stored, _PREVIOUS_ND3_PT[name][sign], atol=5e-4, rtol=0)
            for old in set(LEGACY_ND3_POLARIZATION.values()):
                if name == 'RGC_fall2022_ND3' and sign * old < 0:
                    legacy_runs = [run for run, value in LEGACY_ND3_POLARIZATION.items()
                                   if value == old]
                    matches |= (updated & np.isin(runs, legacy_runs)
                                & np.isclose(np.abs(stored), abs(old), atol=5e-4, rtol=0))
    if not np.all(matches):
        run = np.broadcast_to(runs, np.shape(matches))[~matches].flat[0]
        raise ValueError(f'{name}: target polarization mismatch for {run}')


_ND3_PERIOD_BEAM = dict(zip(ND3_ELASTIC_CALIBRATION, (.8384, .8372, .8040)))

def beam_pol(run):
    # Identical to the campaign beam_pol.h, including its 0.83 fallback.
    intervals=[(6616,6783,.8453),(6142,6149,.81132),(6150,6188,.82137),
     (6189,6260,.83598),(6261,6339,.80770),(6340,6342,.85536),(6344,6399,.87038),
     (6420,6476,.88214),(6479,6532,.86580),(6533,6603,.87887),
     (11013,11309,.84983),(11323,11334,.87135),(11335,11387,.85048),(11389,11571,.84262),
     (16658,16695,.74052),(16043,16771,.8384),(16843,17407,.8372),(17477,17810,.8040)]
    return next((v for lo,hi,v in intervals if lo<=run<=hi),.83)


def read_rows(path):
    # Index metadata by run number so each event can use the right exposure and polarization.
    rows={}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('#'):continue
        fields=next(csv.reader([line]))
        try:run=int(fields[0])
        except ValueError:continue
        if len(fields) not in [5,6,7]:raise ValueError(f'Run {run}: expected 5, 6 or 7 fields')
        values=list(map(float,fields[1:]))
        if not np.all(np.isfinite(values)):raise ValueError(f'Run {run}: nonfinite metadata')
        if run in rows and rows[run]!=values:raise ValueError(f'Conflicting metadata for run {run}')
        rows[run]=values
    return rows


def states_for(period,runs,rows,*,unpolarized=False):
    records={};states=[]
    for run in runs:
        if run not in rows:raise ValueError(f'{period}: missing charge metadata for run {run}')
        v=rows[run]
        # RGB has a total charge entry and no measured split by helicity.
        if period.startswith('RGB'):
            if len(v)!=6 or any(x!=0 for x in v[1:]):
                raise ValueError(f'{period} run {run}: expected seven-column RGB total-charge row with zero measured helicity charges and target polarization')
            qp=qm=v[0]/2;pt=0.
        else:
            if len(v)!=5:raise ValueError(f'{period} run {run}: expected six-column RGC row')
            # The RGC metadata columns give positive charge, negative charge and signed target polarization.
            qp,qm,pt=v[1:4]
        if qp<0 or qm<0 or qp+qm<=0:raise ValueError(f'{period} run {run}: nonpositive source-run exposure')
        if (period.endswith('_ND3') and run in LEGACY_ND3_POLARIZATION
                and pt * LEGACY_ND3_POLARIZATION[run] >= 0):
            raise ValueError(f'{period} run {run}: use the NMR-corrected run metadata')
        if abs(pt)>1 or (unpolarized and pt!=0) or (period.startswith('RGC') and not unpolarized and pt==0):raise ValueError(f'{period} run {run}: invalid target polarization')
        if period in ND3_ELASTIC_CALIBRATION:
            product, _ = ND3_ELASTIC_CALIBRATION[period][1 if pt > 0 else -1]
            if not np.isclose(pt, product / beam_pol(run), atol=5e-7, rtol=0):
                raise ValueError(f'{period} run {run}: use the updated elastic calibration')
        # Look up the run beam polarization and save the values needed to check the event branches.
        pb=beam_pol(run);records[run]=dict(q_plus=qp,q_minus=qm,pt=pt,pb=pb)
        # A run can contribute one exposure state per helicity with nonzero charge.
        for h,q in [(1,qp),(-1,qm)]:
            # A state with zero charge cannot generate a selected event.
            if q>0:states.append([q,h*pb,pt,h*pb*pt])
    return np.array(states),records


def read_selected_group(name, registry, rows):
    import uproot
    item=registry['files'][name]
    with uproot.open(item['path']) as f:
        report=json.loads(str(f['selection_manifest']))
        if report['partial'] or report['read_rows']!=report['source_entries']:raise ValueError(name+': incomplete export')
        # uproot returns a dictionary with one NumPy array per requested branch.
        arrays=f[registry['tree']].arrays(['runnum','evnum','analysis_bin','phi2','helicity','beam_pol','target_pol','DepA','DepB','DepC','DepV','DepW','tprime'],library='np')
    # Exposure includes every source run, even those with no selected candidates.
    states,records=states_for(name,sorted(map(int,report['runs'])),rows)
    if not all(np.all(np.isfinite(a)) for a in arrays.values()):raise ValueError(name+': nonfinite event input')
    if np.any((arrays['analysis_bin'] < 1) | (arrays['analysis_bin'] > NUM_BINS)):
        raise ValueError(f'{name}: invalid analysis bin')
    if np.any(arrays['DepA']<=0):raise ValueError(name+': nonpositive DepA')
    if np.any(~np.isin(arrays['helicity'],[-1,1])):raise ValueError(name+': invalid helicity')
    # A check on the angle range catches a mismatched ROOT convention before fitting.
    if np.any((arrays['phi2']<0)|(arrays['phi2']>2*np.pi+1e-8)):raise ValueError(name+': phi2 is not radians')
    # Check the stored polarization once per run against its expected value.
    for run in np.unique(arrays['runnum']):
        m=arrays['runnum']==run;r=records[int(run)]
        if not np.allclose(arrays['beam_pol'][m],r['pb'],atol=1e-8,rtol=0):raise ValueError(f'{name}: beam polarization mismatch for {run}')
        # ROOT may carry audited older values. The fit uses the run-info calibration.
        validate_target_polarization(name, run, arrays['target_pol'][m], r['pt'])
        if (r['q_plus']==0 and np.any(arrays['helicity'][m]>0)) or (r['q_minus']==0 and np.any(arrays['helicity'][m]<0)):raise ValueError(f'{name}: event in zero-exposure state')
    events=dict(runnum=arrays['runnum'],evnum=arrays['evnum'],phi=arrays['phi2'],h=arrays['helicity'],pb=arrays['beam_pol'],pt=np.array([records[int(r)]['pt'] for r in arrays['runnum']]),bin=arrays['analysis_bin'])
    # Divide by DepA so the likelihood is written in terms of ratios to F_UU.
    for suffix,branch in [('b','B'),('c','C'),('v','V'),('w','W')]:events['r'+suffix]=arrays['Dep'+branch]/arrays['DepA']
    # The tree stores signed t-prime. The plots use its negative.
    events['minus_tprime'] = -arrays['tprime']
    return dict(events=events,states=states),records


def load_inputs(registry_path, metadata_path, dilution_path):
    registry=load_selected_inputs(registry_path)
    dilution=json.loads(Path(dilution_path).read_text())
    # Match the dilution to the selection that produced the fitted events.
    if dilution['cutset_id']!=registry['cutset_id']:raise ValueError('Dilution and selected data have different cut sets')
    # Use a lookup from one-based bin number to (dilution, statistical error).
    df={int(r['bin']):(float(r['df']),float(r['stat_std'])) for r in dilution['bins']}
    if len(dilution['bins']) != NUM_BINS or set(df)!=set(range(1,NUM_BINS+1)) or any(not 0<f<1 or not 0<s<1 for f,s in df.values()):raise ValueError('Need 24 finite physical dilution factors with symmetric statistical uncertainties')
    rows=read_rows(metadata_path);groups={};audit={}
    for name in PERIODS:
        group,records=read_selected_group(name,registry,rows)
        groups[name]=group
        events=group['events']
        # Count unique (run, event) pairs separately from candidate combinations.
        pairs=np.rec.fromarrays([events['runnum'],events['evnum']])
        audit[name]=dict(source_runs=len(records),source_run_numbers=sorted(records),rows=len(pairs),unique_events=len(np.unique(pairs)),
          charge=sum(r['q_plus']+r['q_minus'] for r in records.values()),
          charge_assumption='RGB total charge split equally by helicity' if name.startswith('RGB') else 'Measured helicity charges, RGC raw sign equals stored analysis sign',
          nmr_corrected_source_runs=sorted(set(records) & set(NMR_CORRECTED_ND3_RUNS)),
          bin_counts=np.bincount(events['bin'],minlength=25)[1:25].tolist())
    identity=dict(cutset_id=registry['cutset_id'],metadata_sha256=hashlib.sha256(Path(metadata_path).read_bytes()).hexdigest(),
      dilution_sha256=hashlib.sha256(Path(dilution_path).read_bytes()).hexdigest(),
      files={n:dict(path=registry['files'][n]['path'],size=Path(registry['files'][n]['path']).stat().st_size,mtime=Path(registry['files'][n]['path']).stat().st_mtime_ns) for n in PERIODS})
    return groups,df,audit,identity


# Conditional spin likelihood

NAMES=['UU_cos_phi','UU_cos_2phi','LU_sin_phi','UL_lab_sin_phi','UL_lab_sin_2phi','LL_lab','LL_lab_cos_phi']


# Each column multiplies one structure-function ratio in the angular cross section.
def basis(phi, rb, rc, rv, rw, hb, pt, hbpt):
    return np.column_stack([rv*np.cos(phi),rb*np.cos(2*phi),hb*rw*np.sin(phi),
      pt*rv*np.sin(phi),pt*rb*np.sin(2*phi),hbpt*rc,hbpt*rw*np.cos(phi)])


class ConditionalLikelihood:
    def __init__(self, groups, target=True):
        # Without target polarization, keep the two UU terms and the beam-spin term only.
        self.npar=7 if target else 3
        observed=[];average=[];allowed=[]
        for g in groups:
            # Normalize the charges within this period so the state weights sum to one.
            a=g['events'];states=g['states'];q=states[:,0];w=q/q.sum()
            # State columns are Q, h*Pb, Pt, h*Pb*Pt.
            # Angles and depolarization ratios come from each candidate. Polarizations come from its state.
            args=[a[k] for k in ['phi','rb','rc','rv','rw']]
            observed.append(basis(*args,a['h']*a['pb'],a['pt'],a['h']*a['pb']*a['pt'])[:,:self.npar])
            # A matrix product gives the charge-weighted average of the three spin factors.
            moments=w@states[:,1:]
            average.append(basis(*args,*moments)[:,:self.npar])
            # Check positivity for every allowed spin state at the selected kinematics.
            for state in np.unique(states[:,1:],axis=0):
                allowed.append(basis(*args,*state)[:,:self.npar])
        # Stack period arrays after computing their exposure averages separately.
        self.observed=np.concatenate(observed);self.average=np.concatenate(average)
        self.allowed=np.concatenate(allowed)
        self.events=len(self.observed)

    def __call__(self,*beta):
        # The observed state supplies the numerator; the exposure average normalizes it.
        beta=np.asarray(beta)
        # Reject parameters that give a nonpositive cross section for any allowed state.
        if np.min(1+self.allowed@beta)<=1e-10:return 1e30
        n=1+self.observed@beta;d=1+self.average@beta
        if np.any(d<=0):return 1e30
        # Subtract the observed-state log factors from the log normalization factors.
        return float(np.log(d).sum()-np.log(n).sum())

    def gradient(self,*beta):
        beta=np.asarray(beta)
        if np.min(1+self.allowed@beta)<=1e-10:return np.zeros(self.npar)
        n=1+self.observed@beta;d=1+self.average@beta
        # Divide each derivative row by its cross-section factor, then sum over candidates.
        return np.sum(self.average/d[:,None]-self.observed/n[:,None],axis=0)


def fit(groups,dilution,starts=3,fixed_uu=None,*,lu_only=False):
    if lu_only and fixed_uu is None:
        fixed_uu=(0.,0.)
    target=any(np.any(g['events']['pt']!=0) for g in groups)
    cost=ConditionalLikelihood(groups,target)
    seeds=[np.array([0,0,.05,.01,.01,.01,.01]),np.array([.3,-.15,.08,-.01,.01,.01,-.01]),np.array([-.3,.15,-.05,.01,-.01,-.01,.01])]
    if fixed_uu is not None:
        fixed_uu=np.asarray(fixed_uu,dtype=float)
        if fixed_uu.shape!=(2,) or not np.all(np.isfinite(fixed_uu)):raise ValueError('Need two finite fixed UU ratios')
        baseline=np.zeros(cost.npar);baseline[:2]=fixed_uu
        if np.min(1+cost.allowed@baseline)<=1e-10:raise ValueError('Imported UU values give a nonpositive unpolarized factor')
        seeds[0]=np.zeros(7)
    fits=[]
    for seed in seeds[:starts]:
        seed=seed.copy()
        if fixed_uu is not None:seed[:2]=fixed_uu
        if lu_only:seed[3:]=0.
        # Give Minuit the likelihood, analytic gradient and parameter names used in the output.
        m=Minuit(cost,*seed[:cost.npar],name=NAMES[:cost.npar],grad=cost.gradient)
        # For a negative log likelihood, a change of 0.5 defines a one-sigma error.
        m.errordef=.5;m.strategy=1
        if fixed_uu is not None:m.fixed[0]=True;m.fixed[1]=True
        if lu_only:
            for j in range(3,cost.npar):m.fixed[j]=True
        # Migrad finds the minimum. Hesse estimates covariance from the local curvature.
        m.migrad(ncall=4000);m.hesse()
        # If the first minimization fails, use a simplex to find a better starting point.
        if not (m.valid and m.accurate):
            m.simplex(ncall=2000)
            m.strategy=2;m.migrad(ncall=6000);m.hesse()
        fits.append(m)
    # Require both a converged minimum and a usable covariance estimate.
    valid=[m for m in fits if m.valid and m.accurate and m.covariance is not None]
    if not valid:
        return dict(status='invalid',events=cost.events,candidates=[dict(nll=float(m.fval),valid=bool(m.valid),accurate=bool(m.accurate),edm=float(m.fmin.edm),values=list(m.values),minimum_state_factor=float(np.min(1+cost.allowed@np.array(m.values)))) for m in fits])
    best=min(valid,key=lambda m:m.fval)
    beta=np.array(best.values);cb=np.asarray(best.covariance)
    # Target terms were fitted with dilution included. Divide only those terms by DF.
    values=beta.copy();jac=np.ones(len(beta));df,sigma=dilution
    if target:values[3:]/=df;jac[3:]/=df
    # Multiply each row and column by its derivative under the dilution correction.
    cov=cb*jac[:,None]*jac[None,:]
    if target:
        # One shared dilution uncertainty correlates the four target-dependent coefficients.
        derivative=np.zeros(7);derivative[3:]=-values[3:]/df
        cov+=sigma*sigma*np.outer(derivative,derivative)
    # Exclude coefficients held fixed when checking conditioning of the covariance.
    free=np.array([not best.fixed[i] for i in range(cost.npar)])
    eigen=np.linalg.eigvalsh(cb[np.ix_(free,free)])
    # Scale covariance by the two standard deviations to get correlation coefficients.
    normalization=np.sqrt(np.outer(np.diag(cov),np.diag(cov)))
    correlation=np.divide(cov,normalization,out=np.zeros_like(cov),where=normalization>0)
    warnings=[]
    if eigen[-1]/eigen[0]>1e8:warnings.append('weak_parameter_identification')
    if np.min(1+cost.allowed@beta)<1e-5:warnings.append('near_positivity_boundary')
    if len(valid)>1 and max(m.fval for m in valid)-best.fval>.1:warnings.append('multistart_minima_disagree')
    derivative=np.zeros(len(beta))
    if target:derivative[3:]=-values[3:]/df
    return dict(status='valid',fixed_parameters={NAMES[i]:float(beta[i]) for i in range(cost.npar) if not free[i]},free_parameters=[NAMES[i] for i in range(cost.npar) if free[i]],events=cost.events,names=NAMES[:cost.npar],values=values.tolist(),
      errors=np.sqrt(np.diag(cov)).tolist(),covariance=cov.tolist(),correlation=correlation.tolist(),
      diluted_values=beta.tolist(),diluted_covariance=cb.tolist(),
      dilution=df if target else None,dilution_stat=sigma if target else None,dilution_derivative=derivative.tolist(),
      nll=float(best.fval),edm=float(best.fmin.edm),
      minimum_state_factor=float(np.min(1+cost.allowed@beta)),
      covariance_condition=float(eigen[-1]/eigen[0]),
      multistart_nll=[float(m.fval) for m in fits],
      warnings=warnings)


# Write an inspectable table and plots for the nominal extraction.

def save_json(path, data):
    """Replace a JSON file only after its temporary copy has been written."""
    def finite_values(value):
        if isinstance(value, dict):
            return {key: finite_values(item) for key, item in value.items()}
        if isinstance(value, list):
            return [finite_values(item) for item in value]
        if isinstance(value, float) and not np.isfinite(value):
            return None
        return value

    # Replace the final JSON after writing the complete temporary copy.
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(finite_values(data), indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def write_results(output, results):
    fields = ["scope", "bin", "parameter", "parameter_status", "value", "stat", "events", "warnings"]
    summary = {}
    with (output / "ratios.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for result in results:
            scope, status = result["scope"], result["status"]
            counts = summary.setdefault(scope, dict.fromkeys(("valid", "invalid", "failed", "empty"), 0))
            counts[status] += 1
            # Keep every status in the summary. Only validated fit values enter the CSV.
            if status != "valid":
                continue
            for name, value, error in zip(result["names"], result["values"], result["errors"], strict=True):
                # The table explicitly labels coefficients that were held fixed.
                fixed = name in result["fixed_parameters"]
                writer.writerow(dict(scope=scope, bin=result["bin"], parameter=name,
                                     parameter_status="fixed_input" if fixed else "fitted",
                                     value=value, stat=error, events=result["events"],
                                     warnings="|".join(result["warnings"])))
    save_json(output / "fit_summary.json", summary)
    print(json.dumps(summary, indent=2))


def plot_results(output, results, groups, float_uu):
    """Plot the coefficients at the selected mean −t′ in each scope and bin."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder = output / "figures"
    folder.mkdir(exist_ok=True)
    sums = {}
    counts = {}
    for scope, group in groups.items():
        events = group["events"]
        # Bin numbering starts at one. Slice away the unused zero bin.
        counts[scope] = np.bincount(events["bin"], minlength=NUM_BINS + 1)[1:]
        sums[scope] = np.bincount(events["bin"], weights=events["minus_tprime"],
                                  minlength=NUM_BINS + 1)[1:]
    # Sum the counts and coordinates before dividing so each candidate has equal weight.
    for scope in ("RGB", "RGC"):
        counts[scope] = sum(counts[period] for period in FIT_SCOPES[scope])
        sums[scope] = sum(sums[period] for period in FIT_SCOPES[scope])
    means = {scope: np.divide(sums[scope], n, out=np.full(NUM_BINS, np.nan), where=n > 0)
             for scope, n in counts.items()}
    labels = {
        "LU_sin_phi": r"$F_{LU}^{\sin\phi}/F_{UU}$",
        "UL_lab_sin_phi": r"$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$",
        "UL_lab_sin_2phi": r"$F_{UL,\mathrm{lab}}^{\sin 2\phi}/F_{UU}$",
        "LL_lab": r"$F_{LL,\mathrm{lab}}/F_{UU}$",
        "LL_lab_cos_phi": r"$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$",
    }
    if float_uu:
        labels = {
            "UU_cos_phi": r"$F_{UU}^{\cos\phi}/F_{UU}$",
            "UU_cos_2phi": r"$F_{UU}^{\cos 2\phi}/F_{UU}$",
            **labels,
        }
    for scope in FIT_SCOPES:
        if scope.startswith("RGB"):
            names = NAMES[:3] if float_uu else ["LU_sin_phi"]
            scope_labels = {name: labels[name] for name in names}
            fig, axes = plt.subplots(1, len(names), figsize=(5 * len(names) + 1, 4.5),
                                     layout="constrained", squeeze=False)
        else:
            scope_labels = labels
            columns = 4 if float_uu else 3
            fig, axes = plt.subplots(2, columns, figsize=(4 * columns, 7), layout="constrained")
        for ax, (name, label) in zip(axes.flat, scope_labels.items()):
            for xbin, color in enumerate(("#0072B2", "#D55E00", "#009E73", "#78409A")):
                rows = [row for row in results if row["scope"] == scope and row["status"] == "valid"
                        and name in row["names"] and (row["bin"] - 1) // 6 == xbin]
                if not rows:
                    continue
                # Use the coefficient name since RGB and RGC fits return different numbers of coefficients.
                index = [row["names"].index(name) for row in rows]
                ax.errorbar([means[scope][row["bin"] - 1] for row in rows],
                            [row["values"][i] for row, i in zip(rows, index)],
                            yerr=[row["errors"][i] for row, i in zip(rows, index)],
                            fmt="o", color=color, capsize=2,
                            label=f"{XB[xbin]:.2f} ≤ xB < {XB[xbin + 1]:.2f}")
            ax.set(xlabel="−t′ (GeV²)", ylabel=label, xlim=(0, TP[-1]))
            ax.axhline(0, color=".55", linewidth=.7)
            ax.grid(color=".9")
        handles, names = axes.flat[0].get_legend_handles_labels()
        if scope.startswith("RGB"):
            axes.flat[0].legend(handles, names, frameon=False, fontsize=9)
        else:
            axes.flat[-1].axis("off")
            axes.flat[-1].legend(handles, names, loc="center", frameon=False)
        fig.suptitle(f"Exclusive π⁻ · {scope}")
        fig.savefig(folder / f"{scope}.png", dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    main()
