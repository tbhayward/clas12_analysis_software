#!/usr/bin/env python3
"""Calibrate exclusivity cuts and select exclusive pion-minus candidates.

1. Cache the cut variables from the D2 and ND3 calibration samples.
2. Fit missing mass, missing momentum and pion angle in that order.
3. Save one nominal cut set, then apply it to every input dataset.
4. Write selected_inputs.json for the dilution and asymmetry stages.
"""

from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from scipy.optimize import least_squares
from scipy.special import gammainc
from scipy.special import xlogy, ndtr
from scipy.stats import gamma
import argparse
import csv
import hashlib
import inspect
import json
import multiprocessing
import numpy as np
import os
import shutil
import time


DATASETS = Path(__file__).resolve().parent / "imports/datasets.json"


def main():
    # argparse reads the words after the script name and makes them available as named fields.
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input_dir", type=Path, help="Directory containing the 19 loose ROOT files")
    parser.add_argument(
        "output_dir", nargs="?", type=Path, default=DATASETS.parent.parent / "output/channel_selection",
        help="Output directory (default: output/channel_selection beside this script)",
    )
    parser.add_argument("--workers", type=int, default=6)
    # The two positional arguments are paths. The output path is optional.
    args = parser.parse_args()
    # Convert relative paths to absolute paths before passing them to worker processes.
    input_dir = args.input_dir.resolve()
    output_dir = args.output_dir.resolve()
    if args.workers < 1:
        parser.error("--workers must be positive")
    # Keep generated outputs separate from the original ROOT files.
    if input_dir == output_dir:
        parser.error("Choose a separate directory for selection outputs")

    # The registry supplies filenames and the tree name. The command line supplies the location.
    config = json.loads(DATASETS.read_text())
    tree_name = config["tree"]
    # Build a dictionary from dataset labels to full file paths. Path / joins path components.
    files = {name: input_dir / filename for name, filename in config["files"].items()}
    # Check every file up front, including controls used only when exporting or calculating dilution.
    missing = [str(path) for path in files.values() if not path.is_file()]
    if missing:
        parser.error("Missing loose ROOT files:\n" + "\n".join(missing))

    print(f"Calibrating selection in {output_dir}", flush=True)
    # Read the full tree in roughly 100 MB chunks and reuse a valid cache on restart.
    options = {"max_entries": None, "step_size": "100 MB", "rebuild_cache": False}
    # Build caches only for the D2 and ND3 samples used to determine the cuts.
    calibration_jobs = [
        (name, str(files[name]), tree_name, str(output_dir), options)
        for members in GROUPS.values() for name in members
    ]
    # A small cache lets each cut fit scan the same candidates without reopening ROOT.
    caches = dict(parallel(cache_job, calibration_jobs, args.workers))
    # The returned path is passed to export workers. The dictionary supplies the cut-set ID.
    cutfile, payload = fit_stage(caches, output_dir, args.workers)

    print(f"Applying nominal cuts to {len(files)} datasets", flush=True)
    # Every dataset gets its own selected file. Control targets use their period’s calibrated cuts.
    export_jobs = [
        (name, str(path), tree_name, str(cutfile), str(output_dir), options["step_size"], None)
        for name, path in files.items()
    ]
    # Publish the registry only after every selected ROOT file is written and checked.
    reports = parallel(export_dataset, export_jobs, args.workers)
    # The registry is the short index that downstream scripts use to locate the selected ROOT files.
    registry = {
        "version": payload["version"],
        "cutset_id": payload["cutset_id"],
        "cut_file": cutfile.name,
        "tree": tree_name,
        "files": {},
    }
    # Workers can finish in any order. Sort by dataset name before writing the JSON.
    for report in sorted(reports, key=lambda item: item["dataset"]):
        entry = {key: report[key] for key in (
            "fit_group", "selected_rows", "unavailable_bins",
        )}
        # Keep paths relative so the output directory can be moved as a unit.
        entry["path"] = str(Path(report["selected_file"]).relative_to(output_dir))
        registry["files"][report["dataset"]] = entry
    # Save this index last. Its presence means all current export workers returned successfully.
    destination = output_dir / "selected_inputs.json"
    save_json(destination, registry)
    print(f"Selected inputs: {destination}", flush=True)


# Fit and freeze the nominal cuts

def fit_stage(caches, output_dir, workers):
    """Calibrate all groups independently and freeze the complete cut set."""
    # Each tuple is the complete input for one group fit, including all its calibration samples.
    jobs = [(group, members, caches, str(output_dir)) for group, members in GROUPS.items()]
    # Every group fits all three spectra using its own data.
    results = parallel(fit_group, jobs, workers)
    # Freeze turns the fitted parameters into explicit lower and upper cut boundaries.
    return freeze(results, caches, output_dir)


def fit_missing_mass(members, caches):
    """Fit the proton spectator peak before any of the three exclusivity cuts."""
    # The deuteron missing-mass peak corresponds to a spectator proton.
    histograms, counts = group_histograms(members, caches, "mass")
    # A row of histograms corresponds to one of the 24 analysis bins. Fit each row separately.
    fits = [fit_with_checks(hist, MASS_EDGES, "mass") for hist in histograms]
    return histograms, counts, fits


def fit_missing_momentum(members, caches, mass):
    """Fit missing momentum using only candidates inside the mass window."""
    # Restrict the histogram before fitting, since the mass cut changes the background mixture.
    histograms, counts = group_histograms(members, caches, "momentum", mass)
    fits = [fit_with_checks(hist, MOM_EDGES, "momentum") for hist in histograms]
    # The fit sets the upper bound. The physical lower bound is zero.
    # Copy each fit dictionary with a zero lower bound, keeping the other fit details for plotting.
    return histograms, counts, [dict(fit, cut_low=0.) for fit in fits]


def fit_angle_difference(members, caches, mass, momentum):
    """Fit measured minus predicted pion angle after the first two cuts."""
    # Fit the angle core after the mass and momentum cuts reduce the broad background.
    histograms, counts = group_histograms(members, caches, "angle", mass, momentum)
    return histograms, counts, [fit_angle(hist) for hist in histograms]


def fit_group(job):
    """Fit one calibration group independently and save its diagnostic plots."""
    # Unpack the four values passed from fit_stage into local names.
    group, members, caches, output = job
    out=Path(output)/'fits'/group;out.mkdir(parents=True,exist_ok=True)
    print('FIT '+group,flush=True)
    save_json(out/'progress.json',dict(stage='mass fits',state='fitting'))
    # Keep both the histogram and the fit. Later plots need the original bin counts.
    mh, initial, mass = fit_missing_mass(members, caches)
    save_json(out/'progress.json', dict(stage='momentum fits', state='fitting'))
    # Pass the mass windows to the momentum stage so the momentum fit sees the mass-selected sample.
    ph, after_mass, revised = fit_missing_momentum(members, caches, mass)
    # Pass both sets of windows to build the sample used for the angle fit.
    ah, after_both, guides = fit_angle_difference(members, caches, mass, revised)
    # The Gaussian defines the final angle window in each analysis bin.
    angle_windows = [dict(f, cut_low=f['mu']-2*f['sigma'],
                          cut_high=f['mu']+2*f['sigma']) if f['usable'] else f for f in guides]
    # Allocate an empty array with the same shape and integer type as the original mass histogram.
    final_mass=np.zeros_like(mh)
    mass_without_mass_cut=np.zeros_like(mh)
    for name in members:
        path, meta = caches[name]
        # Read the cache as a sequence of arrays, one chunk at a time.
        for a in iterate(Path(path),meta):
            bins=a['bin'].astype(int)
            # The two mass histograms isolate what the mass cut itself removes.
            keep = window(a['momentum'], bins, revised) & window(a['angle'], bins, angle_windows)
            hist_add(mass_without_mass_cut, a['mass'][keep], bins[keep], MASS_EDGES)
            # Update the existing mask in place by requiring the mass cut as well.
            keep &= window(a['mass'], bins, mass)
            hist_add(final_mass, a['mass'][keep], bins[keep], MASS_EDGES)
    momentum=[dict(f, cut_method='zero to the original fitted upper quantile') for f in revised]
    result=dict(group=group,members=members,mass=mass,momentum=momentum,angle_guides=guides,counts=dict(initial=initial,after_mass=after_mass,after_both=after_both))
    save_json(out/'fit_results.json',result)
    # Keep the fitted spectra together in a compressed NumPy archive for plotting.
    np.savez_compressed(out/'histograms.npz',mass=mh,momentum=ph,angle=ah,final_mass=final_mass,
                        mass_after_momentum_angle=mass_without_mass_cut)
    write_tables(out,result)
    plot_group(out,result)
    save_json(out/'progress.json',dict(stage='complete',state='complete'))
    print('FITTED '+group,flush=True)
    return result


def freeze(results, caches, output_dir):
    """Save the cut windows only after every required bin has a usable fit."""
    if {result["group"] for result in results} != set(GROUPS):
        raise ValueError("All five calibration groups are required")

    groups = {}
    unresolved = {}
    for result in results:
        group = result["group"]
        bins = []
        # Walk the three fit lists together. The JSON uses bin numbers starting at one.
        for bin_number, (mass, momentum, angle) in enumerate(
            # strict=True catches a missing fit list entry instead of silently dropping the bin.
            zip(result["mass"], result["momentum"], result["angle_guides"], strict=True),
            start=1,
        ):
            cut = {
                "bin": bin_number,
                "active": mass["usable"] and momentum["usable"] and angle["usable"],
                "mass_origin": mass.get("origin", "independent"),
                "momentum_origin": momentum.get("origin", "independent"),
                "warnings": mass["warnings"] + momentum["warnings"],
                "reason": "usable nominal cut",
            }
            # Only write numerical bounds when all three fits are usable.
            if cut["active"]:
                cut.update(
                    mass_low=mass["cut_low"],
                    mass_high=mass["cut_high"],
                    momentum_low=momentum["cut_low"],
                    momentum_high=momentum["cut_high"],
                    angle_low=angle["mu"] - 2 * angle["sigma"],
                    angle_high=angle["mu"] + 2 * angle["sigma"],
                )
            else:
                # The first failed bin creates the group’s list. Later failures append to the same list.
                unresolved.setdefault(group, []).append(bin_number)
                failures = []
                for name, fit in (("mass", mass), ("momentum", momentum), ("angle", angle)):
                    if not fit["usable"]:
                        failures.append(f"{name}: {fit['reason']}")
                cut["reason"] = ", ".join(failures)
            bins.append(cut)
        groups[group] = {"calibration_members": result["members"], "bins": bins}

    # The plots have already been saved, so failed bins can be inspected.
    partial = any(meta["partial"] for _, meta in caches.values())
    if unresolved and not partial:
        raise ValueError(f"Cannot publish nominal cut set with unavailable bins: {unresolved}")

    # Record the code version so a rerun cannot silently mix cut and export definitions.
    code_hash = fingerprint()
    payload = {
        "version": VERSION,
        "fit_implementation_sha256": code_hash,
        "base_selection_sha256": code_hash,
        "group_ids": {group: i for i, group in enumerate(GROUPS, start=1)},
        "partial": partial,
        "Q2_policy": {
            "default": q2_policy(None),
            "RGB_fall2019_D2": q2_policy("RGB_fall2019_D2"),
        },
        "xB_edges": XB.tolist(),
        "minus_tprime_edges": TP.tolist(),
        "angle_unit": "degree",
        "angle_convention": "measured minus predicted",
        "groups": groups,
        "calibration_sources": {name: meta for name, (_, meta) in caches.items()},
        "policy": "Use the same windows for ND3 and control targets in a period. Report inactive bins as unavailable.",
    }
    # Use a checksum of the JSON contents to identify this particular set of cuts.
    payload["cutset_id"] = seal(payload)
    path = Path(output_dir) / "nominal_cuts.json"
    save_json(path, payload)
    return path, payload


# Selected ROOT output

DOWNSTREAM=['runnum','evnum','helicity','beam_pol','target_pol','phi2','DepA','DepB','DepC','DepV','DepW']

EXTRA_TYPES=dict(analysis_bin=np.dtype('int32'),exclusivity_group=np.dtype('int32'),Mx2_deuteron=np.dtype('float64'),p_miss=np.dtype('float64'),delta_theta_deg=np.dtype('float64'))

def audit_file(path,tree_name,expected,original_types,cutset_id):
    import uproot
    # The with block closes the ROOT file even if a validation raises an error.
    with uproot.open(path) as f:
        tree=f[tree_name]
        if tree.num_entries!=expected:raise ValueError('Selected entry count mismatch')
        if str(f['selection_cutset_id'])!=cutset_id:raise ValueError('Selected file has wrong cut-set identifier')
        # Check input branches and newly derived branches together. The double stars merge dictionaries.
        for name,dtype in {**original_types,**EXTRA_TYPES}.items():
            if name not in tree or tree[name].interpretation.numpy_dtype!=dtype:raise ValueError('Missing or changed branch '+name)

def export_dataset(job):
    import uproot
    # An export job handles one input file and produces one selected ROOT file.
    dataset,source,tree_name,cutfile,output,step_size,max_entries=job
    selection=ChannelSelection(cutfile)
    root=Path(output)/'selected';root.mkdir(parents=True,exist_ok=True)
    reports=Path(output)/'datasets';reports.mkdir(exist_ok=True)
    source=Path(source);stat=source.stat()
    identity=dict(path=str(source.resolve()),size=stat.st_size,mtime_ns=stat.st_mtime_ns)
    final=root/('selected_'+dataset+'.root');report=reports/(dataset+'.json')
    # A restart can reuse a completed output if both the ROOT file and its report are present.
    if final.exists() and report.exists():
        old=json.loads(report.read_text())
        # A changed input file or cut set requires a fresh export.
        if old['source']==identity and old['cutset_id']==selection.cutset_id and old['max_entries']==max_entries:
            audit_file(final,tree_name,old['selected_rows'],{k:np.dtype(v) for k,v in old['original_types'].items()},selection.cutset_id)
            print('SELECTED CACHE '+dataset,flush=True);return old
    # Write to a temporary ROOT file so an interrupted job cannot leave a completed-looking output.
    temporary=final.with_suffix('.partial.root')
    # The two columns count candidates before and after cuts in each analysis bin.
    selected_rows=read=0;counts=np.zeros((24,2),dtype=np.int64)
    runs={}
    started=time.monotonic()
    save_json(reports/(dataset+'.progress.json'),dict(state='opening',updated=time.time()))
    with uproot.open(source) as f,uproot.recreate(temporary,compression=uproot.ZLIB(1)) as target:
        tree=f[tree_name]
        # Copy the input branch types before adding the derived selection columns.
        original_types={name:branch.interpretation.numpy_dtype for name,branch in tree.items()}
        if set(DOWNSTREAM)-set(original_types):raise ValueError('Missing downstream metadata '+str(sorted(set(DOWNSTREAM)-set(original_types))))
        if set(original_types)&set(EXTRA_TYPES):raise ValueError('Input already has selection annotations')
        if any(dtype.kind not in 'biuf' or dtype.shape for dtype in original_types.values()):raise ValueError('Expected scalar numeric input branches')
        # Create the output schema before writing any rows, including when no rows pass.
        target.mktree(tree_name,{**original_types,**EXTRA_TYPES},title='Nominal preliminary exclusive e prime p pi minus candidates')
        stop=min(tree.num_entries,max_entries or tree.num_entries)
        # Each chunk is a dictionary of branch names to NumPy arrays with matching row order.
        for arrays in tree.iterate(library='np',step_size=step_size,entry_stop=stop):
            read+=len(arrays['x'])
            bins=bin_indices(arrays['x'],-arrays['tprime'])
            # The mask indexes the original ROOT rows; extra holds only accepted rows.
            mask,extra=selection.evaluate(arrays,dataset)
            # Summing a Boolean array counts its True entries.
            selected_rows+=int(mask.sum())
            # Bin number -1 means the candidate lies outside the analysis grid.
            in_bin=bins>=0
            # The colon selects all analysis bins. Column zero is the input count.
            counts[:,0]+=np.bincount(bins[in_bin],minlength=24)
            # Use the same bin labels with the selection mask to fill the accepted counts.
            counts[:,1]+=np.bincount(bins[mask],minlength=24)
            # Only check and write event values when this chunk has at least one accepted row.
            if np.any(mask):
                if any(not np.all(np.isfinite(arrays[k][mask])) for k in DOWNSTREAM):raise ValueError('Nonfinite downstream metadata')
                if not np.all(np.isin(arrays['helicity'][mask],[-1,1])):raise ValueError('Invalid selected beam helicity')
                if (dataset.startswith('RGB_') or not dataset.endswith('_ND3')) and np.any(arrays['target_pol'][mask]!=0):raise ValueError('Unpolarized target has nonzero target polarization')
                # Slice each original branch by the same mask, then append the derived columns.
                target[tree_name].extend({**{k:v[mask] for k,v in arrays.items()},**extra})
            if 'runnum' in arrays:
                # Report how many candidate rows each run contributed before and after cuts.
                for r in np.unique(arrays['runnum']):
                    key=str(int(r));n=runs.setdefault(key,dict(source_combinations=0,selected_combinations=0))
                    n['source_combinations']+=int(np.count_nonzero(arrays['runnum']==r))
                    n['selected_combinations']+=int(np.count_nonzero(mask&(arrays['runnum']==r)))
            save_json(reports/(dataset+'.progress.json'),dict(state='selecting',percent=100*read/max(1,stop),selected_rows=selected_rows,updated=time.time()))
            print(f'{dataset}: selected {selected_rows:,}, read {100*read/max(1,stop):.1f}%',flush=True)
        active=selection.active_bins(dataset)
        value=dict(dataset=dataset,fit_group=selection.group(dataset),source=identity,tree=tree_name,cutset_id=selection.cutset_id,version=selection.payload['version'],max_entries=max_entries,source_entries=tree.num_entries,read_rows=read,selected_rows=selected_rows,partial=read<tree.num_entries,active_bins=active.tolist(),unavailable_bins=(np.flatnonzero(~active)+1).tolist(),counts=counts.tolist(),runs=runs,original_types={k:v.str for k,v in original_types.items()},elapsed_seconds=time.monotonic()-started,selected_file=str(final.resolve()),normalization='Combination counts are not luminosity or charge. Retain original QA-selected run/charge normalization independently of event exclusivity cuts.')
        # Store the cut ID inside the ROOT file so it can be checked after copying.
        target['selection_cutset_id']=selection.cutset_id
        target['selection_manifest']=json.dumps(value,sort_keys=True)
        if 'kinematic_convention' in f:target['source_kinematic_convention']=f['kinematic_convention'].member('fTitle')
    # Publish the ROOT file only after checking its entries, schema and cut set.
    audit_file(temporary,tree_name,selected_rows,original_types,selection.cutset_id)
    # Rename the temporary file only after validation succeeds.
    temporary.replace(final)
    save_json(report,value)
    with (reports/(dataset+'.csv')).open('w',newline='') as stream:
        # The CSV is for inspecting counts by bin. The ROOT tree holds the rows used downstream.
        w=csv.writer(stream);w.writerow(['bin','status','source_combinations_in_bin','selected_combinations','cutset_id'])
        for b in range(24):w.writerow([b+1,'available' if active[b] else 'unavailable_no_nominal_cut',counts[b,0],counts[b,1] if active[b] else '',selection.cutset_id])
    save_json(reports/(dataset+'.progress.json'),dict(state='complete',selected_rows=selected_rows,updated=time.time()))
    return value


# Kinematics

MN, MP, MPI, ME, MD = .9395654133, .9382720813, .13957039, .00051099895, 1.87561294257
XB = np.array([.10, .25, .35, .45, .60])
TP = np.array([.05, .25, .45, .65, .85, 1.05, 1.25])
BRANCHES = ['beam_energy', 'x', 'tprime', 'Q2', 'W', 'y', 'Mx2',
            'fiducial_status', 'detector1', 'detector2'] + [
                f'{p}_{v}' for p in ('e', 'p1', 'p2') for v in ('p', 'theta', 'phi')]
def track(a, prefix, mass):
    # Read the magnitude, polar angle and azimuth from branches with the requested particle prefix.
    p, t, f = (a[f'{prefix}_{v}'] for v in ('p', 'theta', 'phi'))
    # Build one four-vector per row, ordered as energy followed by the three momentum components.
    return np.column_stack((np.sqrt(p*p+mass*mass), p*np.sin(t)*np.cos(f),
                            p*np.sin(t)*np.sin(f), p*np.cos(t)))

def mass2(v):
    # Subtract the sum of squared spatial components from the squared energy for every row.
    return v[:, 0]**2 - np.sum(v[:, 1:]**2, axis=1)

def calculate(a):
    e, p, pi = track(a, 'e', ME), track(a, 'p1', MP), track(a, 'p2', MPI)
    beam = np.zeros_like(e)
    beam[:, 0] = a['beam_energy']
    beam[:, 3] = np.sqrt(beam[:, 0]**2-ME**2)
    pred = beam-e-p
    pred[:, 0] += MN
    residual = pi-pred
    missing_d = -residual.copy()
    missing_d[:, 0] += MD-MN
    # Use the neutron prediction for the pion direction even though the mass cut uses deuterium.
    pmag = np.linalg.norm(pred[:, 1:], axis=1)
    pimag = np.linalg.norm(pi[:, 1:], axis=1)
    angle_valid = (pmag > 1e-12) & (pimag > 1e-12)
    # Handle zero-length momentum outside the division rather than printing warnings for it.
    with np.errstate(divide='ignore', invalid='ignore'):
        theta = np.arccos(np.clip(pred[:, 3]/pmag, -1, 1))
        phi = a['p2_phi']-np.arctan2(pred[:, 2], pred[:, 1])
        cone = np.arccos(np.clip(np.sum(pi[:, 1:]*pred[:, 1:], axis=1)/(pmag*pimag), -1, 1))
    phi = np.where((np.hypot(pred[:, 1], pred[:, 2]) > 1e-12) &
                   (np.hypot(pi[:, 1], pi[:, 2]) > 1e-12), np.arctan2(np.sin(phi), np.cos(phi)), np.nan)
    return dict(mx2_n=mass2(residual), mx2_d=mass2(missing_d), delta_e=residual[:, 0],
                delta_p=pimag-pmag, delta_px=residual[:, 1], delta_py=residual[:, 2],
                delta_pz=residual[:, 3], delta_theta=np.where(angle_valid, np.degrees(a['p2_theta']-theta), np.nan),
                delta_phi=np.degrees(phi), cone=np.where(angle_valid, np.degrees(cone), np.nan),
                pred_mass=mass2(pred)-MPI**2, ptmiss=np.hypot(residual[:, 1], residual[:, 2]))

def bin_indices(x, tp):
    """Same half-open bin edges as pi+ (including exclusion of the final upper edge)."""
    # Find the lower edge of each half-open bin. Out-of-range rows get bin index -1.
    xi, ti = np.searchsorted(XB, x, side='right')-1, np.searchsorted(TP, tp, side='right')-1
    # A bin exists only when both coordinates lie inside their analysis ranges.
    valid = np.isfinite(x) & np.isfinite(tp) & (xi >= 0) & (xi < 4) & (ti >= 0) & (ti < 6)
    # Six successive indices belong to each xB interval, one per t-prime bin.
    return np.where(valid, xi*6+ti, -1)


# Calibration samples

DTYPE=np.dtype([('mass','<f8'),('momentum','<f8'),('angle','<f8'),('bin','u1'),('detector','u1')])
CACHE_VERSION=2

def save_json(path,value):
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    tmp.replace(path)

def q2_policy(dataset):
    return dict(threshold=1.5,strict=True,unit='GeV^2') if dataset=='RGB_fall2019_D2' else dict(threshold=1.,strict=False,unit='GeV^2')

def q2_mask(values,dataset):
    policy=q2_policy(dataset)
    return values>policy['threshold'] if policy['strict'] else values>=policy['threshold']

def select(a,dataset=None):
    # Start with rows that have finite kinematics in every branch needed by the cuts.
    finite=np.logical_and.reduce([np.isfinite(a[k]) for k in BRANCHES])
    quality=(a['fiducial_status']==3)&(a['detector2']==1)&np.isin(a['detector1'],[1,2])&q2_mask(a['Q2'],dataset)&(a['W']>=2)&(a['y']<=.80)
    # The ROOT branch is signed. The analysis bins use positive -t-prime.
    bins=bin_indices(a['x'],-a['tprime'])
    # The ampersands combine the conditions element by element.
    good=finite&quality&(bins>=0)
    return good,bins

def derive(a):
    """Compute only the three needed observables, preserving double precision."""
    e,p,pi=track(a,'e',ME),track(a,'p1',MP),track(a,'p2',MPI)
    # Predict the pion from the beam, stationary neutron, electron and proton.
    pred=-e-p
    # Add the beam and neutron energies to the negative electron and proton energies.
    pred[:,0]+=a['beam_energy']+MN
    # The incident beam points along +z, so its momentum only changes that component.
    pred[:,3]+=np.sqrt(a['beam_energy']**2-ME**2)
    # Subtract the measured pion to get the four-vector imbalance for an exclusive candidate.
    missing=pred-pi
    # The saved neutron-reference missing mass is a cross-check on the reconstructed vectors.
    if len(missing) and np.max(np.abs(mass2(missing)-a['Mx2']))>1e-6:
        raise ValueError('Stored Mx2 does not match neutron-reference reconstruction')
    if "Emiss" in a and not np.allclose(a["Emiss"], missing[:, 0], rtol=0, atol=1e-6):
        raise ValueError("Stored missing energy does not match four-vector reconstruction")
    # axis=1 takes the norm across px, py and pz for each candidate.
    momentum=np.linalg.norm(missing[:,1:],axis=1)
    # A stationary deuteron changes only the missing energy.
    missing[:,0]+=MD-MN
    mass=mass2(missing)
    pmag=np.linalg.norm(pred[:,1:],axis=1)
    with np.errstate(divide='ignore',invalid='ignore'):
        theta=np.degrees(a['p2_theta']-np.arccos(np.clip(pred[:,3]/pmag,-1,1)))
    # Replace undefined angles with NaN, which the selection mask will reject.
    theta=np.where((pmag>1e-12)&(a['p2_p']>1e-12),theta,np.nan)
    return mass,momentum,theta

def build_cache(source,tree_name,out,options):
    import uproot
    source=Path(source)
    # Save file size and modification time as part of the cache identity.
    stat=source.stat()
    signature=dict(version=CACHE_VERSION,dataset=out.name,q2_policy=q2_policy(out.name),source=str(source.resolve()),size=stat.st_size,mtime_ns=stat.st_mtime_ns,tree=tree_name,max_entries=options['max_entries'],
                   selection_sha256=hashlib.sha256((inspect.getsource(select)+inspect.getsource(q2_policy)+inspect.getsource(q2_mask)+inspect.getsource(derive)+str(XB.tolist())+str(TP.tolist())+str((MN,MD,ME,MP,MPI))+str(BRANCHES)+inspect.getsource(track)+inspect.getsource(mass2)+inspect.getsource(bin_indices)).encode()).hexdigest())
    cache=out/'derived_cache'
    manifest=cache/'manifest.json'
    # Reuse a cache only when the source file and the selection signature match.
    if manifest.exists() and not options.get('rebuild_cache',False):
        old=json.loads(manifest.read_text())
        if old['signature']==signature and all((cache/f).is_file() for f in old['chunks']):
            print(f'{out.name}: reused {old["combinations"]:,} cached candidates, no ROOT scan',flush=True)
            return cache,old
    # A build-specific directory keeps unfinished cache chunks away from a completed cache.
    temporary=out/f'derived_cache.build-{os.getpid()}'
    if temporary.exists():shutil.rmtree(temporary)
    temporary.mkdir()
    files=[]
    read=selected=0
    started=time.monotonic()
    save_json(out/'progress.json',dict(stage='ROOT cache',state='opening input',updated=time.time()))
    with uproot.open(source) as f:
        tree=f[tree_name]
        # Set subtraction finds required branches that are absent in the ROOT tree.
        absent=set(BRANCHES)-set(tree.keys())
        if absent:raise ValueError(f'Missing branches {sorted(absent)}')
        total=min(tree.num_entries,options['max_entries'] or tree.num_entries)
        source_entries=tree.num_entries
        save_json(out/'progress.json',dict(stage='ROOT cache',state='reading first chunk',percent=0,updated=time.time()))
        for a in tree.iterate(BRANCHES,library='np',step_size=options['step_size'],entry_stop=total):
            read+=len(a['x'])
            good,bins=select(a,out.name)
            # Use the preliminary mask to shrink every branch to the same subset of rows.
            a={k:v[good] for k,v in a.items()}
            mass,momentum,angle=derive(a)
            # Save only the quantities reused by the calibration fits, not the full ROOT row.
            records=np.empty(len(mass),dtype=DTYPE)
            records['mass'],records['momentum'],records['angle']=mass,momentum,angle
            records['bin'],records['detector']=bins[good],a['detector1']
            selected+=len(records)
            if len(records):
                name=f'chunk_{len(files):05d}.npy'
                # Store numerical rows in a NumPy format that can be read back without deserializing objects.
                np.save(temporary/name,records,allow_pickle=False)
                files.append(name)
            save_json(out/'progress.json',dict(stage='ROOT cache',state='scanning',percent=100*read/max(total,1),read=read,total=total,updated=time.time()))
            print(f'{out.name}: ROOT scan {100*read/max(total,1):.1f}%, {selected:,} candidates cached',flush=True)
    meta=dict(signature=signature,chunks=files,combinations=selected,source_entries=source_entries,read=read,partial=read<source_entries,elapsed_seconds=time.monotonic()-started,record_bytes=DTYPE.itemsize,angle_unit='degree')
    save_json(temporary/'manifest.json',meta)
    if cache.exists():shutil.rmtree(cache)
    temporary.rename(cache)
    return cache,meta

def iterate(cache,meta):
    for name in meta['chunks']:
        # Memory-map one chunk at a time to keep the fit from loading the entire cache at once.
        yield np.load(cache/name,mmap_mode='r',allow_pickle=False)


# Missing-mass fits

MASS_EDGES = np.linspace(.30, 1.60, 131)  # 0.010 GeV^2, twice the original width
ANGLE_EDGES = np.linspace(-6, 6, 51)  # degrees, measured minus predicted
FIT_RANGES = {'mass': (.70, 1.30), 'momentum': (0, .25)}
RANGE_LIMITS = {'mass': (.40, 1.50), 'momentum': (0, .45)}

def mass_components(x, p, region):
    # The first three parameters describe the peak. The last three describe the smooth background.
    amp, mu, sigma, b0, b1, b2 = p
    u = (x-region[0])/(region[1]-region[0])
    return amp*np.exp(-.5*((x-mu)/sigma)**2), b0*(1-u)**2+2*b1*u*(1-u)+b2*u*u

def expected_bins(edges, p, region):
    """Bin-averaged model, avoiding a coarse-bin center approximation."""
    amp,mu,sigma,b0,b1,b2=p
    # Pair each lower histogram edge with the next edge to form a bin.
    lo,hi=edges[:-1],edges[1:]
    # Use differences of the Gaussian CDF to average the peak across each finite bin.
    gaussian=amp*sigma*np.sqrt(2*np.pi)*(ndtr((hi-mu)/sigma)-ndtr((lo-mu)/sigma))/(hi-lo)
    u0,u1=(lo-region[0])/(region[1]-region[0]),(hi-region[0])/(region[1]-region[0])
    bg=b0+2*(b1-b0)*(u0+u1)/2+(b0-2*b1+b2)*(u0*u0+u0*u1+u1*u1)/3
    return gaussian+bg

def canonical(p, model):
    # Convert optimizer parameters to a common form for drawing or comparing either background model.
    amp,mu,sigma,b0,b2 = p[:5]
    return np.array([amp,mu,sigma,b0,(b0+b2)/2+(p[5] if model=='concave_quadratic' else 0),b2])

def deviance_residual(obs, expected):
    # Least squares on signed square-root deviance residuals minimizes the Poisson deviance.
    # Floor the expectation at a small positive value so the logarithm remains defined.
    expected = np.maximum(expected, 1e-12)
    return np.sign(expected-obs)*np.sqrt(np.maximum(0, 2*(expected-obs+xlogy(obs, obs/expected))))

def fit_histogram(hist, edges, kind, model='linear', region=None, initial_peak=None):
    region=tuple(region or FIT_RANGES[kind])
    xall=(edges[:-1]+edges[1:])/2
    sel=(xall>=region[0])&(xall<region[1])
    x,y=xall[sel],np.asarray(hist,float)[sel]
    # Convert a Boolean fit-range mask to the integer positions of the retained bins.
    indices=np.flatnonzero(sel)
    # Include the last upper edge because a histogram needs one more edge than count.
    local_edges=edges[indices[0]:indices[-1]+2]
    result=dict(kind=kind,model=model,usable=False,warnings=[],fit_range=list(region),fit_entries=int(y.sum()))
    # Flag a spectrum with too few counts to calibrate reliably.
    if y.sum()<100:
        return dict(result,reason='fewer than 100 entries in fit range')
    # Use bounded parameters and try several peak seeds to reduce dependence on the first guess.
    upper_y=max(10.,y.max()*10)
    mb,sb,seeds=((.78,1.05),(.01,.20),[.86,.92,.98]) if kind=='mass' else ((.005,.18),(.005,.15),[.05,.08,.12])
    if initial_peak is not None:seeds=[float(np.clip(initial_peak[0],mb[0]+1e-5,mb[1]-1e-5)),*seeds]
    low=[0,mb[0],sb[0],0,0]+([0] if model=='concave_quadratic' else [])
    high=[upper_y,mb[1],sb[1],upper_y,upper_y]+([upper_y] if model=='concave_quadratic' else [])
    def residual(p):
        return deviance_residual(y,expected_bins(local_edges,canonical(p,model),region))
    # Keep the optimizer result for every starting point so they can be compared afterward.
    fits=[]
    for seed in seeds:
        initial=[max(1,y.max()*.7),seed,float(np.clip(initial_peak[1],sb[0]+1e-5,sb[1]-1e-5)) if initial_peak is not None else (.07 if kind=='mass' else .035),max(.1,y[0]),max(.1,y[-1])]+([max(.1,y.max()*.05)] if model=='concave_quadratic' else [])
        fits.append(least_squares(residual,initial,bounds=(low,high),max_nfev=1500))
    # Compare the seeds using the same fit objective and keep the smallest deviance.
    opt=min(fits,key=lambda f:np.dot(f.fun,f.fun))
    pars=canonical(opt.x,model)
    expected=expected_bins(local_edges,pars,region)
    ndf=len(x)-len(opt.x)
    chi=float(np.sum((y-expected)**2/np.maximum(expected,1e-12)))
    # Estimate the local parameter errors from the Jacobian curvature around the optimum.
    errors=np.sqrt(np.maximum(0,np.diag(np.linalg.pinv(opt.jac.T@opt.jac))))
    result.update(parameters=pars.tolist(),mu=float(pars[1]),sigma=float(pars[2]),
                  mu_error=float(errors[1]),sigma_error=float(errors[2]),
                  cut_low=float(max(0,pars[1]-2*pars[2]) if kind=='momentum' else pars[1]-2*pars[2]),cut_high=float(pars[1]+2*pars[2]),
                  deviance=float(np.dot(opt.fun,opt.fun)),chi2=chi,ndf=ndf,chi2_ndf=chi/ndf)
    # An optimizer result may contain numbers even when convergence failed.
    if not opt.success:return dict(result,reason='fit did not converge')
    if any(min(opt.x[i]-low[i],high[i]-opt.x[i])/(high[i]-low[i])<.005 for i in [1,2]):
        return dict(result,reason='peak mean or width reached a bound')
    # Fit the background alone to check whether the signal peak is resolved.
    def bg_residual(b):
        p=np.r_[0,pars[1],pars[2],b]
        return deviance_residual(y,expected_bins(local_edges,canonical(p,model),region))
    bgfit=least_squares(bg_residual,opt.x[3:],bounds=(0,upper_y),max_nfev=1500)
    # The difference measures whether adding the peak improves the background-only description.
    result['deviance_improvement']=float(np.dot(bgfit.fun,bgfit.fun)-result['deviance'])
    if result['deviance_improvement']<9:return dict(result,reason='peak not sufficiently resolved above background')
    result['usable']=True
    if chi/ndf>5:result['warnings'].append('poor Gaussian-plus-background description')
    if result['cut_low']<region[0]-1e-10 or result['cut_high']>region[1]+1e-10:
        result['warnings'].append('cut extends outside fitted range')
    result['reason']='provisional cut'
    return result

def adaptive_fit(hist,edges,kind,initial_peak=None):
    region=FIT_RANGES[kind]
    history=[]
    step=float(edges[1]-edges[0])
    for _ in range(4):
        fit=fit_histogram(hist,edges,kind,region=region,initial_peak=initial_peak)
        # Record every fit range tried so the saved results can explain how the window was chosen.
        history.append(list(region))
        if not fit['usable'] or 'cut extends outside fitted range' not in fit['warnings']:break
        limits=RANGE_LIMITS[kind]
        # Expand only as needed, with bin-aligned edges and two histogram bins of margin.
        lo=max(limits[0],min(region[0],np.floor((fit['cut_low']-2*step)/step)*step))
        hi=min(limits[1],max(region[1],np.ceil((fit['cut_high']+2*step)/step)*step))
        new=(round(lo,8),round(hi,8))
        if np.allclose(new,region):break
        region=new
    fit['range_history']=history
    return fit

def merge_pairs(hist,edges):
    # Preserve both edges even for an odd number of bins.
    # Pair adjacent bins for a coarser histogram while preserving a possible final unpaired bin.
    starts=np.arange(0,len(hist),2)
    return np.add.reduceat(hist,starts),np.r_[edges[starts],edges[-1]]

def mass_checks(hist,edges,kind,initial_peak=None):
    nominal=adaptive_fit(hist,edges,kind,initial_peak)
    region=nominal['fit_range']
    # Probe sensitivity to the background shape and histogram bin width.
    alternate=fit_histogram(hist,edges,kind,model='concave_quadratic',region=region)
    # Check the fitted cut with fewer, wider bins to see whether binning drives the result.
    rebinned,redges=merge_pairs(hist,edges)
    rebin_fit=fit_histogram(rebinned,redges,kind,region=region)
    nominal['checks']=dict(concave_quadratic=alternate,coarser_histogram=rebin_fit)
    shifts=[]
    if nominal['usable']:
        for label,fit in nominal['checks'].items():
            if not fit['usable']:
                nominal['warnings'].append(label+' check unresolved')
                continue
            # Compare the larger of the two edge shifts against the stability threshold.
            shift=max(abs(nominal['cut_low']-fit['cut_low']),abs(nominal['cut_high']-fit['cut_high']))
            nominal[label+'_max_boundary_shift']=float(shift)
            shifts.append(shift)
        threshold=max(2*(edges[1]-edges[0]),.1*(nominal['cut_high']-nominal['cut_low']))
        nominal['stability_threshold']=float(threshold)
        nominal['max_boundary_shift']=float(max(shifts,default=0))
        if any(s>threshold for s in shifts):nominal['warnings'].append('cut unstable under background or histogram change')
    return nominal

def fit_angle(hist):
    """Fit the Gaussian whose mean and width define the pion-angle cut."""
    from scipy.optimize import curve_fit
    x=(ANGLE_EDGES[:-1]+ANGLE_EDGES[1:])/2
    # Fit the central angular peak in degrees. The fitted mean and width set the final window.
    sel=np.abs(x)<3.5
    x,y=x[sel],hist[sel].astype(float)
    if y.sum()<100:return dict(usable=False,reason='insufficient entries',unit='degree')
    def gaussian(x,a,mu,sigma):return a*np.exp(-.5*((x-mu)/sigma)**2)
    try:
        # Use square roots of bin counts as approximate errors, with a floor for empty bins.
        p,_=curve_fit(gaussian,x,y,p0=[max(1,y.max()),0,.86],sigma=np.sqrt(np.maximum(1,y)),absolute_sigma=True,bounds=([0,-2.3,.05],[max(10,y.max()*10),2.3,3.5]),maxfev=5000)
        return dict(usable=True,parameters=p.tolist(),mu=float(p[1]),sigma=float(p[2]),unit='degree',role='defines the pion-angle window')
    except (RuntimeError,ValueError):return dict(usable=False,reason='Pion-angle Gaussian did not converge',unit='degree')


# Missing-momentum fits

MOM_EDGES=np.linspace(0,1.0,201)
MOM_RANGE=(0,.6)
PROB_LOW=.02275013194817921
PROB_HIGH=1-PROB_LOW

def momentum_expected(edges,p,background_shape=3):
    # Integrate the narrow signal and wider background over each momentum bin.
    signal_yield,mode,shape,bg_yield,gap=p
    # SciPy’s gamma distribution takes a scale. The fit is parameterized by the more intuitive peak position.
    scale=mode/(shape-1)
    bg_scale=(mode+gap)/(background_shape-1)
    # A CDF difference gives the fraction of a component in a bin. Multiply by its fitted yield.
    return signal_yield*np.diff(gammainc(shape,edges/scale))+bg_yield*np.diff(gammainc(background_shape,edges/bg_scale))

def momentum_components(x,p,width,background_shape=3):
    ns,mode,shape,nb,gap=p
    # Convert the smooth densities to counts per bin for display on top of the histogram.
    return width*ns*gamma.pdf(x,shape,scale=mode/(shape-1)),width*nb*gamma.pdf(x,background_shape,scale=(mode+gap)/(background_shape-1))

def fit_momentum(hist,edges,background_shape=3):
    centers=(edges[:-1]+edges[1:])/2
    select=(centers>=MOM_RANGE[0])&(centers<MOM_RANGE[1])
    ids=np.flatnonzero(select);edges_local=edges[ids[0]:ids[-1]+2]
    y=np.asarray(hist,float)[select]
    result=dict(kind='momentum',model='gamma_signal_plus_gamma_tail',background_shape=background_shape,usable=False,warnings=[],fit_range=list(MOM_RANGE),fit_entries=int(y.sum()),cut_method='central 95.45% of fitted signal gamma distribution')
    if y.sum()<100:return dict(result,reason='fewer than 100 entries in fit range')
    total=float(y.sum())
    low=[0,.02,2.0,0,.04]
    high=[total*5,.20,15.,total*5,.50]
    def residual(p):return deviance_residual(y,momentum_expected(edges_local,p,background_shape))
    fits=[]
    # Try combinations of signal mode and gamma shape so the fit can escape a poor initial seed.
    for mode in [.06,.10,.14]:
        for shape in [3.,6.]:
            p=[total*.7,mode,shape,total*.3,.15]
            fits.append(least_squares(residual,p,bounds=(low,high),max_nfev=1500))
    opt=min(fits,key=lambda f:np.dot(f.fun,f.fun));p=opt.x
    expected=momentum_expected(edges_local,p,background_shape)
    scale=p[1]/(p[2]-1)
    # Read the signal quantiles from the fitted gamma distribution. Selection uses zero to the upper quantile.
    lower,upper=gamma.ppf([PROB_LOW,PROB_HIGH],p[2],scale=scale)
    chi=float(np.sum((y-expected)**2/np.maximum(expected,1e-12)))
    result.update(parameters=p.tolist(),mode=float(p[1]),shape=float(p[2]),mu=float(p[2]*scale),sigma=float(np.sqrt(p[2])*scale),cut_low=float(lower),cut_high=float(upper),deviance=float(np.dot(opt.fun,opt.fun)),chi2=chi,ndf=len(y)-5,chi2_ndf=chi/(len(y)-5))
    if not opt.success:return dict(result,reason='fit did not converge')
    if any(min(p[i]-low[i],high[i]-p[i])/(high[i]-low[i])<.005 for i in [1,2]):
        return dict(result,reason='signal mode or shape reached a bound')
    # A broad single tail must not substitute for evidence of the narrow component.
    def bg_residual(q):
        nb,mode=q
        pred=nb*np.diff(gammainc(background_shape,edges_local/(mode/(background_shape-1))))
        return deviance_residual(y,pred)
    # Compare against a fit containing the broad tail alone.
    bg=least_squares(bg_residual,[total,.20],bounds=([0,.06],[total*5,.70]),max_nfev=1500)
    result['deviance_improvement']=float(np.dot(bg.fun,bg.fun)-result['deviance'])
    if result['deviance_improvement']<9:return dict(result,reason='narrow component not sufficiently resolved above broad tail')
    result['usable']=True
    if result['chi2_ndf']>5:result['warnings'].append('poor signal-plus-tail description')
    if upper>MOM_RANGE[1]:result['warnings'].append('cut extends outside fitted range')
    result['reason']='nominal preliminary cut'
    return result

def fit_with_checks(hist,edges,kind):
    if kind=='mass':return mass_checks(hist,edges,kind)
    nominal=fit_momentum(hist,edges)
    # Repeat the fit on the coarser spectrum and with a different tail shape as stability checks.
    coarse,ce=merge_pairs(hist,edges)
    nominal['checks']=dict(tail_shape_2=fit_momentum(hist,edges,2),coarser_histogram=fit_momentum(coarse,ce))
    shifts=[]
    if nominal['usable']:
        for name,f in nominal['checks'].items():
            if not f['usable']:nominal['warnings'].append(name+' check unresolved');continue
            shifts.append(max(abs(f['cut_low']-nominal['cut_low']),abs(f['cut_high']-nominal['cut_high'])))
        threshold=max(2*(edges[1]-edges[0]),.1*(nominal['cut_high']-nominal['cut_low']))
        nominal['max_boundary_shift']=float(max(shifts,default=0));nominal['stability_threshold']=float(threshold)
        if any(s>threshold for s in shifts):nominal['warnings'].append('cut unstable under model or histogram change')
    return nominal

def components(x,fit,width):
    if fit['kind']=='mass':return mass_components(x,fit['parameters'],fit['fit_range'])
    return momentum_components(x,fit['parameters'],width,fit['background_shape'])


# Nominal cuts

VERSION='exclusive_pi_minus_v1'
GROUPS={
 'RGB_spring2019':['RGB_spring2019_D2'],
 'RGB_fall2019':['RGB_fall2019_D2'],
 'RGB_spring2020':['RGB_spring2020_D2'],
 'RGC_summer2022':['RGC_summer2022_ND3'],
 'RGC_fall2022_spring2023':['RGC_fall2022_ND3','RGC_spring2023_ND3'],
}

def group_for_dataset(name):
    if name in [n for v in GROUPS.values() for n in v]:
        return next(g for g,names in GROUPS.items() if name in names)
    for period,group in [('summer2022','RGC_summer2022'),('fall2022','RGC_fall2022_spring2023'),('spring2023','RGC_fall2022_spring2023')]:
        if name in [f'RGC_{period}_{t}' for t in ['C','CH2','CD2','ET','He']]:return group
    raise ValueError('Unknown dataset: '+name)

def fingerprint():
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def seal(payload):
    return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()

class ChannelSelection:
    def __init__(self,path,allow_partial=False):
        # Load the frozen cut JSON when a worker opens a dataset.
        self.path=Path(path);self.payload=json.loads(self.path.read_text())
        # Remove the saved checksum before recomputing it from the remaining dictionary.
        cutset_id=self.payload.pop('cutset_id')
        if seal(self.payload)!=cutset_id:raise ValueError('Cut-set checksum mismatch')
        self.cutset_id=cutset_id
        if self.payload['version']!=VERSION:raise ValueError('Unsupported selection version')
        if self.payload["base_selection_sha256"] != fingerprint():
            raise ValueError("Selection code does not match cut set")
        if self.payload['partial'] and not allow_partial:raise ValueError('Partial calibration cannot be used as nominal selection')
        self.groups=self.payload['groups']
        self.group_ids=self.payload.get('group_ids',{name:i+1 for i,name in enumerate(GROUPS)})
    def group(self,dataset):
        g=group_for_dataset(dataset)
        if g not in self.groups:raise ValueError('Missing fitted group '+g)
        return g
    def active_bins(self,dataset):
        return np.array([f['active'] for f in self.groups[self.group(dataset)]['bins']],dtype=bool)
    def candidate_mask(self, mass, momentum, bins, dataset, angle=None):
        """Return True for candidates inside all applicable windows."""
        entries = self.groups[self.group(dataset)]["bins"]
        # This Boolean array has one value per analysis bin, rather than one per candidate.
        active = np.array([entry["active"] for entry in entries])
        valid_bin = (bins >= 0) & (bins < len(entries))
        # Clip before indexing. The valid-bin mask still rejects out-of-range rows.
        safe_bin = np.clip(bins, 0, len(entries) - 1)
        # Indexing the per-bin flags with the candidate bin array gives one flag per candidate.
        accepted = valid_bin & active[safe_bin]

        quantities = [("mass", mass), ("momentum", momentum)]
        if any("angle_low" in entry for entry in entries):
            if angle is None:
                raise ValueError("Angle residual required by nominal cuts")
            quantities.append(("angle", angle))

        # Each bounds array has one entry per analysis bin.
        for name, values in quantities:
            low = np.array([entry.get(f"{name}_low", np.inf) for entry in entries])
            high = np.array([entry.get(f"{name}_high", -np.inf) for entry in entries])
            # Once a row fails any one quantity, later comparisons cannot turn it back on.
            accepted &= np.isfinite(values)
            accepted &= (values >= low[safe_bin]) & (values <= high[safe_bin])
        return accepted

    def evaluate(self,arrays,dataset):
        """Return full-length boolean mask and annotations. No weights/polarization cuts."""
        good,bins=select(arrays,dataset)
        # Only candidates passing basic selection are sent to the four-vector calculation.
        selected_bins = bins[good]
        candidates = {key: arrays[key][good] for key in BRANCHES}
        if "Emiss" in arrays:
            candidates["Emiss"] = arrays["Emiss"][good]
        mass, momentum, angle = derive(candidates)
        accepted = self.candidate_mask(mass, momentum, selected_bins, dataset, angle)

        # Restore a mask aligned with the full input chunk, for copying the original ROOT branches.
        mask = good.copy()
        # Replace the provisional True entries with the final pass or fail values.
        mask[good] = accepted
        kept_bins = selected_bins[accepted]
        group_id = self.group_ids[self.group(dataset)]
        annotations = {
            # Internal array indices start at zero. Analysis bins are numbered from one in the output.
            "analysis_bin": (kept_bins + 1).astype(np.int32),
            "exclusivity_group": np.full(len(kept_bins), group_id, dtype=np.int32),
            "Mx2_deuteron": mass[accepted],
            "p_miss": momentum[accepted],
            "delta_theta_deg": angle[accepted],
        }
        return mask, annotations


def load_selected_inputs(path,verify_files=True):
    """Resolve a portable output registry and reject mixed cut-set provenance."""
    path=Path(path)
    registry=json.loads(path.read_text())
    cut_path=Path(registry['cut_file'])
    # Resolve file names relative to the registry, not relative to where Python was started.
    if not cut_path.is_absolute():cut_path=path.parent/cut_path
    selection=ChannelSelection(cut_path)
    if registry['cutset_id']!=selection.cutset_id:raise ValueError('Registry has a different cut set')
    registry['cut_file']=str(cut_path.resolve())
    for name,item in registry['files'].items():
        filename=Path(item['path'])
        if not filename.is_absolute():filename=path.parent/filename
        item['path']=str(filename.resolve())
        # Open each selected ROOT file to check that it still matches the registry entry.
        if verify_files:
            import uproot
            with uproot.open(filename) as f:
                if str(f['selection_cutset_id'])!=selection.cutset_id:raise ValueError('Mixed selected-file cut sets')
                if f[registry['tree']].num_entries!=item['selected_rows']:raise ValueError('Selected entry count mismatch')
                stored=json.loads(str(f['selection_manifest']))
                if stored['dataset']!=name or stored['fit_group']!=selection.group(name):raise ValueError('Selected dataset identity mismatch')
    return registry


# Calibration workflow

EDGES=dict(mass=MASS_EDGES,momentum=MOM_EDGES,angle=ANGLE_EDGES)

def hist_add(hist,values,bins,edges):
    # Locate the spectrum bin for each value using the histogram edges.
    index=np.searchsorted(edges,values,side='right')-1
    # Discard undefined values and entries outside the spectrum range before counting.
    good=np.isfinite(values)&(index>=0)&(index<len(edges)-1)
    # Flatten the analysis bin and spectrum bin into one index, then reshape the counts back into a grid.
    hist+=np.bincount(bins[good]*(len(edges)-1)+index[good],minlength=hist.size).reshape(hist.shape)

def window(values,bins,fits):
    # An unusable fit gets reversed bounds, so it cannot admit candidates.
    lo=np.array([f['cut_low'] if f['usable'] else np.inf for f in fits])
    hi=np.array([f['cut_high'] if f['usable'] else -np.inf for f in fits])
    return (values>=lo[bins])&(values<=hi[bins])

def group_histograms(members,caches,stage,mass=None,momentum=None):
    # Rows index the 24 physics bins. Columns index bins of the one quantity being fitted.
    hist=np.zeros((24,len(EDGES[stage])-1),dtype=np.int64)
    # Keep separate per-dataset counts even when a group pools more than one dataset.
    counts={name:np.zeros(24,dtype=np.int64) for name in members}
    for name in members:
        path,meta=caches[name]
        for a in iterate(Path(path),meta):
            bins=a['bin'].astype(np.int64)
            # Start with all cached rows, then narrow the mask using the applicable earlier windows.
            good=np.ones(len(bins),dtype=bool)
            # Only apply an earlier cut when its fit results were passed to this stage.
            if mass is not None:good &= window(a['mass'],bins,mass)
            if momentum is not None:good &= window(a['momentum'],bins,momentum)
            hist_add(hist,a[stage][good],bins[good],EDGES[stage])
            counts[name]+=np.bincount(bins[good],minlength=24)
    # Convert the count arrays to ordinary lists so the fit report can be saved to JSON.
    return hist,{k:v.tolist() for k,v in counts.items()}

def write_tables(out,result):
    with (out/'cuts.csv').open('w',newline='') as stream:
        w=csv.writer(stream);w.writerow(['bin','stage','origin','usable','model','mean','width','low','high','chi2_ndf','max_boundary_shift','warnings','reason'])
        for b in range(24):
            for stage in ['mass','momentum']:
                f=result[stage][b]
                w.writerow([b+1,stage,f.get('origin','independent'),f['usable'],f['model'],*[f.get(k,'') for k in ['mu','sigma','cut_low','cut_high','chi2_ndf','max_boundary_shift']],' | '.join(f['warnings']),f['reason']])
    with (out/'stability.csv').open('w',newline='') as stream:
        w=csv.writer(stream);w.writerow(['bin','stage','variant','usable','low','high','chi2_ndf','reason'])
        for b in range(24):
            for stage in ['mass','momentum']:
                f=result[stage][b]
                for name,v in [('nominal',f),*f['checks'].items()]:w.writerow([b+1,stage,name,v['usable'],v.get('cut_low',''),v.get('cut_high',''),v.get('chi2_ndf',''),v['reason']])

def plot_group(out,result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    # First show how the mass spectrum changes as the three cuts are applied.
    with np.load(out/'histograms.npz') as data:
        fig, axes = plt.subplots(4, 6, figsize=(16, 9), sharex=True, layout='constrained')
        for i, ax in enumerate(axes.flat):
            ax.stairs(data['mass'][i], MASS_EDGES, color='.55', label='Before cuts')
            ax.stairs(data['mass_after_momentum_angle'][i], MASS_EDGES, color='tab:orange',
                      label='After momentum and pion polar-angle cuts')
            ax.stairs(data['final_mass'][i], MASS_EDGES, color='tab:blue', label='After all three cuts')
            ax.set(title=f'Bin {i+1}', xlim=(.65, 1.35))
        axes.flat[0].legend(fontsize=7)
        fig.supxlabel(r'$M_{X,d}^2$ (GeV$^2$)')
        fig.suptitle(result['group'])
        fig.savefig(out/'mass_before_after.png', dpi=250)
        plt.close(fig)
    # Then draw one six-panel figure per xB interval for each of the three fitted quantities.
    for stage,label,limits,subtitle in [('mass',r'$M_{X,d}^{2}$ (GeV$^2$)',(.65,1.35),'Before exclusivity selection'),('momentum',r'$|\vec p_{\rm miss}|$ (GeV)',(0,1.0),'After missing-mass selection'),('angle',r'$\theta_{\pi^-,\rm measured}-\theta_{\pi^-,\rm predicted}$ (deg)',(-6,6),'After mass and momentum selection')]:
        with np.load(out/'histograms.npz') as data:all_hist=data[stage]
        edges=EDGES[stage];width=edges[1]-edges[0]
        for xi in range(4):
            fig,axes=plt.subplots(2,3,figsize=(12,7),constrained_layout=True)
            for ti,ax in enumerate(axes.flat):
                # Use zero-based xB and t-prime indices to locate the corresponding histogram row.
                b=xi*6+ti;hist=all_hist[b]
                # Draw the observed counts as steps at the actual histogram edges.
                ax.stairs(hist,edges,color='black',lw=1)
                notes=[];shown=limits
                if stage!='angle':
                    f=result[stage][b]
                    if 'parameters' in f:
                        x=np.linspace(*f['fit_range'],500);g,bg=components(x,f,width)
                        ax.plot(x,g+bg,color='tab:red',lw=1.4);ax.plot(x,bg,color='gray',ls=':',lw=1)
                    if f['usable']:
                        lo,hi=f['cut_low'],f['cut_high'];ax.axvspan(lo,hi,color='tab:green',alpha=.09)
                        for v in [lo,hi]:ax.axvline(v,color='tab:green',ls='--',lw=1)
                        notes=[f'Cut: [{lo:.3f}, {hi:.3f}]']
                        if f['warnings']:notes.append('Model sensitivity: see table')
                        shown=(max(edges[0],min(limits[0],lo-.01,f['fit_range'][0]-.01)),min(edges[-1],max(limits[1],hi+.01,f['fit_range'][1]+.01)))
                    else:notes=['NO NOMINAL CUT','Unavailable bin']
                else:
                    f=result['angle_guides'][b];ax.axvline(0,color='gray',ls='--',lw=1)
                    notes=[f'N = {sum(v[b] for v in result["counts"]["after_both"].values()):,}']
                    if f['usable']:
                        amp,mu,sigma=f['parameters'];x=np.linspace(-3.5,3.5,400)
                        ax.plot(x,amp*np.exp(-.5*((x-mu)/sigma)**2),color='tab:red',lw=1.3)
                        # Shade the same two-sigma angle interval that the export will use.
                        ax.axvspan(mu-2*sigma, mu+2*sigma, color='tab:green', alpha=.09)
                        notes.append(rf'$\mu$={mu:.2f}, $\sigma$={sigma:.2f} deg')
                ax.text(.97,.96,'\n'.join(notes),ha='right',va='top',transform=ax.transAxes,fontsize=8,bbox=dict(facecolor='white',alpha=.85,edgecolor='none'))
                ax.set(title=f'Bin {b+1}: {TP[ti]:.2f} ≤ −t′ < {TP[ti+1]:.2f}',xlabel=label,ylabel='Combinations / bin',xlim=shown)
                center=(edges[:-1]+edges[1:])/2;h=hist[(center>=shown[0])&(center<=shown[1])]
                ax.set_ylim(0,max(1,float(h.max())*1.28));ax.spines[['top','right']].set_visible(False)
            fig.suptitle(f'{result["group"]} | {XB[xi]:.2f} ≤ xB < {XB[xi+1]:.2f}\n{subtitle}',fontsize=13)
            filename = 'pion_polar_angle_residual' if stage == 'angle' else stage
            fig.savefig(out/f'{filename}_xb{xi+1}.png',dpi=150);plt.close(fig)


# Command line

def cache_job(job):
    name,source,tree,output,options=job
    out=Path(output)/'calibration_cache'/name;out.mkdir(parents=True,exist_ok=True)
    path,meta=build_cache(source,tree,out,options)
    return name,(str(path),meta)

def parallel(function,jobs,workers):
    results=[]
    # Fresh interpreters avoid inheriting ROOT-reader and numerical-library thread locks.
    # Run independent jobs in separate Python processes, limited by the requested worker count.
    with ProcessPoolExecutor(max_workers=min(workers,len(jobs)),mp_context=multiprocessing.get_context("spawn")) as pool:
        # Collect jobs as they finish. Calling result() also raises any error from a worker.
        for future in as_completed([pool.submit(function,j) for j in jobs]):results.append(future.result())
    return results


if __name__ == "__main__":
    main()
