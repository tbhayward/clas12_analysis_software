"""Strict readers for nominal selected files and charge/polarization states."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
PERIODS=['RGB_spring2019_D2','RGB_fall2019_D2','RGB_spring2020_D2',
         'RGC_summer2022_ND3','RGC_fall2022_ND3','RGC_spring2023_ND3']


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
    matches = np.isclose(stored, expected, atol=5e-4, rtol=0)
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
        if period.startswith('RGB'):
            if len(v)!=6 or any(x!=0 for x in v[1:]):
                raise ValueError(f'{period} run {run}: expected seven-column RGB total-charge row with zero measured helicity charges and target polarization')
            qp=qm=v[0]/2;pt=0.
        else:
            if len(v)!=5:raise ValueError(f'{period} run {run}: expected six-column RGC row')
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
        pb=beam_pol(run);records[run]=dict(q_plus=qp,q_minus=qm,pt=pt,pb=pb)
        for h,q in [(1,qp),(-1,qm)]:
            if q>0:states.append([q,h*pb,pt,h*pb*pt])
    return np.array(states),records


def read_selected_group(name,registry,rows,*,unpolarized=False,extra_branches=()):
    import uproot
    item=registry['files'][name]
    with uproot.open(item['path']) as f:
        report=json.loads(str(f['selection_manifest']))
        if report['partial'] or report['read_rows']!=report['source_entries']:raise ValueError(name+': incomplete export')
        arrays=f[registry['tree']].arrays(['runnum','evnum','analysis_bin','phi2','helicity','beam_pol','target_pol','DepA','DepB','DepC','DepV','DepW',*extra_branches],library='np')
    states,records=states_for(name,sorted(map(int,report['runs'])),rows,unpolarized=unpolarized)
    if not all(np.all(np.isfinite(a)) for a in arrays.values()):raise ValueError(name+': nonfinite event input')
    if np.any(arrays['DepA']<=0):raise ValueError(name+': nonpositive DepA')
    if np.any(~np.isin(arrays['helicity'],[-1,1])):raise ValueError(name+': invalid helicity')
    if np.any((arrays['phi2']<0)|(arrays['phi2']>2*np.pi+1e-8)):raise ValueError(name+': phi2 is not radians')
    for run in np.unique(arrays['runnum']):
        m=arrays['runnum']==run;r=records[int(run)]
        if not np.allclose(arrays['beam_pol'][m],r['pb'],atol=1e-8,rtol=0):raise ValueError(f'{name}: beam polarization mismatch for {run}')
        validate_target_polarization(name, run, arrays['target_pol'][m], r['pt'])
        if (r['q_plus']==0 and np.any(arrays['helicity'][m]>0)) or (r['q_minus']==0 and np.any(arrays['helicity'][m]<0)):raise ValueError(f'{name}: event in zero-exposure state')
    events=dict(runnum=arrays['runnum'],evnum=arrays['evnum'],phi=arrays['phi2'],h=arrays['helicity'],pb=arrays['beam_pol'],pt=np.array([records[int(r)]['pt'] for r in arrays['runnum']]),bin=arrays['analysis_bin'])
    for suffix,branch in [('b','B'),('c','C'),('v','V'),('w','W')]:events['r'+suffix]=arrays['Dep'+branch]/arrays['DepA']
    events.update({branch: arrays[branch] for branch in extra_branches})
    return dict(events=events,states=states),records


def load(registry_path,metadata_path,dilution_path,selection_code):
    import sys
    sys.path.insert(0,str(selection_code))
    from selection import load_selected_inputs
    registry=load_selected_inputs(registry_path)
    dilution=json.loads(Path(dilution_path).read_text())
    if dilution['cutset_id']!=registry['cutset_id']:raise ValueError('Dilution and selected data have different cut sets')
    df={int(r['bin']):(float(r['df']),float(r['stat_std'])) for r in dilution['bins']}
    if set(df)!=set(range(1,25)) or any(not 0<f<1 or not 0<s<1 for f,s in df.values()):raise ValueError('Need 24 finite physical dilution factors with symmetric statistical uncertainties')
    rows=read_rows(metadata_path);groups={};audit={}
    for name in PERIODS:
        group,records=read_selected_group(name,registry,rows)
        groups[name]=group
        events=group['events']
        pairs=np.rec.fromarrays([events['runnum'],events['evnum']])
        audit[name]=dict(source_runs=len(records),source_run_numbers=sorted(records),rows=len(pairs),unique_events=len(np.unique(pairs)),
          charge=sum(r['q_plus']+r['q_minus'] for r in records.values()),
          charge_assumption='Qplus=Qminus=total/2 (user-authorized RGB assumption)' if name.startswith('RGB') else 'Measured helicity charges, RGC raw sign equals stored analysis sign',
          nmr_corrected_source_runs=sorted(set(records) & set(NMR_CORRECTED_ND3_RUNS)),
          bin_counts=np.bincount(events['bin'],minlength=25)[1:25].tolist())
    identity=dict(cutset_id=registry['cutset_id'],metadata_sha256=hashlib.sha256(Path(metadata_path).read_bytes()).hexdigest(),
      dilution_sha256=hashlib.sha256(Path(dilution_path).read_bytes()).hexdigest(),
      files={n:dict(path=registry['files'][n]['path'],size=Path(registry['files'][n]['path']).stat().st_size,mtime=Path(registry['files'][n]['path']).stat().st_mtime_ns) for n in PERIODS})
    return groups,df,audit,identity
