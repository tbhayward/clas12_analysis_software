"""Output organization for the preliminary-release diagnostics."""
from pathlib import Path


STUDIES = {
    'maggie': ('rgb_fit_comparison',),
    'period_consistency': ('rgb_period',),
    'kinematics': ('rgb_rgc_kinematic', 'rgb_rgc_common_q2'),
    'target_comparison': ('rgb_rgc_lu', 'rgb_projected_fits'),
    'missing_pion': ('assumed_missing_pi_plus',),
    'proton_acceptance': ('proton_acceptance_lu',),
    'carbon': ('carbon_lu',),
}


def study_dir(out, name):
    path = Path(out)/'internal'/name
    path.mkdir(parents=True, exist_ok=True)
    return path


def organize_existing(out):
    internal = Path(out)/'internal'
    if not internal.exists():
        return
    for item in internal.iterdir():
        if not item.is_file() or item.suffix not in ('.json', '.png'):
            continue
        for name, prefixes in STUDIES.items():
            if item.name.startswith(prefixes):
                destination = study_dir(out, name)/item.name
                if destination.exists():
                    raise FileExistsError(f'Both legacy and organized outputs exist for {item.name}')
                item.rename(destination)
                break
