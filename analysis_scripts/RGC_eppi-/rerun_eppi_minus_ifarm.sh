#!/usr/bin/env bash
set -euo pipefail

# Run from the clas12_analysis_software checkout with the calibration patch applied.
analysis=analysis_scripts/RGC_eppi-
studies="$analysis/preliminary_release"
campaign=/volatile/clas12/thayward/eppi-/loose/full_20261124
baseline="$campaign/analysis_revised_cuts"
work="$campaign/analysis_noemie_elastic"
release="$work/release"
review="$analysis/review_eppi_minus_noemie_elastic"
workers=${1:-12}

test -f "$baseline/channel_selection/selected_inputs.json"
test -f "$analysis/imports/clas12_run_info_ND3_source.csv"
test -f "$studies/run_final_release.py"
mkdir -p "$work"
# Reuse the precise nominal cuts and event exports named in the note's provenance.
if [[ ! -e "$work/channel_selection" && ! -L "$work/channel_selection" ]]; then
    ln -s "$baseline/channel_selection" "$work/channel_selection"
fi
test "$work/channel_selection" -ef "$baseline/channel_selection"

export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
case ${2:-full} in
full)
    python3 "$analysis/run_relaxed_analysis.py" --stage dilution --output-root "$work" --review-output "$review" --workers "$workers"
    python3 "$analysis/run_relaxed_analysis.py" --stage asymmetry --output-root "$work" --review-output "$review" --workers "$workers"
    python3 "$studies/run_final_release.py" --source "$work" --output "$release" --workers "$workers" --loose-input-root "$campaign/root" --exclusivity-work "$work/exclusivity_variations"
    python3 "$studies/channel_selection_summary.py" --release "$release"
    python3 "$studies/fixed_uu_systematic.py" --source "$work" --release "$release" --workers "$workers"
    ;;
--resume-fixed-uu-plots)
    ;;
*)
    echo "Usage: bash $0 [workers] [--resume-fixed-uu-plots]" >&2
    exit 2
    ;;
esac
python3 "$studies/plot_fixed_uu_systematic.py" "$release/internal/fit_model/fixed_uu_systematic_fits.json" "$release/provenance.json" "$release/internal/fit_model"
python3 "$studies/single_spin_offsets.py" --source "$work" --output "$release" --workers "$workers"
python3 "$studies/single_spin_offsets.py" --source "$work" --output "$release" --workers "$workers" --split-fa22
python3 "$studies/rgb_period_consistency.py" --release "$release" --fit-directory "$work/asymmetry_extraction"
python3 "$studies/trento_core_tail.py" --source "$work" --output "$release" --workers "$workers"
python3 "$studies/missing_mass_shoulder.py" --source "$work" --output "$release" --workers "$workers"
python3 "$studies/carbon_subtracted_bsa.py" --source "$work" --output "$release" --workers "$workers"
python3 "$studies/carbon_subtraction_mass.py" --source "$work" --output "$release" --loose --cut-flow --workers "$workers"
python3 "$analysis/export_review.py" --source "$work" --destination "$review"
