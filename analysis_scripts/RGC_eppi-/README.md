# Exclusive e′pπ− analysis

Start with the 19 loose ROOT files listed in [the dataset registry](imports/datasets.json).
Each contains a `PhysicsEvents` tree. The analysis runs channel selection, dilution
and the nominal asymmetry fit in that order.

## Run on ifarm

From the repository root:

```bash
python3 analysis_scripts/RGC_eppi-/run_analysis.py \
  --input-root /work/clas12/thayward/CLAS12_exclusive/eppi-/data/pass2/data/eppi-/ \
  --output-root /work/clas12/thayward/CLAS12_exclusive/eppi-/analysis/nominal \
  --workers 6
```

Add `--stage selection` to stop after channel selection. To run just dilution or
the asymmetry fit, use `--stage dilution` or `--stage asymmetry` with the same
output directory. Those stages read the products already in that directory.
Use `--dry-run` to print the commands. Use a fresh output directory for a clean
rerun.

| Stage | Main outputs under the output directory |
| --- | --- |
| Channel selection | `channel_selection/nominal_cuts.json`, `channel_selection/selected/` and `channel_selection/selected_inputs.json` |
| Dilution | `dilution_factor/joint_period_method1.json` |
| Asymmetry fit | `asymmetry_extraction/ratios.csv` and `asymmetry_extraction/fit_summary.json` |

Selection calibrates exclusivity windows from the production D₂ and ND₃ samples
and applies them to the full registry, including auxiliary targets needed by
dilution. The nominal fit uses fixed-zero unpolarized cosine terms. Dilution
and fitting read the run information in `imports/clas12_run_info_ND3_source.csv`
unless you specify `--run-info`.

Python dependencies are numpy, scipy, uproot 5, matplotlib and iminuit.
Use one process per output directory.

## Channel selection

The selector fits exclusivity windows in the analysis bins and applies them
after the detector, fiducial and DIS requirements. The pion must be in the
forward detector. The proton may be in the forward or central detector.
RGB fall 2019 requires Q² > 1.5 GeV². The other periods require Q² ≥ 1 GeV².
The selected trees preserve the input branches and add the bin ID and
exclusivity quantities used downstream. Counts refer to candidate combinations.

The proton is `p1`, the pion is `p2` and the production azimuth is `phi2`.
The selection bins in `x` and `-tprime`. Only RGC ND₃ carries target polarization.
See the [channel-selection README](channel_selection/README.md) for the
calibration details.

Use the selection script to check progress or run a full audit:

```bash
python3 analysis_scripts/RGC_eppi-/channel_selection/run_channel_selection.py \
  --output /work/clas12/thayward/CLAS12_exclusive/eppi-/analysis/nominal/channel_selection \
  --status
```

Replace `--status` with `--audit` to check the completed selected ROOT files.

## Preliminary-release studies

The commands below describe the earlier study and release workflow.
The nominal entry point above runs the three extraction stages.

### Three-bin target-sector study

After the nominal relaxed run, use
`asymmetry_extraction/three_bin_study/run_three_bin_study.py --source /volatile/clas12/thayward/eppi-/loose/full_20261124/analysis --workers 12`
with Python. This recomputes dilution in 12 bins and compares free LL cosφ with
BM stage-2 and stage-3 fixed inputs. The six-bin LU result is retained. See the
study README for assumptions, outputs and the compact home review archive.

### Conference preliminary release

After the nominal and three-bin studies finish, run
`python3 analysis_scripts/RGC_eppi-/preliminary_release/run_release.py --source /volatile/clas12/thayward/eppi-/loose/full_20261124/analysis --workers 12`.
This builds the fine-LU/three-bin-UL release, adds individual RGC period checks,
and writes `review_preliminary_release.tar.gz` in the home checkout. It reuses
existing combined fits. See `preliminary_release/README.md` for the full contents
and the subsequent Overleaf/theory refresh. No LL result plots enter the release.
