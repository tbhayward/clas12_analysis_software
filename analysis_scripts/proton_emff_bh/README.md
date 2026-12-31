# Proton EMFFs from Bethe–Heitler dominated electroproduction

## Current manuscript results (Step 81)

Use the **four-bin Georges release** under `output/confirmed/`. All material below the reproduction guide is a historical record. The archived five-bin tables and original numerical freeze are preserved. Running the original import alone does not produce the manuscript inputs.

Start with the six original data.csv tables, combined/gk16_points.csv and combined/case_intervals.csv under output/. The last file supplies only a historical interval comparator. The source workbook is import/E12-06-114.xlsx. Work from this directory on a fresh copy. The numerical freeze refuses to overwrite an existing draft_v1. The two source model production runs do not need repeating.

~~~sh
python3 -B proton_emff.py --prepare-release
python3 -B proton_emff.py --order-controls
python3 -B proton_emff.py --expanded-grid
python3 -B proton_emff.py --radius-calibration
python3 -B proton_emff.py --scan-intervals
python3 -B proton_emff.py --contamination-replicas
python3 -B proton_emff.py --hall-replicas
python3 -B proton_emff.py --form-directions
python3 -B proton_emff.py --gof
python3 -B proton_emff.py --hall-gain
python3 -B proton_emff.py --covariance
python3 -B proton_emff.py --coherent
python3 -B proton_emff.py --threshold-study
python3 -B proton_emff.py --final-checks
python3 -B proton_emff.py --low-t-pilot alvarado_v9_tables.txt
python3 -B proton_emff.py --freeze-draft
python3 -B proton_emff.py --average-calibration
python3 -B proton_emff.py --average-cuts
python3 -B proton_emff.py --average-checks alvarado_v9_tables.txt
python3 -B manuscript/template/figures/plot.py
~~~

The prospective low-transfer study alone needs the private Alvarado v9 table extraction. Use its local path in both commands above. Keep this projection internal until cleared. The plot driver requires the separate manuscript checkout. Numerical tables for the draft are under output/confirmed/combined/, including final_checks/ and draft_v1/. Step 81 of AUDIT.md supersedes the single electric fit in the Step 80 freeze. On a completed Step 80 checkout run just the final four commands. The new paired estimates, calibration and sensitivity checks are under output/confirmed/combined/average/. Use the original magnetic and finite-transfer results. The draft_v1 manifest and its code hash describe the earlier freeze.

## Historical analysis

Run `python3 proton_emff.py` here. Steps 1–6 cover the Jo 2015 audit, BH decomposition, cancellation and Moradi dipole benchmark. Step 7 adds Defurne 2015 and compares joint contours at the 5% net cut.

- `output/jo2015/` contains data.csv, moradi_dipole.csv and five PNGs.
- `output/defurne2015/` contains data.csv and two PNGs. KinX reuses Kin events.
- `output/combined/dipole_5pct.csv` and the matching PNG compare Jo with the primary and alternate Hall A selections separately.
- Step 8 adds the Hall A 2017 and CLAS 2018 tables and coverage plots under `output/defurne2017/` and `output/saylor2018/`. The 6 GeV era dipole scan is in `output/combined/saylor_scan.csv` and `saylor_scan.png`. The CSV includes separate controls for Saylor exclusion, normalization and two influential rows.
- Step 9 reads the local Georges and Lee releases. See `output/georges2022/`, `output/lee2026/` and the combined `cases_5pct.csv`, `jlab12_5pct.csv` and `jlab12_5pct.png` under `output/combined/`. The six-experiment benchmark uses restricted Saylor, Kin2/3 and fixed Georges normalization. Separate rows test a free Georges scale and Saylor exclusion.
- Steps 10–13 fit noiseless Kelly BH targets with the six-experiment weights. Compare Dirac/Pauli dipole and P-pole fits with Sachs P-pole, CF2 and IP2. See `output/combined/kelly_closure.csv` (one row per model) and `kelly_closure.png`.
- Steps 14–15 vary electric and magnetic shapes independently at fixed 0.85 fm radii. See `output/combined/curvature_closure.csv` and `curvature_closure.png`. Asterisks flag limiting fits. Equal truth_E and truth_M recover Step 14.
- Step 16 compares Kelly, AMT, Bernauer and Ye at their original slopes and at a common 0.85 fm. See `output/combined/elastic_shapes.csv` and `elastic_shapes.png`.
- Step 17 holds both radii and curvatures fixed. In output/combined/higher_orders.csv and higher_orders.png the electric and magnetic inputs give B, which changes cubic and higher terms.
- Step 18 scans five upper |t| cuts for Kelly and both synthetic grids. See output/combined/cutoff_scan.csv and cutoff_scan.png. Only Kelly rows carry local error estimates where reliable.
- Step 19 runs with `python3 proton_emff.py --replicas`. Adds 200 paired Kelly experiments with four shared scales. See output/combined/kelly_replicas.csv, kelly_summary.csv and kelly_replicas.png. Default runs skip this study and leave those files untouched.
- Step 20 runs with `python3 proton_emff.py --paired`. Use paired_replicas.csv, paired_summary.csv and paired_replicas.png in output/combined for the four-input comparison. This study uses Jo and Saylor 5% scales. Steps 1–19 retain the historical treatment.
- Steps 21–23 run with `python3 proton_emff.py --mixed`. Uses all nine Sachs pairs (electric/magnetic), the Step 20 paired draws and the full range. The mixed tables contain Kelly, AMT, Bernauer and Ye at native radii and all nine synthetic inputs. Filter truth starting with BE= for the six unequal inputs. Saylor retains only |t| ≥ 0.343 GeV² from Step 8 onward. See output/combined/mixed_replicas.csv, mixed_summary.csv and mixed_replicas.png.
- Steps 24–25 run by default. Compare orders two through four in consecutive triples, one channel at a time on noiseless native inputs in output/combined/order_study.csv. The error columns are local Hessian estimates and are blank for flagged fits.
- Step 26 extends the default triples to CF, IP and ordinary P. Run `python3 proton_emff.py --orders` for 200 paired draws per empirical input (four local workers). See `output/combined/orders_replicas.csv` for coefficients, pulls, failures and form-factor errors. Use `orders_summary.csv` and `orders_replicas.png` for comparisons. Within each triple, paired columns use only IDs with three valid fits. See the audit for denominators and endpoint flags.
- Step 27 runs with `python3 proton_emff.py --order-cuts`. Compare CF2–3, IP2–3 and P2–4 at five upper limits in `output/combined/order_cuts_summary.csv`, `order_cuts_replicas.csv` and `order_cuts_replicas.png`. Pair IDs across all orders and cuts within a sequence. Score form factors on the same 31 low-|t| points. This command regenerates the full scan, including the full-range fits.
- Step 28 runs by default. See `output/combined/z_study.csv` and `z_study.png` for simultaneous noiseless bounded z fits. Compare order and Gaussian width separately. The `free_slope` control omits both first-coefficient penalties. See AUDIT.md for references, normalization and verification.
- Step 29 runs with `python3 proton_emff.py --z-replicas`. See `output/combined/z_replicas.csv` for all 4,000 attempts and `z_summary.csv` for all-valid RMSE and common-ID metrics. See AUDIT.md for the matched comparison with earlier estimators.
- Step 30 runs with `python3 proton_emff.py --selection` using the saved mixed and orders replica files. From scratch run `python3 proton_emff.py --mixed --orders --selection`. Under `output/combined/`, filter `selection.csv` on shortlist for each objective. See `selection.png` for pooled errors and `selection_ip3.csv` for the missing synthetic fits.
- Step 31 runs with `python3 proton_emff.py --electric-weights` after Step 30. See `output/combined/electric_weights.csv`, `electric_weights.png` and `electric_validation.csv`. Learn four rules on the original draws. Test on independent noise, omitted inputs and the opposite generating group.
- Step 32 runs with `python3 proton_emff.py --magnetic-weights` after `--mixed`. See `output/combined/magnetic_weights.csv`, `magnetic_weights.png` and `magnetic_validation.csv`. Compare the same four rules plus equal weight per magnetic family.
- Step 33 runs with `python3 proton_emff.py --matched-magnetic`. Compare native and 0.85 fm magnetic slopes on common support, including a joint Bernauer and Ye holdout. See `output/combined/matched_replicas.csv`, `matched_weights.csv` and `matched_weights.png`. Electric equal and joint weighting remain under review.
- Step 34 runs with `python3 proton_emff.py --fixed-electric`. Generate Kelly GE and four magnetic shapes at 0.85 fm, then fit both channels. Compare all four against the three global fits in `output/combined/fixed_e_weights.csv`, `fixed_e_weights.png` and `fixed_e_replicas.csv`.
- Step 35 runs with `python3 proton_emff.py --envelope`. Cross three electric and three magnetic shapes at nine radius pairs plus the 0.85 fm control. See `output/combined/envelope_fits.csv`, `envelope_coverage.csv`, `envelope.png` and `envelope_bias.png`. Exclude the control from the 81-scenario RMS bias.
- Step 36 runs with `python3 proton_emff.py --envelope-replicas`. Use 200 paired draws on the 81 primary scenarios. See `output/combined/envelope_summary.csv`, `envelope_replicas.png` and `envelope_replicas.csv`. Check n_error separately from valid for IP3/P-pole.
- Step 37 runs with `python3 proton_emff.py --envelope-weights` after Steps 31, 32 and 36. Hold out whole shape pairs and validate both radii on 200 fresh draws. See `output/combined/envelope_weights.csv`, `envelope_weights.png` and `envelope_validation.csv`. The Held out rows pool nine separately trained folds.
- Step 38 runs with `python3 proton_emff.py --coverage` using saved Step 36 and 37 tables and the elastic validation draws. No fits are repeated. See `output/combined/interval_coverage.csv` and `interval_coverage.png`. The updated Step 37 export includes the two local fit errors needed for HESSE coverage.
- Step 39 extends the same `--coverage` run and files with equal-tail, shortest pooled and shortest common intervals. Use [estimate − minus_fm, estimate + plus_fm] for asymmetric limits. See AUDIT.md for per-input versus average coverage.
- Steps 40–41 run `python3 proton_emff.py --radii` after Steps 36–37. With unchanged inputs and existing Lee and Saylor omission replicas, use `python3 proton_emff.py --reuse-omissions` instead. In output/combined/radii.csv select primary=True. Omission shifts are reduced minus full. Method A offsets are minus_fm and plus_fm. In radius_checks.csv filter held_out=False for fit contributions. See AUDIT.md for calibration limits.
- Step 42 runs `python3 proton_emff.py --consistency` without replica prerequisites. See output/combined/consistency.csv and consistency.png for held-out CLAS ratios. For the separate case fits in case_radii.csv, select primary=True and scope=All. A+B excludes mixed points. See AUDIT.md before interpreting the slopes.
- Step 43 runs `python3 proton_emff.py --case-replicas` after Steps 36–37 and includes Step 42. Use `python3 proton_emff.py --case-summary` to rescore saved draws. Read case_intervals.csv and case_changes.csv. The Lee-only net fits are in case_radii.csv with scope=Lee. Inspect boundary flags and Step 43 of AUDIT.md before quoting slopes.
- Step 44 runs `python3 proton_emff.py --jo-influence` (mixed Jo rows and selection sensitivity) and `python3 proton_emff.py --local-coverage` (500 fresh draws with frozen Step 43 offsets). See [the standalone Saylor note](Saylor_note.html) and AUDIT.md for interpretation.
- Step 45 runs `python3 proton_emff.py --form-factors --elastic-selection --wide-coverage` after Steps 43–44. Each option works independently. Use form_factors.csv for IP2/CF2 evaluations and form_factor_fits.csv for the joint covariance. See AUDIT.md before interpreting high-|t| values or local uncertainties.
- Step 46 runs `python3 proton_emff.py --pointwise` from envelope_replicas.csv, pointwise_draws.csv.gz and form_factors.csv in output/combined. Keep the compressed coefficients for reproducibility. See pointwise.csv and pointwise.png for recovery and coverage. Intervals are conditional on the simulation.
- Step 47 runs `python3 proton_emff.py --compare-forms` for the seven full-data fits and their paired validation. Uses envelope_replicas.csv and the expanded pointwise_draws.csv.gz. See output/combined/form_comparison.csv and form_comparison.png. The two reporting regions use the same full-range fits.
- Step 48 runs `python3 proton_emff.py --profile-forms` to refit Full and profile IP2/CF2. See form_profiles and form_contours (CSV and PNG) in output/combined. Nominal pointwise levels await replica validation.
- Step 49 runs `python3 proton_emff.py --profile-coverage` with the Step 47 archive. In output/combined, profile_tests.csv.gz contains individual Δχ² tests and profile_coverage.csv contains both levels and paired Monte Carlo errors. profile_coverage.png shows the lower nominal level.
- Step 50 runs `python3 proton_emff.py --wide-profile-coverage` with pointwise_draws.csv.gz and form_factors.csv in output/combined. See wide_profile_tests.csv.gz for the individual tests and wide_profile_coverage.csv and .png for the results on 144 paired synthetic inputs.
- Step 51 runs `python3 proton_emff.py --contamination` for the noiseless Kelly and KM15 component tests. In output/combined see contamination_fits.csv, contamination_curves.csv and contamination.png. Read EP minus BH on each fixed selection.
- Step 52 runs `python3 proton_emff.py --fixed-models` on the unchanged KM15 masks. See fixed_points.csv, fixed_scores.csv, fixed_fits.csv, fixed_curves.csv and fixed_models.png in output/combined. Optional PARTONS commands below.
- Step 53 runs `python3 proton_emff.py --lee-disagreement` using the Step 52 cache. See output/combined/lee_disagreement.csv and lee_disagreement.png.
- Step 54 runs `python3 proton_emff.py --universality` using the six saved data.csv tables and Step 45 Full fit. See output/combined/universality_points.csv, universality.csv and universality.png.

See [AUDIT.md](AUDIT.md) for the independent review record and open PRC checks. Continue adding steps to this one script.

## Historical analysis

[REVIEW.md](REVIEW.md) and the remaining instructions describe the previous extraction. The original DVCS scripts stay in place for build_note.py, compare_world_dvcs_cross_sections.py and diagnose_mean_kinematics_and_world_overlap.py. The high-luminosity projection has its own driver. Do not mix changes to either copy into this analysis without a diff.

## Provenance and inputs

Copied from analysis_scripts/dvcs_cross_section/external_scripts at parent HEAD ecbde7c074c356ab0d79f7def22231bcc17cb141. The extractor's published Lee input now resolves inside import/ using the authoritative ../imports version. The evaluator is unchanged. The file header and several opt-in flags describe older workflows. Read run_published_default and run_unified_km15_final_analysis. The ordinary invocation loads six datasets, exports five for PARTONS and handles Saylor directly. The final nominal fit uses all six with restricted Saylor and free Georges normalization.

Local loader test with Python 3.12, numpy 2.0.1, pandas 2.2.3, matplotlib 3.10.1, iminuit 2.30.1, gepard 0.9.10 and scipy 1.15.2. These versions describe the test environment, not a reconstruction of the September environment.

| Input | Loaded | Selected |
|---|---:|---:|
| Gepard 98 Jo | 1933 | 516 |
| Gepard 107,108,112,113 Defurne 2015 | 468 | 72 |
| Gepard 129–134 Defurne 2017 | 450 | 81 |
| import/saylor_CLAS6.txt | 3007 | 142 of 579 after the additional cut |
| import/E12-06-114.xlsx Georges | 1080 | 138 |
| import/clasdb_E214M1.txt Lee | 1312 | 253 |

PRad has 71 rows in import/prad_normalized_ge.csv. A1 and YAHL18 are embedded. The original neutron and pass-2 branches remain dormant. Their separate inputs are outside this project. The local ignored archive preserves the September 5 code, ZIPs and six-sample KM15 coefficients. It is unnecessary for a fresh analysis. Do not treat two-replica outputs as final.

## Overleaf

The ignored manuscript/ is an independent clone of [the project](https://www.overleaf.com/project/6a9ae98e5f1955df2f0499a3) tracking origin/main. Its initial revision 39745089044ce4fe551781eb2858dde8b3dc32b5 matched all 14 files in the ZIP including the pre-existing PDF. From the analysis directory, check for local edits before pulling.

```sh
git -C manuscript status -sb
git -C manuscript pull --ff-only
git -C manuscript diff
```

After an explicitly approved manuscript commit and push authorization, the publishing command is `git -C manuscript push origin main`. If histories diverge, inspect both versions. Never force-push. A fresh parent checkout omits the clone. Restore it with `git clone https://git@git.overleaf.com/6a9ae98e5f1955df2f0499a3 manuscript`. Use the [Overleaf Git token workflow](https://docs.overleaf.com/integrations-and-add-ons/git-integration-and-github-synchronization/git-integration/git-integration-authentication-tokens) if prompted.

## ifarm reproduction (tcsh)

User-run only, after the new files are present in the usual checkout and the analysis environment is active. Run on allocated resources. The following reproduces the existing method for validation. It does not address the issues in REVIEW.md. Use a new output path for every configuration. Check that the five-sample table matches source rows, beam energy and kinematics before reuse.

```tcsh
cd ~/clas12_analysis_software/analysis_scripts/proton_emff_bh
set work = /work/clas12/thayward/CLAS12_exclusive/proton_emff_bh
set run = "$work/check01"
set table = /work/clas12/thayward/CLAS12_exclusive/dvcs/model_predictions/bh_model_selection_all_points.csv
python3 -c "import numpy, pandas, matplotlib, iminuit, gepard"
ls -lh "$table"
```

If the existing table is present and compatible, use it directly in the last command below. Otherwise regenerate it with Apptainer, the PARTONS project at /work/clas12/thayward/partons/partons-example and its bin/PARTONS_example. The SIF location below assumes it was in the former launch directory. Verify that location before running. The standard five-sample export is intentional.

```tcsh
set sif = ~/clas12_analysis_software/analysis_scripts/dvcs_cross_section/external_scripts/partons_v4.sif
ls -lh "$sif" /work/clas12/thayward/partons/partons-example/bin/PARTONS_example
python3 extract_emff_from_dvcs_bh.py --outdir "$run" --workers 4
python3 evaluate_bh_model_selection.py --kinematics-cache "$run/bh_model_selection/bh_model_kinematics.csv" --outdir "$work/model_predictions" --partons-sif "$sif" --run-partons
set table = "$work/model_predictions/bh_model_selection_all_points.csv"
```

For the validation run use the selected table and check the counts above. The default pilot can eliminate families, so retain its logs. These are pilot statistics only.

```tcsh
python3 extract_emff_from_dvcs_bh.py --outdir "$run" --bh-model-selection-results "$table" --run-final-model-analysis --run-radius-bias-study --radius-bias-extended-truths --radius-bias-replicas 50 --threshold-correlation-replicas 100 --workers 4 --radius-bias-workers 4
```

Inspect final_analysis/diagnostics under the run directory. Record the environment, input hashes, model table, seed, attempted and accepted counts, configuration and Git revisions. Never use output paths shared with the DVCS study.

## Step 66 — numerical freeze for the first draft

Start in [output/combined/draft_v1](output/combined/draft_v1). Use these prescription A results in place of the historical Step 48 profiles. The paired comparison always means Full minus Without Lee. The audit gives the equations, model qualifications, validation and a manuscript table.

Run `python3 proton_emff.py --freeze-draft` locally in a clean output tree after preparing the six dataset data.csv tables and the Step 52-series gk16_points.csv, Step 59 radius_calibration_draws.csv.gz, Step 60 contamination_replicas.csv and Step 65 form_directions.csv under output/combined. Use the same input versions throughout. The script recomputes the reduced samples, reuses the Full replica tables and profiles both experimental fits. It refuses to overwrite draft_v1. For a replay preserve that folder separately first. As with other output, this local snapshot is Git-ignored.

| File in draft_v1 | Use |
|---|---|
| radii.csv, calibration.csv | Central values, χ², degrees of freedom, local widths and signed-error interval calibration. Use Studentized for the nominal conditional interval. |
| fit_parameters.csv, normalizations.csv | Shape coefficients and upper covariance triangles, counts and fitted scale factors for each experiment. Blank fields belong to the other family. |
| form_profiles.csv and .png | Physical GE and GM and normalized ratio at 81 transfers. The PNG upper middle panel divides GM by μp. |
| form_contours.csv and .png | Joint nominal 68.27% and 95% profiles at six transfers. CSV coordinates are physical. The PNG origin is Full for both samples. |
| directions.csv | Fixed Step 65 fractional axes and conditional profile limits in percentage points. |
| sensitivity.csv, synthetic_lee.csv | Paired Kelly injections and synthetic pure-BH checks of the observed Lee shifts. |
| manifest.json | SHA-256 of the script, ten inputs relative to output/, and eleven products relative to draft_v1/, plus software versions. |

## Step 65 — best constrained form-factor combination and revised low-transfer pilot

Run `python3 proton_emff.py --form-directions` locally after Step 62. With the same six input tables, the saved hall_fits.csv supplies the paired comparisons. Start with output/combined/form_directions.png, then form_directions.csv. The axes are frozen using the expected Full covariance under Kelly. The reported intervals are conditional pointwise profiles. See [Step 65 in AUDIT.md](AUDIT.md#step-65--sachs-directions-and-projected-statistics).

For the separate v9 projection, use the private supplemental PDF locally. Use Poppler layout text, which keeps each measurement on one line. The original CSV pilot still works independently.

`/Users/tbhayward/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/poppler/bin/pdftotext -layout "/Users/tbhayward/Desktop/PRL_Draft_AND_Supplemental.pdf-7030463-2026-12-14-v9.pdf" /private/tmp/alvarado_v9_layout.txt`

`python3 proton_emff.py --low-t-pilot /private/tmp/alvarado_v9_layout.txt`

Read projected_stats.csv and projected_radii.csv in output/combined. Stat fractions are dimensionless. The reference with added = 0 uses only existing measurements. Positive added counts denote simulations. The draft inputs and projected measurements do not enter the experimental extraction.

## Step 64 — rerank the Saylor scans inside each replica

Run `python3 proton_emff.py --scan-replicas` locally with the Step 62 inputs. Three workers rerun the same paired experiments. Each ranks single scans by cost decrease and jointly refits the two leaders. In output/combined/scan_replicas.csv the S columns are individual cost decreases. The drop columns are the new fit after omitting both. The data row has replica −1. See scan_replicas.png and [Step 64 in AUDIT.md](AUDIT.md#step-64--saylor-scan-search).

Optional design exercise from the same directory in the analysis checkout, using bin centers from the sibling project.

`python3 proton_emff.py --low-t-pilot ../dvcs_cross_section/imports/sebastian_tableII_binning.csv`

In output/combined/low_t_pilot.csv group signed errors by source, channel, added and scale (blank for the reference). Use the square root of mean squared error. This is an illustrative future cross-section design. No measured asymmetries enter.

## Step 63 — Saylor Case B and Hall A settings

Run `python3 proton_emff.py --setting-influence` locally with the six saved data.csv files. This uses experimental cross sections and the Step 62 fit. It leaves the nominal selection unchanged.

In output/combined, open setting_influence.png. In setting_influence.csv filter selection = Full, then sort one side and level at a time by drop_cost or drop_gap50. Positive values mean the statistic fell after refitting. The dataset_B level removes only Case B. The Without Saylor baseline removes all 142 Saylor rows. Match omitted IDs to exact or block in setting_rows.csv for the original angles and residuals. See [Step 63 in AUDIT.md](AUDIT.md#step-63--saylor-case-b-and-hall-a-settings) for the scan definitions, joint omissions and checks.

## Step 62 — paired calibration of CLAS and Hall A differences

Run `python3 proton_emff.py --hall-replicas` locally. Requires the six saved data.csv files and output/combined/gk16_points.csv. Uses the Step 60 seed and prescription A. All draws are generated before any rows are removed. No farm run or stored replica files are required.

Under output/combined, start with hall_replicas.png. In hall_summary.csv compare statistic = cost and gap_0.50. Each row has 200 draws. ge_with_cost_n counts simultaneous upper-tail hits. In hall_contrasts.csv match rows by source and replica. Saylor change is Full minus Without Saylor. hall_fits.csv stores the individual fits, alternate solutions and electric boundary flags. See [Step 62 in AUDIT.md](AUDIT.md#step-62--calibrating-the-clas-and-hall-a-disagreement) before interpreting the counts.

## Step 61 — which measurements move the form-factor ratio?

Run `python3 proton_emff.py --ratio-influence` locally with the six saved data.csv tables. Under prescription A this refits IP2/CF2 to the data and noiseless Kelly BH on each subset. No replica or PARTONS files are required.

In output/combined open ratio_influence.png, then filter ratio_influence.csv to t_abs = 0.50 for the main comparison. ratio_data_pct and ratio_control_pct are deviations from exact Kelly. shift_pp is the data change from Full in percentage points. delta_chi2 fixes only the ratio to Kelly at that transfer. Use ratio_influence_fits.csv for whole-curve comparisons and scale pulls. See [Step 61 in AUDIT.md](AUDIT.md#step-61--which-measurements-move-the-form-factor-ratio) for the shared-bin tests and limitations.

## Step 60 — paired contamination tests with Kelly

Run `python3 proton_emff.py --contamination-replicas` locally with the six saved data.csv files, output/combined/gk16_points.csv and output/combined/radius_calibration.csv from Step 59. Reuse 200 prescription A draws on all 1,176 KM15-selected rows. Fit pure BH to each of three sources (BH, KM15 total, GK16 total). Only the injected signal changes. No new PARTONS run.

Under output/combined start with contamination_replicas.png and contamination_forms.png. Use contamination_summary.csv for radii and frozen interval coverage, contamination_forms.csv for pointwise deviations from Kelly, and contamination_replicas.csv for coefficients and noise IDs. Pair by channel and replica. See [Step 60 in the review record](AUDIT.md#step-60--can-coherent-contamination-explain-the-experimental-fits) for units and limitations.

## Step 59 — recalibrate asymmetric radius intervals

Run `python3 proton_emff.py --radius-calibration` locally with the six saved data.csv files and output/combined/case_intervals.csv from Step 43. Eight local workers fit the two primary estimators with prescription A. The 144 calibration configurations use 200 shared draws each. Two separate checks use fresh noise at the Step 44 radius pair and above the grid. No PARTONS input is required.

In output/combined, radius_calibration.png compares coverage. In radius_calibration.csv, filter split to Grid, Held shape, Local or Upper. The data endpoints use the full calibration and repeat across splits. radius_calibration_cells.csv gives the individual truth configurations. radius_calibration_draws.csv.gz keeps both fits and replica IDs. See Step 59 in [AUDIT.md](AUDIT.md) for definitions, limitations and signs. These pure-BH checks do not establish a total uncertainty.

## Step 58 — paired normalization replicas

Run `python3 proton_emff.py --normalization-replicas` locally with the six saved data.csv tables. No Step 57 outputs or PARTONS files are needed. The 200 Kelly draws are paired across the two Georges assumptions and all five fits. Prescription A (1.6%) is the working baseline. The earlier steps and saved products retain their recorded assumptions.

In output/combined, use normalization_pairing.png to follow individual draws and normalization_replicas.png to compare RMSE and local coverage. In normalization_summary.csv filter both source (generated) and mode (fitted) to `Georges 1.6%` for the matched baseline. Radius errors are in fm. Form-factor errors are relative percentages at six |t| values. Use normalization_replicas.csv for the fitted coefficients, draw IDs and competing solutions. Read Step 58 in [AUDIT.md](AUDIT.md) before interpreting these conditional uncertainties.

## Step 57 — normalization response and measured radius profiles

```sh
python3 proton_emff.py --normalization
```

Local only. Requires the six saved experiment data.csv tables and import/E12-06-114.xlsx. Uses the existing 1,176 KM15 rows. In output/combined, normalization_scan.csv and .png vary the common cross-section scale of pure Kelly BH. normalization_fits.csv holds measured best fits, including the Georges checks. normalization_contours.csv and .png give joint profiled thresholds. The scale multiplies theory. See AUDIT.md for the optional Georges variance assignments, the meaning of each field and the unresolved covariance question. Earlier fit products and selections stay unchanged.

## Paired GK16 production after the Lee pilot

Use the tracked output/combined/fixed_points.csv on both machines. Run inside tmux on ifarm2401 after pulling. Use a fresh output directory. Omit --run-partons for XML preparation only, using a separate directory.

```tcsh
cd ~/clas12_analysis_software/analysis_scripts/proton_emff_bh && python3 -u evaluate_bh_model_selection.py --gk16-production --kinematics-cache output/combined/fixed_points.csv --partons-sif ~/clas12_analysis_software/analysis_scripts/dvcs_cross_section/external_scripts/partons_v4.sif --outdir /work/clas12/thayward/CLAS12_exclusive/bh52/gk16_full --run-partons
```

Expect 16 sequential logs, eight default and eight with both tolerances set to 1e-7. Each batch has a 600 s limit. On failure inspect the last log and any gk16.partial.zip. Use only the complete gk16.zip on the Mac.

```sh
cd ~/Documents/Research.nosync/clas12_analysis_software/analysis_scripts/proton_emff_bh && scp ifarm2401:/work/clas12/thayward/CLAS12_exclusive/bh52/gk16_full/gk16.zip output/combined/
python3 proton_emff.py --gk16-production output/combined/gk16.zip
```

The command writes gk16_cffs.csv and gk16_points.csv in output/combined. With the six saved experiment data.csv files it also restores the KM15 decomposition, writes gk16_scores.csv and gk16_cancellation.png and reports Lee residuals. It also scans the Lee scale prior and runs the paired noiseless study, producing gk16_fits.csv, gk16_curves.csv and gk16_bias.png. For Step 55 filter injected to none (pure BH) or all. For Step 56 filter case to Full, then injected names the rows receiving D+I, with all 1176 rows retained. For example, case CLAS with injected all drops Hall A, whereas case Full with injected CLAS keeps Hall A as BH. See gk16_sources.png and the separate normalization sensitivity table gk16_normalization.csv. Read the radius from the column matching channel. shift_fm and relative_shift compare with the same-selection pure-BH fit. Multiply relative_shift by 100 for percent. See AUDIT.md for the overlap and scale conventions. No nominal points change. The older pilot and full EP commands below are separate studies.

## CFF-only validation on the original twelve Lee points

After pushing and pulling on development, run inside the ifarm2401 tmux session. This reads the prior scan and writes a new directory. For a repeat, choose a fresh directory and adjust the retrieval path too. Omitting --run-partons writes XML only.

```tcsh
cd ~/clas12_analysis_software/analysis_scripts/proton_emff_bh && python3 -u evaluate_bh_model_selection.py --cff-check /work/clas12/thayward/CLAS12_exclusive/bh52/results/phi_mapping_validation/clas12/scan_points.csv --kinematics-cache output/combined/fixed_points.csv --partons-sif ~/clas12_analysis_software/analysis_scripts/dvcs_cross_section/external_scripts/partons_v4.sif --outdir /work/clas12/thayward/CLAS12_exclusive/bh52/cff12 --run-partons
```

From the Mac, retrieve the two raw logs, XML inputs and point map together.

```sh
cd ~/Documents/Research.nosync/clas12_analysis_software/analysis_scripts/proton_emff_bh && scp ifarm2401:/work/clas12/thayward/CLAS12_exclusive/bh52/cff12/cff_check.zip output/combined/
```

Review the actual returned components and warnings before using them. The legacy full EP command below is a different study.

Local check after retrieval: `python3 proton_emff.py --cff-pilot output/combined/cff_check.zip`. Requires fixed_points.csv and the Lee release. The provisional results are output/combined/cff_pilot.csv and cff_pilot.png. See the audit for integration warnings and follow-up checks.

## CFF tolerance check on the same 12 Lee points

Run on ifarm2401 in tcsh after updating the checkout. Use a new output directory for any repeats. GK16 runs first, then VGG99. Each invocation is serial with a ten-minute limit. No production scan.

```tcsh
cd ~/clas12_analysis_software/analysis_scripts/proton_emff_bh && python3 -u evaluate_bh_model_selection.py --cff-check /work/clas12/thayward/CLAS12_exclusive/bh52/results/phi_mapping_validation/clas12/scan_points.csv --cff-stability --kinematics-cache output/combined/fixed_points.csv --partons-sif ~/clas12_analysis_software/analysis_scripts/dvcs_cross_section/external_scripts/partons_v4.sif --outdir /work/clas12/thayward/CLAS12_exclusive/bh52/cff12_stability --run-partons
```

On the Mac retrieve the archive even if the diagnostic VGG99 runs failed. Keep the default cff_check.zip.

```sh
cd ~/Documents/Research.nosync/clas12_analysis_software/analysis_scripts/proton_emff_bh && scp ifarm2401:/work/clas12/thayward/CLAS12_exclusive/bh52/cff12_stability/cff_stability.zip output/combined/
python3 proton_emff.py --cff-pilot output/combined/cff_check.zip --cff-stability output/combined/cff_stability.zip
```

See the GK16 production readiness section of AUDIT.md for the returned scan. In output/combined/cff_stability.csv, ep_change_pct is the relative EP change in percent and margin_pp is the baseline distance to the cut in percentage points. Identical outputs may indicate ignored XML parameters.

## PARTONS BH check before production

Place phi_mapping_pointwise.csv from the CLAS12 angle scan beside output/combined/fixed_points.csv and run `python3 proton_emff.py --partons-bh-check`. See output/combined/partons_bh_check.csv and the audit following Step 54. Full Step 52 injection still requires the same Kelly BH. The present scan fails that test.

## Step 52 optional PARTONS comparison

No Git pull needed. The two inputs are local. On ifarm (tcsh) create a fresh directory and check the assumed container and executable paths. If the directory exists choose a fresh name throughout.

```tcsh
mkdir /work/clas12/thayward/CLAS12_exclusive/bh52 && ls -lh ~/clas12_analysis_software/analysis_scripts/dvcs_cross_section/external_scripts/partons_v4.sif /work/clas12/thayward/partons/partons-example/bin/PARTONS_example
```

On the Mac, from this project directory, use the ifarm SSH alias.

```sh
scp evaluate_bh_model_selection.py output/combined/fixed_points.csv ifarm:/work/clas12/thayward/CLAS12_exclusive/bh52/
```

On ifarm in the PARTONS environment (tcsh) run the evaluation.

```tcsh
cd /work/clas12/thayward/CLAS12_exclusive/bh52 && python3 evaluate_bh_model_selection.py --kinematics-cache fixed_points.csv --outdir /work/clas12/thayward/CLAS12_exclusive/bh52/results --partons-sif ~/clas12_analysis_software/analysis_scripts/dvcs_cross_section/external_scripts/partons_v4.sif --run-partons
```

After success, on the Mac from this project directory copy only the pointwise table. Retain farm logs for troubleshooting.

```sh
scp ifarm:/work/clas12/thayward/CLAS12_exclusive/bh52/results/bh_model_selection_all_points.csv output/combined/
```

Inspect extreme values, angle mapping and BH closure before interpretation. The optional local command below regenerates the Step 52 comparisons with the extra models if the matching guards pass.

```sh
python3 proton_emff.py --partons-table output/combined/bh_model_selection_all_points.csv
```

## Revised PRC draft · Step 67

Use the existing six data sets, CFF caches and frozen Step 66 results. Run each study independently here. The new outputs are in `output/combined/`. No farm job is involved.

```sh
python3 -B proton_emff.py --order-controls
python3 -B proton_emff.py --expanded-grid
python3 -B proton_emff.py --threshold-study
python3 -B manuscript/template/figures/plot.py
```

The first two studies write `order_controls.csv` (paired Kelly controls) and `expanded_grid.csv` (324 inputs × seven fits). The third writes `threshold_tests.csv`, `cut_radii.npz` and `small_radius.csv` for the nested selection, independent fit weights and small-radius closure checks. The last command only regenerates PNGs in the local Overleaf checkout.

The paper uses A for two small terms, B for one small term, C for cancellation between two large terms and A′ for the absolute-sum cut. Historical tables retain A, mixed and B respectively. See Step 67 in [AUDIT.md](AUDIT.md) before comparing subsets or using the uncertainty estimates.

## Step 68 · Selecting the cut and validating the resulting intervals

Run here with the existing measurement files and `output/combined/gk16_points.csv`. The first command generates the paired fits and takes several minutes. The second replays the selection, calibrates the intervals, checks held-out coverage and makes the PNG. Only the second command is needed when the paired fits are already available.

```sh
python3 -B proton_emff.py --stability-draws
python3 -B proton_emff.py --stability
```

All products are under `output/combined/stability/`. See Step 68 in [AUDIT.md](AUDIT.md) for the rule, assumptions and numerical findings.

| File | Contents |
|---|---|
| `fits.npz` | Compact fit parameters, truth vectors, masks' point counts, transfer grid and source labels. Valid only with the measurement tables, cuts, input grid, weights, primary models and seeds used to generate it. |
| `windows.csv` | Measured change score, pilot limit, variance relative to 5%, and the observable and tighter cut giving the largest standardized change. |
| `decisions.csv` | Counts at every winning cut and the number with no result. Includes the data, rule variations and 500 resamples of the pilot. |
| `intervals.csv` | Data estimates and outer endpoints. The BH and KM columns give separate signed error quantiles in fm for radii and fractions for form factors. |
| `recovery.csv` | Per-truth validation. Use `inside / valid` for coverage conditional on reporting, `valid / trials` for the reporting rate and `inside / trials` for their joint probability. `ignore_choice` uses the fixed-cut error tables at the winning cut. `bh_only` and `km_only` count coverage with the two individual calibrations. Use `same_inside / same_cut` for trials choosing the data threshold and `common_rmse` with weights `common` for fair comparisons of methods. |
| `selection.png` | Measured scan and scores for the two radii and one common form-factor selection. |

`selected` means the largest passing cut, `first` the endpoint of the first continuous run, and `fixed4` and `fixed5` are controls. Exclude `group=calibration` for validation. When pooling cells, sum counts before dividing and average squared RMSE with weights equal to the valid counts before taking the square root. Neither the cut rule nor the two-model envelope changes the frozen Step 66 reference.

## Step 69 · Coherent DVCS and interference variations

The reference is fixed at 5% for all extractions. The Step 67–68 scans describe sensitivity. Run this study locally from the project directory with the existing measurement, GK16 alignment and Step 65 direction tables.

```sh
python3 -B proton_emff.py --coherent
```

Results are grouped in `output/combined/coherent/`. See Step 69 of [AUDIT.md](AUDIT.md) for the derivation, validation checks and scope.

- `models.csv` gives the amplitude coefficients and scores for each elastic input. A single coefficient is a real scale. For two or eight coefficients, the first half multiplies the real basis and the second half the imaginary basis. The count still selected is a diagnostic only.
- `experiments.csv` gives each experiment's outside normalization pull and remaining width in units of its assigned error, plus the three quadratic costs.
- `trials.csv` uses replica −1 for the central prediction and 0–199 for paired pseudo-experiments. The data are recorded once. The S and R columns give signed Hall B minus Hall A differences in percentage points. The subscript gives −t in GeV². `S_local` uses only 0.45 through 0.55 GeV².
- `summary.csv` gives means, spreads, percentiles and directional counts. The unit mode centers experiment scales at one. Transfer mode conditions scales on the outside rows. The 200 noise IDs are shared across scenarios.
- `comparison.png` shows the unit-mode means and central 68% replica ranges. The gray rows deliberately target the data. `phase` and `phase_2` correspond to Complex 1 and Complex 2. `rotation` and `modulus` apply only the corresponding part of Complex 1.

The script reuses the CFF, normalization and local form-factor routines. No Overleaf files or frozen results are regenerated.

## Step 70 · Correlated errors within azimuthal scans

Run `python3 -B proton_emff.py --setting-errors` locally with the same inputs as Step 69. No Step 69 fit outputs are required. The single table `output/combined/setting_errors.csv` follows the Step 69 trial convention. Replica −1 is the measured or noiseless result. Replicas 0–199 are paired. The shared fraction refers to residual systematic variance after experiment scales have been removed. It is undefined for the single data row. See AUDIT.md for the model and its limitations.

## Steps 71–76 · Final checks for the first draft

The Step 66 tables in `output/combined/draft_v1/` remain the source of the nominal determinations. The additional results are in `output/combined/final_checks/`. See AUDIT.md for the signed differences, selection conventions and limitations. These commands reproduce the checks locally and overwrite their respective working tables, leaving the Step 66 snapshot alone.

```sh
python3 -B proton_emff.py --final-checks
python3 -B proton_emff.py --scan-intervals
```

The first uses the six original data.csv files and gk16_points.csv. It writes points.csv, matches.csv, lines.csv, slopes.csv, ladder.csv and scans.csv plus support.png, slopes.png and charge.png. The second uses the Step 59 radius_calibration.csv and earlier case_intervals.csv with the same inputs. It recalibrates the fully shared endpoint using eight local workers and writes intervals.csv. The archived manifest records the version at the end of Step 76. Neither command updates that record.

In points.csv the three columns fit, KM15 and GK16 are ratios to Kelly BH. Y includes the fitted scale correction. The charge columns use positron over electron. In ladder.csv unsuffixed model columns are electric radii and the _M columns are magnetic radii in fm. Only the IP3/P-pole electric and IP2/CF2 magnetic entries of Full give the nominal radii.

## Step 77 — Calibrating the common BH fit

Run `python3 -B proton_emff.py --gof` using the six data.csv tables and output/combined/gk16_points.csv. The latter supplies the row mapping and KM15 inputs. No new PARTONS run is required. In output/combined/final_checks, gof.csv compares the observed contributions with each simulation mean, sample standard deviation, maximum and number at least as large as observed. gof_replicas.csv contains the paired minima with IDs 0–199. Each row is one joint fit, with the normalization penalty included in the corresponding experiment. Divide the total by 1172 for this selection only. See AUDIT.md for interpretation.

## Step 78 — Common versus separate hall fits

Run `python3 -B proton_emff.py --hall-gain` with the Step 77 inputs and output/combined/form_directions.csv from Step 65. In output/combined/final_checks, hall_gain.csv summarizes six IP2/CF2 ensembles. In hall_gain_replicas.csv, source=data and replica=-1 identify the three measured comparisons. The other 1200 rows contain all three minima per trial. T is the common minimum minus both hall minima. delta_S is Hall B minus Hall A in percentage points at −t = 0.50 GeV². Only IP2/CF2 has a calibrated comparison. No new model calculations are needed.

## Step 79 — Covariance-dependent extractions

Run `python3 -B proton_emff.py --covariance` with the Step 78 inputs. In output/combined/final_checks, covariance.csv reports the two radius estimates in fm, the IP2/CF2 hall comparison and the matched KM15 calibration. covariance_forms.csv contains the common and individual hall curves on the existing grid within each sample's transfer range. GM is physical and ratio is μp GE/GM. covariance.png compares the combined curves to the nominal fit. covariance_replicas.csv holds the three minima, improvement and signed ΔS for each simulation. The share column refers to the fraction of residual systematic variance. These are alternative estimators with no assigned radius intervals.
