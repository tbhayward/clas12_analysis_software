# Exclusive pion minus analysis

The workflow starts from loose ROOT files and runs channel selection, dilution,
then the asymmetry fit. [The dataset registry](imports/datasets.json) lists the
input filenames and ROOT tree name.

## Run channel selection

On ifarm, from this directory, run:

```bash
python3 channel_selection.py /work/clas12/thayward/CLAS12_exclusive/eppi-/data/pass2/data/eppi-/
```

The default output is `output/channel_selection/`. Pass a second directory
argument for a fresh run if that directory already contains results. The selector
uses Python, NumPy, SciPy, uproot and Matplotlib.

The selector uses four xB bins and six −t′ bins. It calibrates each RGB
period separately, Summer 2022 separately and Fall 2022 together with Spring 2023.
For each calibration group, it fits the deuteron-reference missing mass squared,
then the magnitude of the missing momentum after the mass cut, then the pion
polar-angle residual after both cuts. All samples assigned to a group use the
same three windows.

- `fits/<group>/` contains the plots, fit results and cut tables.
- `nominal_cuts.json` contains the final windows.
- `selected_inputs.json` points to the selected files for dilution.
- `selected/` holds the large ROOT files. The plots and tables can be copied
  separately for inspection.

If a bin fails calibration, start with the group and bin number printed in the
error, then inspect that group's plots and `fit_results.json`. All three fits
must be usable before the selector writes a new nominal cut set.

## Run dilution

After channel selection succeeds, run from this directory:

```bash
python3 dilution_factor.py
```

The script reads `output/channel_selection/selected_inputs.json` and
`imports/run_info.csv`. To use a different selection, pass
`--selected-inputs /path/to/selected_inputs.json`. Use `--output` to direct
the results to a different directory from `output/dilution_factor/`.

Dilution uses the selected counts in the same 24 analysis bins. It applies
no further event cuts. For each RGC period and target, it divides those
counts by the sum of the two helicity charges over the original source runs.
That includes runs with zero surviving candidates. An incomplete source
scan or missing source-run charge stops the calculation.

Spring 2023 has the measured CD₂ sample. For Summer and Fall 2022, the
calculation multiplies the local CH₂ rate by the Spring 2023 CD₂/CH₂ rate
ratio in the same bin. The direct Method 1 calculation gives a dilution
for each period and uses the cell packing fraction as a cross-check.
The joint fit allows different target rates in each period while fitting
one common dilution per bin. Its statistical error is the spread of
2,000 Poisson replica fits per bin.

- `joint_period_method1.json` is the input for the asymmetry fit.
- `method1.csv` and `method1.json` give the separate-period checks.
- `figures/` contains the combined and separate-period dilution, packing
  and CD₂/CH₂ plots. Plot coordinates are selected mean −t′ values.

## Run asymmetry extraction

After dilution succeeds, run from this directory:

```bash
python3 asymmetry_extraction.py
```

The script reads the selected ROOT registry, the joint dilution JSON and
`imports/run_info.csv`. It checks that selection and dilution have the same
cut-set ID. Each bin has a fit pooling the three RGB periods and a separate
fit pooling the three RGC periods. The script also fits the six periods
individually. Pooled fits share the structure-function ratios within the
group and keep the charge normalization separate for each period.

RGB fits the beam-spin ratio. RGC fits all five polarized ratios. With
`--float-uu`, RGB fits three ratios and RGC fits seven.

The nominal fit fixes both unpolarized cosine ratios to zero. Use
`python3 asymmetry_extraction.py --float-uu` to fit them as well. The two
modes default to `output/asymmetry_extraction/` and
`output/asymmetry_extraction_free_uu/`, respectively.

The likelihood uses the pion azimuth and event-level depolarization ratios.
RGB is unpolarized and its recorded total charge is split equally between
the two helicities. RGC uses the measured helicity charges and updated
elastic target polarization from the run metadata. The fit extracts
diluted target-dependent coefficients and divides by the bin dilution.
The output covariance includes the propagated statistical uncertainty
of that shared dilution.

- `ratios.csv` lists the valid fit values and statistical uncertainties.
  The table identifies fixed coefficients separately.
- `fits/` contains the results, covariance and fit status for each scope and bin.
- `fit_summary.json` counts the valid, invalid, failed and empty fits.
- `figures/` shows valid results at the selected mean −t′.

## ROOT conventions

- `p1` is the proton (PDG 2212), `p2` is the pion minus (PDG -211) and
  `phi2` is the pion production azimuth used in the fit.
- The stored production kinematics use a stationary neutron reference.
  Channel selection computes the deuteron-reference missing mass separately.
- The tree stores `t = (q - pion)^2` and `tprime = t - tmin`.
  Use `-tprime` for the analysis bins and plots.
- RGB is unpolarized. Its target polarization is zero.
