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

## ROOT conventions

- `p1` is the proton (PDG 2212), `p2` is the pion minus (PDG -211) and
  `phi2` is the pion production azimuth used in the fit.
- The stored production kinematics use a stationary neutron reference.
  Channel selection computes the deuteron-reference missing mass separately.
- The tree stores `t = (q - pion)^2` and `tprime = t - tmin`.
  Use `-tprime` for the analysis bins and plots.
- RGB is unpolarized. Its target polarization is zero.
