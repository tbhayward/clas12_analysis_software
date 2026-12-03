# Exclusive pion minus analysis

The workflow starts from loose ROOT files and runs channel selection, dilution,
then the asymmetry fit. [The dataset registry](imports/datasets.json) lists the
input filenames and ROOT tree name.

## ROOT conventions

- `p1` is the proton (PDG 2212), `p2` is the pion minus (PDG -211) and
  `phi2` is the pion production azimuth used in the fit.
- The stored production kinematics use a stationary neutron reference.
  Channel selection computes the deuteron-reference missing mass separately.
- The tree stores `t = (q - pion)^2` and `tprime = t - tmin`.
  Use `-tprime` for the analysis bins and plots.
- RGB is unpolarized. Its target polarization is zero.
