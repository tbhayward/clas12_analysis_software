# Exclusive pi+ PRL figure inputs

This directory contains the scripts and input tables originally stored in the Overleaf project. The measured results and BDM tables are snapshots used to create the draft figures. `pip_lab_v17.csv` contains the supplied beam-axis predictions and `pip_photon_full_model.csv` the photon-axis predictions. `gk_pip.csv` is retained for provenance.

From this directory, run `python3 scripts/plot_highlights.py` to generate the seven individual PNG plots in `figures/`. The script requires Python, NumPy and Matplotlib. The statistical uncertainties are shown as error bars and point-to-point systematic uncertainties as boxes. Copy any figures you wish to use into the manuscript project yourself.

`plot_lab_comparisons.py` is an older comparison script that includes GK curves and a preliminary watermark. It is retained for provenance.

For the v20 cumulative beam-axis comparisons, run `python3 scripts/plot_cumulative_bdm.py`. The inputs are in `data/bdm_v20_beam/`. The script verifies that the final step matches the separately supplied full prediction and writes seven PNGs to `figures/`. Only the full curve has a band, from the 16th and 84th percentiles in full_reference.csv. The steps add chiral-even contributions before the pion pole. Each step has its own normalization.
