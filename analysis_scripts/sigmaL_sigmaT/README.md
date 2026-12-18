# Exclusive π⁺ L/T feasibility

The first pass uses the 24 RGC analysis-note bins in (x_B,-t'), with the same bin order and half-open boundaries as the production extraction. RGA reconstructs mesonic `t = Mx2 - W² - Q² + 2 M_p E_π` and uses the exact forward π⁺n limit in both passes. Regenerate RGA selections before reusing the event chunks. RGK note bins retain the stored signed t′ or t minus tmin. The optional second pass uses the handoff's 30 (x_B,Q^2) bins, exact charged-pion/neutron (t_{min}) with stored (t) for RGK, and three (-t') normalization strata. It includes finite negative reconstructed (-t').

The two-particle producer provides the starting cuts. Require pion detector code 1, fiducial status 111, (Q^2\ge1) GeV², (W>2) GeV, (0<y\le0.8), and valid helicity. The electron fiducial bits encode its PCAL and forward drift-chamber cuts. The workflow takes the pion Trento angle and the stored kinematics and depolarization factors as inputs. Confirm the actual producer version, PID, QADB, momentum corrections, helicity convention, and angle units before comparing periods. No extra electron momentum threshold is assumed.

## ifarm commands

From the checkout's `analysis_scripts/sigmaL_sigmaT` directory, using a Python environment with NumPy, SciPy, Matplotlib and uproot:

```sh
export MPLCONFIGDIR="${TMPDIR:-/tmp}/piplus-lt-mpl-${USER}"
python3 piplus_feasibility.py
python3 piplus_feasibility.py --select
```

The inventory scans the seven hydrogen trees and saves schemas, ROOT entry counts, and run, helicity, and detector counts. The handoff's text-line counts are recorded for comparison. RGK uses the currently available approximately one-tenth sample, without scaling events or their statistical weights. Use `--period rgk_sp24_out_6395 --max-entries 100000` to smoke-test selection, then rerun without the entry limit for profiling. Supply `--phi-units degrees` only if the converter used degrees for the pion Trento angle.

Selection fits a Gaussian and linear continuum to the missing-neutron peak independently in each period and bin. It saves PNG panels, fitted windows and selected event chunks under `output/piplus_feasibility/note/`. Review the peak fits, window acceptance, and reported deviation between stored `DepB/DepA` and kinematically calculated ε before interpreting the profile. Sparse or failed fits yield no selected events for that period/bin. Do not transfer the RGC carbon-assisted widths to hydrogen.

## Joint hydrogen and RGC fit

The joint fit assumes equal positive and negative helicity exposure for every hydrogen run. It uses the recorded event helicities and obtains the RGA beam polarization from the converter’s run ranges. RGK and unmatched runs use a provisional beam polarization of 0.83. Only RGC requires measured helicity charges.

After selection, run

```sh
python3 piplus_joint_fit.py
```

The joint fit requires pandas and iminuit. It reads all three production RGC periods with the existing run-state exposures, nominal carbon-assisted mass windows, and matching dilution products. Use `--cuts` and `--dilution` if those products are elsewhere. An optional positional CSV with header `period,runnum,pb,charge_plus,charge_minus` overrides both hydrogen polarization and exposure for calibration studies.

The two UU cosine coefficients and the LU sine coefficient are shared across hydrogen and RGC. RGC also fits both UL harmonics and both LL terms using the production beam-axis conventions. The UL and LL contributions depend on the same azimuthal denominator, so their spin-state dependence informs both floating UU coefficients. At each point in \(u=R/(1+R)\), all seven response coefficients and the RGC dilution nuisances are profiled. Response coefficients are normalized to \(\sigma_T+\sigma_L\). The endpoint \(u=1\) represents the infinite-ratio limit of the feasibility model. Outputs include the profile PNG, per-point fits and convergence, and the conditional UU covariance where available.

The joint fit uses the original 24 note bins and assumes the shared responses are constant within each bin. `--q2-range LOW HIGH` restricts both samples to the same \(Q^2\) interval as a feasibility check. The separate `--binning q2` hydrogen diagnostic remains available. A joint fit in those finer bins requires RGC selection and dilution inputs appropriate to that binning.

The earlier hydrogen-only diagnostic is available with `python3 piplus_feasibility.py --profile`. It fixes the UU cosine terms to zero and provides a baseline for comparison.

For the RGC reference, reuse the production seven-ratio likelihood, carbon-assisted windows, run information, and dilution products. From the same directory:

```sh
lt_output="$PWD/output/piplus_feasibility/rgc_reference"
(
  cd ../RGC_enpi+/asymmetry_extraction || exit
  python3 extract_structure_function_ratios.py --output-dir "$lt_output" \
    --disable-isr --disable-momentum-corrections --disable-channel-selection --skip-plots
)
```

The production cut and dilution products must already be available at the script's default paths, or passed explicitly. The standalone RGC command is a reference cross-check. The joint fit uses the RGC events directly.
