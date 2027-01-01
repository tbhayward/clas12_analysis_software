# Proton EMFFs | Review decisions

Private working note · 1 January 2027 · Stages 1–5 and Stage 6 draft complete · 55 decisions recorded · 0 open items

**Stage 6 manuscript assembled locally.** Timothy approved comparable prominence for BH and fixed-CFF KM15 and both Saylor samples. The four independently calibrated determinations appear together. External elastic measurements remain checks. The inferred slopes, pointwise errors and hall comparison remain conditional. See AUDIT.md Step 88 for the verification and figure sources. The manuscript uses the working title on sensitivity to the BH dominance approximation. The companion and internal archive remain separate. No release has been authorized.

Order reflects dependencies and potential physics impact. Handle permissions before sharing any affected material. Manuscript references follow the reviewed 15-page draft. Use topic and label when numbering has changed. All reviewer numbers are comparison targets unless already verified in the frozen record. Units are GeV² for transfers and fm for radii unless specified. T is the decrease in the objective for separate hall fits. R is the normalized Sachs ratio.

## Sources and scope

**A   /   Physics and manuscript review**  First pasted review, beginning “Review of Constraints…” (55060bc2). Cross-checks published numbers, proposes Hall A tests and discusses framing and conventions.

**B   /   Four-experiment check**  Second review (3382a458). Jo, both Defurne sets and Georges only. The 757-point sample excludes Saylor and Lee. A proxy for Georges point errors differs from the 3% common scale.

**C   /   Six-experiment reconstruction**  Third review (a8592b95) and its 11-page PDF count once. Page references follow C. The reviewer rebuilt the selection from an earlier archive, without a full calibration, detector or PARTONS rerun.

**How to use the list**  Use the plan for sequencing and the numbered entries for exact scope. Review estimates are checks to reproduce. Transfers are in GeV² and radii in fm.

**Supporting files.** A, B and C refer to the three supplied Pasted text.txt files in order. B supplied bh_components.py (rows2.pkl and component closure), bh_fits.py (weights and nominal fits), hall_checks.py (subset T and residuals), georges_checks.py (energy grouping and pulls). Read only. B filters zeros, groups Georges data by 24-row bins and assumes a point error in addition to the scale. Check native IDs, angular convention, bounds, scale subtraction and failure handling before any comparison. C supplied BH_manuscript_review.pdf. Its separately mentioned BH_review_materials.zip was not among the supplied files. C p. 11 describes seed 71891 and the paired protocol.

**Separate earlier reminder.** The reminder about the coupled h = ε scan in AUDIT.md was given before Stage 1. Both data scans and paired comparisons are complete in Steps 84–85. This is outside the three reviews. Keep that reminder distinct from item 25.

**Decision log.** Each disposition below records a review decision, not implementation. PDF notes do not synchronize automatically. Separate approved, deferred, declined or modified requests from work completed. If an earlier decision changes the scope of a later item, keep its number and record the dependency.

## Consolidated implementation plan

**Progress · 1 January 2027.** The 1,152-point manuscript result was reproduced. New analysis uses 1,153 with restricted Saylor or 1,011 without. Stage 3 matches the new Defurne angle to GK16 by kinematics. It counts a repeated Saylor line once in alternate selections. The 5% KM15 sample is unaffected. Both samples passed through the paired tests. Lead with the omission because the transfer cut was informed by the observed fit. Do not use polarization agreement to choose a mask. The four independent calibrations retain the same dedicated radius estimators. Keep the Lee shape result with the numerical distinction between the two samples. Saylor provenance is limited to local copies and published binning.

**Physics objective (01).** Establish how reliably EP measurements identify BH dominance, separate the form factors at measured transfers and constrain their slopes. Keep elastic measurements out of the EP extraction. Preserve the distinction between the two principal samples throughout. “With Saylor” means the retained sample after its transfer restriction. “Without” drops the experiment entirely.

| Stage | Deliverable | Depends on |
|---|---|---|
| 1 | Reproduced reference and versioned inputs | Explicit unfreeze |
| 2 | Common fits, omissions and elastic comparisons | 1 |
| 3 | Fixed-sample reaction fits and separate selection tests | 1–2 |
| 4 | Paired checks of the hall disagreement and separation | 2–3 |
| 5 | Independent interval calibrations and final numerical tables | Candidate choices after 4 |
| 6 | Figures, shorter manuscript and reproducibility package | Validated results and editing authorization |

### Stage 1 · Reproduce the frozen reference once (02–06, 21, 34, 54)

- [x] Start from README.md and AUDIT.md Steps 80–81. Preserve output/confirmed/ as the four-bin Georges reference. Work in a separate copy. Reuse the existing input and CFF tables. Keep analysis changes in proton_emff.py and the existing plotting workflow. Record the input versions, cuts, units, signs, angle conversions and seeds from the outset.
- [x] Verify reference counts of 6,258 eligible and 1,152 selected, A/B/C = 302/193/657, 142 retained Saylor and 114 Georges. Check χ² = 1157.0924, T = 78.63, R(0.50) = 1.124, mean rE = 0.900 and rM = 0.857 to stored precision. Resolve material discrepancies before branching. Keep the older 1,176 rows and the 757-row reviewer subset distinct.
- [x] Trace the Saylor pair and complete bins, Defurne overlap and one-row discrepancy, Jo beam energy and KM15 overlap. Preserve exclusions. After reproducing the reference, isolate any change to averaging asymmetric errors where supported. Leave broader checks to the final technical review. Define failure, physical boundary and unsupported fit flags before comparisons.

**Reuse rule.** Identify each fit by input version, selected row IDs, prediction, harmonics, weights, covariance, estimator and constraint status. Save the fitted parameters, scale pulls, per-experiment and total objective, counts, transfer support, fit status and derived quantities once. Reuse exact matches across studies. Generate figures from these results. Run the specified comparisons below without crossing every variation with every other one.

### Stage 2 · Determine what the measurements constrain (04, 07–08, 11–15, 21, 27, 32)

- [x] Begin with the reference and 1,010-point no-Saylor fits. Refit the remaining scales on each subset. Use the same estimators for direct comparisons. Retain GE, GM, R, both electric slopes, their mean, rM and available hall diagnostics. Flag transfers outside each subset’s support.
- [x] Run the six single omissions once and reuse the results. Add the Jo plus Hall A subset (757), the later data (590) and later data without Saylor (448). Benchmark fixed Kelly, AMT and Ye against free IP2/CF2 with identical samples and weights on the two principal samples and the 757 rows. Keep external benchmarks separate from reported extractions.
- [x] Limit special checks to the approved scopes. Compare Lee scale widths and free scale with omission at fixed point errors. For Georges verify three energy ratios, common versus per-energy 3% scales and one omission. For Saylor compare the unrestricted sample and complete-bin cuts. Carry sample-specific goodness-of-fit tests to stage 4.
- [x] Evaluate the EP-only ratio profiles at the eight Zhan transfers for both samples. Record the cost of each measured central value separately. Check elastic conventions and individual form factor comparisons. No combined fit or tuning to external agreement. Verify the local 15% ratio example and its maximum fractional residual.

### Stage 3 · Separate changes in the prediction from changes in the sample (16–25, 45)

- [x] **Fixed rows first.** Run the twelve comparisons from BH, full KM15 and full GK16 on the two principal samples at h = 0.05 and 0. Recompute BH and the elastic dependence of interference at every trial with CFFs fixed. Change the reaction model alone within each comparison. Compare the two harmonic prescriptions on fixed rows before reselecting.
- [x] **Phase diagnostic.** Check +9.40° at magnitudes 1 and 0.884 and a limited continuous phase scan. Distinguish fitting data from injecting residuals. Use readily available Hall A separations and helicity or BSA data only where conventions and errors permit. No new CFF extraction, outreach, asymmetry cut or phase choice based on spectroscopy.
- [x] **Selection changes.** Tabulate membership, signed contributions, transfer coverage and hall support for the nominal, A, A′, A+B, C, GK16 and joint selections. Check harmonic migration separately for KM15 and GK16. At fixed CFFs update Kelly in BH and interference using each fitted curve, check exits and additions, refit on fixed lists and do one further membership check. Reuse signed components for the positron predictions. Distinguish the Case C bound from the model discrimination.
- [x] **Weight changes.** Compare observed, reference and iterated prediction-based errors. Keep the BH cut ε distinct from h. Prepare both ε scans from 1% to 10% in 0.25 percentage-point steps, at fixed h = 5% and h = ε. Pair the fluctuations in stage 4. Document the rule for recomputing weights. Do not inject independent h noise.

**Limits and additions.** The numerical Hall A separation check (18) stopped at the agreed availability limit. The matched helicity checks (19) are diagnostic. The hypothesis of a universal phase shift remains unsupported. The higher cosine terms do not introduce independent higher-twist amplitudes. Saylor checks now include both directions, random rows at matched counts and all bin subsets. The omission pilot compares rankings with fixed draws. It does not carry out Stage 5. No pair of choices has yet been designated the final measurement.

### Stage 4 · Establish which disagreements survive paired tests (04, 13, 25–30, 34)

- [x] Draw once per original row and shared source per replica. Reuse the draws across comparable samples, thresholds, estimators and models, then refit normalizations. Keep generation covariance separate from fitting covariance. Track failures and effective paired denominators. Distinguish the two electric shifts from their average.
- [x] Calibrate the minimum and T for supported comparisons, with individual experiment contributions, three fit families, Jo versus Hall A checks and model-specific tails. Reproduce the matched comparison near 0.30 with and without Saylor. Rebuild matches for omissions, preserve neighbor reuse, compare before and after profiling and check both the size and sign against model predictions. Keep local fits distinct from direct matches. Mark unavailable comparisons explicitly.
- [x] Produce one decision table for Timothy with membership changes, fit quality, hall consistency, sensitivity to weighting and model shifts. Show which conclusions survive both samples. Reviewer values are replication targets only.

**Findings.** Omitting Saylor changes the fit quality and the polarization comparison substantially. The separate hall fits remain strongly preferred under the simulated common models. Replacing BH by KM15 improves the total cost by an amount typical of injecting KM15, but moves the charge radius further than any of the 200 corresponding paired changes. The change in the electric average on removing Saylor conceals opposite shifts in its two components. The overlap test around 0.30 retains its sign with either sample. Its frequency depends on the covariance assumption. The 0.50 result is a fit comparison without direct matches at the nominal tolerances.

**Decision after Stage 4.** Omit Saylor in the baseline and retain restricted Saylor alongside it. Keep the 5% KM15 sample, nominal harmonics, experiment normalizations and diagonal residual variances. Calibrate BH with h = 0.05 and full KM15 with h = 0 separately. Keep GK16, higher harmonics and covariance variations as sensitivity studies. Polarization and spectroscopy remain external checks.

### Stage 5 · Calibrate the two samples independently (13, 34–35, 37–42)

- [x] Extend both radii through 1.00 fm. Keeping the existing spacing gives eight radii per channel and 576 combinations with nine shape pairs. Keep EP-like curves and independent higher curvature as separate stress tests. Pilot the endpoints and difficult shapes before scaling up. Check that the simulated reaction and fitted prescription correspond to the claim being calibrated.
- [x] Recheck estimator performance before locking the reported estimators. Validate separately with and without Saylor using paired inputs, held-out shapes and fresh draws for final checks. If the chosen estimator changes, refresh its central fits and sensitivity results. Do not copy intervals between samples or reaction prescriptions.
- [x] Verify pointwise profiles, joint contours and conditional radius intervals. Distinguish pointwise from simultaneous bands, and ensemble averages from coverage at individual truths. Report failures, boundary results and Monte Carlo precision. Check whether tail precision supports a 95% interval before quoting one. Show modeling shifts separately.
- [x] Check the slope of the plotted form factors against the dedicated radius estimators. Verify the radius counterexample’s per-curve versus pairwise deviations and restrict its interpretation to the spacelike illustration.

**Findings and next decisions.** On both panels in all four cases the charge mean and IP2/CF2 magnetic slope gave the lowest grid RMSE among their candidates. Keep the reported radii conditional. Fresh average coverage near 68% coexists with poor recovery at individual shapes, including the EP fits themselves. The magnetic slope and the high-transfer ratio have different sensitivities. Retain the IP2/IP2 comparison before deciding the range to emphasize. The overlapping Hall B subsets continue to favor separate curves and have no fully matched kinematics. Distinguish the two types of proximity and the local errors on R from the global fit comparison. Decide how to present BH versus KM15 and the strength of the radius claim before revising the manuscript.

### Stage 6 · Assemble the paper and verify the release (01–03, 05–06, 09–10, 14–15, 21, 23, 26–27, 30, 32–35, 37–55)

- [x] Lock numerical tables and figure inputs. Prioritize the three-panel form factors with both Saylor samples and polarization data, compact contours, omission table, two counterexamples, consolidated sensitivities and positron discriminator. Use internal checks for additional plots unless they change the physics discussion.
- [x] Present the BH selection and its cancellation dependence, finite-transfer validation, hall consistency, reaction sensitivity, extrapolation and future tests. Motivate the fits before use. Move detail to the companion or supplement. Keep the low-transfer outlook qualitative and emphasize charge reversal. Decide title, abstract, prominence of conditional radii and conclusion last.
- [x] Assemble separate local article, figure and internal analysis packages. Check the clean article build, figure hashes, eight direct fits and signed rows in the companion. Document the archived solver versions and the external dependencies.
- [ ] Before circulation, confirm source permissions, Saylor supplement provenance, Georges clarification attribution, affiliation, funding, acknowledgments and recent publication details. Any external release remains a separate decision.

**Scope limits.** Skip the dedicated studies or figures in 10, 31, 36 and 48. Only a possible joint sentence remains under 09–10. Do not recreate the quantitative low-transfer forecast. No commits, pushes, external contacts, farm operations or public release under this plan.

## 01 · Establish the comparison

Agree on the claim to test, then identify which data and assumptions each check uses.

### 01 · Frame the paper around what the data can establish

**Location** I, VIII   |   **Review** A · B · C p. 1

Discuss a test of the extraction method, a conditional determination, or a combination of the two. Separate three claims concerning reliability of the cancellation, consistency of the finite-transfer separation, and sensitivity of the slope. Revisit the title and abstract after the numerical decisions.

**Decision** Approved approach B   |   **Date** 2026-12-31   |   **Follow-up** 51

Frame the paper around the reliability of the method. Assess BH selection, separation and consistency of the finite-transfer form factors, and extrapolation to the origin. Retain the numerical determinations as conditional results. Keep radii in the title. Timothy prefers “Sensitivity of proton electromagnetic form factor and radius extractions to the Bethe–Heitler dominance approximation”. Defer the exact title and abstract. No implementation authorized.

### 02 · Distinguish the three numerical baselines

**Location** Methods   |   **Review** B · C p. 11

Cross-check the six-experiment fit against C’s reconstructed 1,152 rows, four coefficients and χ² = 1157.0924. Keep the earlier 1,176-row archive and B’s 757-point subset separate. Record input versions, scale conventions, fit bounds and solver differences before interpreting any discrepancy.

**Decision** Approved as a limited internal reproducibility check   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Use the corrected 1,152-point baseline. Account for differences in source access, updated tables and Georges guidance before pursuing residual discrepancies. Fold this into routine pre-submission checks. No new manuscript discussion requested.

### 03 · Trace the sample from published bins to selected rows

**Location** II, Table I   |   **Review** A · C p. 3,10–11

Reconcile 6,258 input rows and 1,152 selected. A and C disagree on whether Saylor’s 1,462 precedes the transfer cut. Trace the unrestricted 579, intermediate 193 and retained 142 separately. Identify the malformed 2018 record and three excluded Lee entries, including whether either model selects them.

**Decision** Approved as a minor clarification   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Distinguish the unrestricted 3,007 Saylor measurements and 579 passing KM15 from the 1,462 after the transfer cut and 142 passing both. Clarify N₀ in Table I. Keep import exceptions in the reproducibility notes. The cutoff justification belongs to item 04.

### 04 · Verify the two Saylor points and the cut boundary

**Location** II B   |   **Review** A · B · C p. 3

Check source values and bin edges for the reflected pair at −t = 0.342, xB = 0.304 and Q² = 2.653. C reports data/BH of 7.53 and 8.86. Compare complete bins with cuts on rounded means across 0.340–0.348. Check χ²/ndf = 1.393 versus 1.008 at 0.342 and 0.343 before drawing conclusions.

**Author note · 2026-12-31** Revisit the rationale for stopping near χ²/ndf = 1 given the lower expected objective with h = 0.05. Calibrate for each sample before interpreting the threshold. Check how Goharipour et al. justified the cut in their own fits. Distinguish the rationale for a threshold from the empirical problem with the low-transfer points.

**Decision** Approved option C   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze, coordinate with 13 and 14

Present restricted Saylor and no Saylor on equal footing provisionally. Use the unrestricted sample to document the inconsistency. Leave the ultimate nominal choice open. Verify the pair and bin definitions against the release, compare complete bins, recalibrate global and individual contributions for each restriction and revisit the statistical motivation in both studies. Do not rely on contacting Saylor or tune to polarization data.

### 05 · Reconcile earlier selections by run and energy

**Location** II, appendix   |   **Review** A · C p. 10–11

Rebuild Defurne 2017 by energy and angle. A’s 32 versus 81 and 37.5° versus 52.5° may compare one energy with a total. Check all rows, harmonics and acceptance first. Retain Kin2/3 overlap documentation. For Jo distinguish 516 at 5.75 GeV from 473 at 6 GeV. Reproducing five counts does not establish Moradi’s implementation.

**Decision** Approved as minor verification   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Verify Defurne (2017) at 4.455 GeV (41 vs 42). Retain the Jo qualification. Include one diplomatic sentence explaining that KinX2 and KinX3 reuse events from Kin2 and Kin3, accounting for the Defurne (2015) difference of 46 vs 72. Keep detailed checks in the reproducibility record.

## 02 · Check the experimental inputs

Resolve what was measured and how errors enter before comparing fitted values.

### 06 · Audit the normalization subtraction

**Location** III A   |   **Review** A · B · C p. 7,11

For all six releases record whether each scale is already included in the tabulated errors. Verify the two CLAS 5% sources, Defurne 2015’s separate 2.8%, Defurne 2017’s shared terms and Georges’s separate 3%. Check for negative residual variances. Explain larger asymmetric errors for Defurne versus averaged magnitudes for Georges.

**Decision** Simplify and defer   |   **Date** 2026-12-31   |   **Follow-up** Final technical review

Prefer the average of the upper and lower error magnitudes consistently where source definitions permit. No dedicated audit or comparison study now. Analysis remains frozen.

### 07 · Separate Lee’s scale from shape information

**Location** II, III, V   |   **Review** A · B · C p. 7

Trace the π⁰ correction averaging 1.35 and the assigned 31% scale. Check for dependence on φ or −t, double subtraction and residual point errors. Relate the low objective contribution to possible error modeling and test what shape information remains. A low χ² alone cannot identify its cause.

**Author note · 2026-12-31** Consider the Lee appendix and Q² dependence relative to Hall A. Distinguish evidence for an overall scale shift, uncertainty on that scale and point-to-point scatter. Decide the scope of discussion on scientific grounds.

**Decision** Approved limited normalization sensitivity study   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Prioritize comparing Lee with a freely floating normalization against omitting Lee entirely. Retain 31% as nominal and hold point errors fixed across scale tests (5%, 10%, 20%, 31%, free). Compare radii, form factors, ratio, hall disagreement and fitted scale. Report a shape constraint only if supported by the results.

### 08 · Investigate the Georges energy dependence

**Location** II, V   |   **Review** B

Check the 22 selected points near 7.38 GeV against the original workbook and the four usable bins per setting. B reports data/BH near 1.094 versus 0.933 and 0.944 at higher energies. Compare the shared scale, energy-specific pulls and omission using actual point errors. Track Hall A χ² and T separately.

**Decision** Approved with especially limited scope   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Check the three energy ratios with corrected inputs. Compare one common 3% scale with 3% per energy and briefly check the 7.38 GeV omission. Record Hall A χ² and the hall fit improvement. Stop there. No new cuts or extended investigation.

### 09 · Compare radiative corrections and two-photon exchange

**Location** II, V   |   **Review** A

Inventory radiative prescriptions, acceptance and bin-centering models by experiment. Trace EMFFs and CFFs already used in those corrections. Examine whether coherent corrections or omitted lepton–proton box contributions could affect separation or the matched offset. Distinguish quantified effects from plausible mechanisms.

**Decision** Approved with reduced scope   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Brief literature and documentation check only. At most one manuscript sentence mentioning possible effects of residual radiative corrections and two-photon exchange. No experiment-by-experiment systematic audit or numerical study.

### 10 · Test bin averaging at the BH peaks

**Location** II, V   |   **Review** A · B · C p. 7

Compare BH at the reported means with bin averages using native widths and any published corrections. Vary the smallest folded φ bins and check migration across the 5% cut. B’s 15° test found mostly below 0.6%, up to 3.4%. It did not integrate over xB, Q² or t. Avoid correcting a bin twice.

**Decision** Declined dedicated study   |   **Date** 2026-12-31   |   **Follow-up** Optional wording with 09

No bin-averaging calculation, azimuthal exclusion test or systematic audit. Optionally mention residual bin-centering effects in the same sentence as radiative corrections. Avoid claiming every measurement was corrected without verification.

## 03 · Test the finite-transfer result

Establish what drives the ratio and what survives without any extrapolation.

### 11 · Benchmark fixed elastic form factors

**Location** IV, V   |   **Review** A · B

Fit Kelly, AMT and Ye with only the six normalizations floating. Report total and per-experiment χ² on identical rows and weights beside the free EMFF fit. Repeat the four-experiment comparison separately. Quantify the endpoint deviations at −t = 0.909, including R ≈ 1.45 versus Kelly ≈ 0.93 and the conditional profile.

**Decision** Approved in full, high priority   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Compare fixed Kelly, AMT and Ye with free IP2/CF2 on nominal, no-Saylor and Reviewer B four-experiment samples. Within each sample keep rows and weights identical and reprofile the remaining scales. Report total and individual contributions, normalization shifts and endpoint deviations. Consider a compact main-text table.

### 12 · Repeat the fit omitting each experiment

**Location** II B, IV, V   |   **Review** A · B · C p. 2–3

Resolve the missing Saylor omission result. Refit each subset’s scales and report N, χ²/ndf, T, R at 0.50 and 0.695, both electric fits, their mean and rM. Start with Saylor and Lee. Compare all six rows with C p. 2. Consider reporting both Saylor samples or changing the reference sample. No subset inherits the nominal intervals.

**Decision** Approved in full, high priority   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Repeat all six omissions, reprofile scales, retain both electric estimates and their mean, and save complete curves. Timothy favors including the omission table in the main text and leans toward full parallel fits with and without the retained Saylor measurements, particularly for the GE, GM and R plots. Coordinate with 04, 07, 08, 11, 13 and 14. Final figure scope pending.

### 13 · Check why the Saylor omission affects observables differently

**Location** IV–VI   |   **Review** A · B · C p. 2–3

Verify C’s R(0.50) shift 1.124 → 0.968 and T = 61.60 after omission. IP3 rises 0.9159 → 0.9286 fm while CF2 falls 0.8839 → 0.8685 fm. Test the cancellation in their mean with paired trials. C finds 6/1,000 BH and 0/1,000 KM15 absolute ratio shifts as large. Record exploratory selection and covariance limits.

**Author note · 2026-12-31** Consider showing all principal curves with the retained Saylor sample and with Saylor omitted entirely. Scope open.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Consolidate with 12 after explicit unfreeze

Use paired BH, Kelly + KM15 and Kelly + GK16 trials to assess shifts in GE, GM, R, individual and averaged electric radii and magnetic radius. Keep estimators common for the direct comparison. Independently validate estimator performance and calibrate conditional intervals without Saylor. Do not transfer full-sample errors.

### 14 · Compare directly with polarization transfer

**Location** IV, Fig. 2   |   **Review** A · B · C p. 2

Overlay Zhan et al. Table 2 at measured transfers, with uncertainties and nominal and no-Saylor curves. Check R(0.494) = 1.121 versus 0.9286 and R(0.695) = 1.249 versus 0.9122. Quantify deviations in GE and GM with elastic uncertainties and TPE conventions. Establish what fails within the measured region.

**Author note · 2026-12-31** Timothy considers direct polarization measurements a high priority. Discuss scope before implementation.

**Decision** Approved in full, very high priority   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Prioritize the three-panel GE/GD, GM/(μp GD), μp GE/GM figure with and without retained Saylor, independently calibrated conditional bands and elastic references. Compare Zhan and other relevant polarization data at measured transfers. Keep polarization independent of primary fits. Coordinate with 12–13. Assess individual elastic determinations, uncertainties and conventions.

### 15 · Profile an external constraint on the ratio

**Location** IV, VI   |   **Review** A · C p. 2

Fix R(0.494) to 0.9286 and refit the remaining shape parameters and scales. Verify C’s costs of 19.63 and 0.59 with and without Saylor. Distinguish a single fixed-value profile from an elastic fit with errors and correlations. Consider fitting one form factor for the radius comparison with the external input explicitly identified.

**Decision** Approved as diagnostics only, high priority   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Evaluate the existing EP-only ratio profiles at each of the eight Zhan central values separately with and without Saylor. Consider overlaying polarization bands on contours. Report compatibility costs separately. Keep all form factor and radius extractions EP-only. No external constraints, combined fits or fixing a form factor to elastic measurements in the extractions.

## 04 · Test the reaction description

Keep fixed-sample fits distinct from changes in which measurements enter.

### 16 · Refit measured cross sections with all three terms

**Location** III–VI   |   **Review** A · B · C p. 5

Keep the 1,152 rows and h = 0.05 fixed. Recompute BH and the elastic dependence of interference at every step with fixed CFFs. Compare pure BH, KM15 and a GK16 stress test in χ², T, R and both radii. Check C’s KM15 χ² = 1095.80, T = 55.48, R(0.50) = 1.180 and rE = 0.863 fm. Discuss nominal versus comparison fit and repeat at h = 0.

**Decision** Approved in full, very high priority   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Run all 12 combinations of BH only, full KM15 and full GK16, with and without retained Saylor and h = 0.05 or 0. Keep selection fixed within samples and reprofile scales. Compare individual contributions, hall disagreement, form factors and radii. Leave the primary extraction undecided pending investigation. A full reaction fit may replace BH only. Preserve EP-only extractions.

### 17 · Distinguish phase injection from fitting a residual

**Location** VI E   |   **Review** C p. 5

Compare unit modulus at +9.40° and modulus 0.884 at the same phase. Verify the fitted-data rE values near 0.838 and 0.839 fm. Explain why adding a residual to generated data and attributing measured yield to it can shift radii oppositely. Check dispersion and helicity constraints before a physical interpretation. No 1σ meaning follows from the outside-sample minimum.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Consolidate with 16 after explicit unfreeze

Include both phase modifications with and without retained Saylor and a limited continuous phase scan at unit magnitude. Track radii, ratio, objective and hall disagreement. Diagnostic only. No phase inference or tuning to spectroscopy.

### 18 · Use Hall A separations to check cancellation

**Location** II C, V   |   **Review** A · C p. 5

Locate Defurne 2017 and Georges energy-separated harmonics or CFF fits. Establish actual overlap and convention compatibility, then reconstruct signed (DVCS + INT)/EP and its uncertainty where possible. Compare to the 5% condition for the selected bins. Separate evidence about the full dataset from evidence about Case C.

**Decision** Approved, high priority, conditional on readily available numerical information   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Use readily available published or on-hand numerical results only. No new CFF extraction and no further outreach to Carlos or Maxime. Limit conclusions to supported kinematics and uncertainties. If inputs are insufficient, document the limitation and stop.

### 19 · Cross-check with helicity differences

**Location** II C   |   **Review** A

Where polarized measurements exist, compare measured helicity differences or abs(Δσ)/σ at the selected kinematics with predicted imaginary interference. Check conventions, polarized DVCS terms and errors. Discuss use as a diagnostic or an additional cut, distinguishing it from a direct bound on unpolarized contamination.

**Decision** Approved, limited diagnostic only   |   **Date** 2026-12-31   |   **Follow-up** Consolidate with 17 after explicit unfreeze

Use readily available helicity differences or published beam-spin asymmetries to check phase variations. No additional asymmetry cut, new CFF extraction or extended investigation. Stop if suitable comparisons are not readily available.

### 20 · Restore the omitted interference harmonics

**Location** II, VI   |   **Review** A · C p. 5

At fixed KM15 and Kelly, compare BM10tw2 with BM10 cosine terms n = 2, 3. Verify 58 lost, 19 gained and 1,113 retained, then report Case C changes, R, T and radii. Separately assess alternative PARTONS expressions, kinematic power corrections and Defurne’s higher-order evidence. This test alone does not vary independent higher twist or gluon transversity.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Consolidate with 16 after explicit unfreeze

Test available n = 2, 3 terms in selection and fixed-sample fits with KM15 and GK16, with and without retained Saylor. Nominal prescription open. Timothy leans toward including the terms if straightforward and consistent with the implementation. Distinguish these from independent amplitudes. Defer alternative formalisms and new CFF extractions.

## 05 · Check selection and weighting

Identify shared inputs before interpreting model agreement or a fit minimum.

### 21 · Trace dependence on earlier data and elastic inputs

**Location** I–II   |   **Review** A · B · C p. 1,11

Map Jo and Defurne inputs to the actual KM15 fit, distinguish Gepard’s inherited Kelly treatment from the original fit, and check Jo and Saylor elastic normalizations. Identify the elastic basis of the shape library. Contrast later data or independent CFFs with shared data. Quantify possible selection bias separately from direct cuts on measured agreement.

**Decision** Approved, moderate priority   |   **Date** 2026-12-31   |   **Follow-up** Consolidate with 12–13 after explicit unfreeze

Document shared KM15 inputs, elastic prescriptions, experimental normalizations and generating shapes. Add two robustness samples excluding Jo and Defurne (2015), first with retained Saylor (590), then without (448). Account for changed coverage. No KM15 refit. Address elastic feedback under 22.

### 22 · Test feedback from the extracted form factors

**Location** II C   |   **Review** A · C p. 5,10

With fixed CFFs replace Kelly in BH and INT by the fitted curves. Check C’s 45 selected points leaving, including 12 Hall A, and count additions. Compare the AMT and Ye changes of at most seven. Separate membership changes from refits on new fixed lists. Consider how any GPD moment constraints link elastic and Compton inputs.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** After explicit unfreeze only

Check departures and additions with both fitted curves, refit on fixed revised lists, then perform one additional selection iteration to assess stability. Diagnostic only. Keep external selection pending results. No simultaneous GPD fit.

### 23 · Make the cancellation and composition visible

**Location** II, Table I   |   **Review** A · B · C p. 1,8

Verify Case C 657/1,152 including all 241 Hall A, GK16 retention 89/657 and signed Hall A contributions around ±14–17%. Check the 493 common points by experiment (234 Jo, 78 Saylor, 181 Lee), zero common Hall A and 68 Georges selected by GK16 alone. Keep the poor Hall A GK16 fit visible. Define the common-transfer weights behind 89% versus 8%.

**Decision** Approved with high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Presentation and verification. Emphasize cancellation, Hall A composition and GK16 limitations.

### 24 · Compare competing definitions of the nominal sample

**Location** II, VI D   |   **Review** A · B

Compare full, A, A′, A+B, C, GK16 and intersection choices with experiment counts, transfer reach, Hall A fraction, fit failures and loss of separation. Check rE ≈ 0.731, 0.768, 0.916 and 0.808 fm for A, A+B, C and intersection. Discuss the trade-off between cancellation dependence and kinematic leverage before choosing a baseline.

**Decision** Approved with high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Update alternative selections using final prescriptions. Summarize populations, coverage and results in a compact table.

### 25 · Test measured-yield weighting and the 5% allowance

**Location** III A, VI D   |   **Review** A · B · C p. 7

Identify dependence on measured y in the scale subtraction and h term. Compare observed, Kelly-based and iterated prediction-based errors, including multiplicative terms. Check the 0.008 fm shift and potential downward weighting bias. Distinguish ε from h, document fixed replica weights and no independent h draw. Compare coherent alternatives and justify any nominal prescription.

**Decision** Approved with high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Test measured versus prediction-based weights. Coordinate with the separate coupled h = ε scan and fixed-h comparison.

## 06 · Explain the hall comparison

Separate the global fit improvement from the direction and origin of the discrepancy.

### 26 · Calibrate the first quoted fit minimum

**Location** IV–V, Table III   |   **Review** A · B · C p. 7

Place 1157.09/1148 = 1.008 beside the simulated BH and KM15 totals near 918 ± 38 and 982 ± 41. Reconcile contributions relative to KM15 (Saylor +196, Hall A +115, Lee −110, Jo −25) versus BH. Check all six scale multipliers against C p. 7 and report pulls. Reconcile A/B’s standardized offsets with C’s caution about Gaussian significance for this weighted objective.

**Decision** Approved in full   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Presentation. Calibrate the first fit minimum immediately and report contributions and scales. Avoid Gaussian significance claims.

### 27 · Check the stability of the hall improvement T

**Location** V, Table IV   |   **Review** A · B · C p. 2–3,5

Compare the three parameterizations, separate normalizations and the four added shape parameters. Check B’s Jo versus Hall A T ≈ 62.5 and 48–54 omitting individual Hall A measurements against the appropriate subset. Compare full-reaction T and paired tails. Distinguish KM15 maxima from the GK16 exception and report boundary fits.

**Decision** Approved with high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Consolidate with 12, 13 and 16. Summarize robustness across models, families and omissions concisely.

### 28 · Reconstruct the matched cross-section difference

**Location** V   |   **Review** A · B · C p. 3

Near 0.30, rebuild 28 Hall A points in five scans. Check 356 links to 68 distinct Hall B neighbors, equal-scan averaging, 17.04 points before and 10.12 after normalization, and the 3.25–17.47 scan spread. Rebuild without Saylor (55 neighbors, 9.63 points). Refit scales and preserve reused neighbors in paired simulations. Mark the absence of matches near 0.50.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Consolidate with 12–13. Verify matched comparisons and paired trials with and without Saylor, preserving shared neighbors.

### 29 · Predict the residual for those same matches

**Location** V   |   **Review** A · B · C p. 3

Compute KM15 and GK16 EP/BH differences for the actual matched estimator before and after scale fitting. Compare the five differences and simulated average distributions with the observed offset. Check C’s +0.96 ± 3.22 points for KM15. Vary tolerances and account for unmatched beam energy, xB, Q², φ and acceptance before attributing a cause.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Combine with 28. Compare KM15 and GK16 for those matches, briefly vary tolerances and discuss residual kinematic differences.

### 30 · Compare signs and locations of the disagreement

**Location** V, Fig. 3   |   **Review** B · C p. 3,9

Plot measured/Kelly BH versus −t and folded φ by experiment, including Jo’s rise and Defurne’s fall. Verify where predicted ΔS and the data have opposite signs, with uncertainty and the same weights. Contrast full and local fits at 0.20, 0.30 and 0.50. Distinguish an improvement in T from reproducing the observed direction.

**Decision** Approved, moderate priority, limited scope   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Combine with 28–29. Check signs and locations. Keep plots internal unless they add new physics.

## 07 · Quantify what can be separated

Check which features of the finite-transfer result are supported by the measured kinematics.

### 31 · Demonstrate the azimuthal leverage

**Location** III, VIII   |   **Review** A · B · C p. 4

Check the claim using native bin identifiers versus exact reported means. C finds 263 groups, median electric-fraction span 0.0055, 104 zero spans including all 70 Saylor groups. Compare changing electron kinematics at fixed transfer. Define scan and setting consistently for the covariance tests. Options include showing the evidence or narrowing the concluding claim.

**Decision** Declined   |   **Date** 2026-12-31   |   **Follow-up** None

Skip the study and do not restore the removed azimuthal discussion. Preserve manuscript space.

### 32 · Test a local 15% ratio counterexample

**Location** III, IV   |   **Review** C p. 4

Verify the 62 points at 0.46–0.54 with electric fractions 0.20016–0.46859. For k = 1.15 and D = 1 + 0.335(k² − 1), multiply GE by k/√D and GM by 1/√D. Check the largest net discrepancy of 4.085% and distinguish the local algebraic illustration from a global reaction model.

**Decision** Approved, very high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Verify the 15% ratio counterexample and present concisely as a local algebraic illustration of limited separation. Pair conceptually with the radius example.

### 33 · Separate the local electric fraction from the global sum

**Location** III–V   |   **Review** A · C p. 4,8

Compare the single-point fraction with the short-axis weight a determined across the fit. Consider the determinant 16(Σw)² Varw(f) for independent fractional-response weights and fixed scales. Specify its assumptions and profile scales for experimental precision. Discuss putting S beside its first use and retaining one compensation example and the contours.

**Decision** Approved, minor wording only   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Distinguish the local fraction and global weight in one sentence. Keep contours. Omit determinant and use 32.

### 34 · Define successful fits and local precision

**Location** III, VI   |   **Review** A · B · C p. 7,11

List parameter ranges, signs, poles, positivity, convergence criteria, treatment of boundaries and zero slopes. Give failure counts by truth, ensemble and denominator, including unsupported subsets. Define the local magnetic error and the paired draw scheme. Distinguish failures from valid boundary results and check agreement with C’s unconstrained or differently bounded fits.

**Decision** Approved, moderate priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Document criteria, boundaries and failures in companion and final audit. Keep main text brief.

### 35 · Validate contour and band interpretation

**Location** IV, Figs. 1–2   |   **Review** C p. 7

Check which existing trials apply to the corrected sample and fit. Report truth inclusion for pointwise one-parameter profiles and joint contours before using nominal coverage language. Separate ideal Gaussian Δχ² levels from empirical coverage with h included only in the fit. Keep correlations across transfers explicit.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Consolidate with 12–14. Verify coverage for corrected samples with and without Saylor. Distinguish pointwise, joint and simultaneous coverage.

## 08 · Bound the radius claim

Separate the slope of the plotted curve from the estimator and its conditional error.

### 36 · Compare earlier forms on common inputs

**Location** III, VI A   |   **Review** A · C p. 8

Pair the noiseless Kelly check (0.863 → 0.806 fm) with data fits using identical selections and uncertainties. Give raw χ² and free-parameter counts for dipoles, fixed-F2 and Sachs forms. Relate the ≈0.03 fm recovery error to the historical 0.035 fm separation. Assess how far the example can explain earlier small radii without a universal bias correction.

**Decision** Declined   |   **Date** 2026-12-31   |   **Follow-up** None

Existing discussion of the two earlier EP extractions suffices. No additional historical comparison study or table.

### 37 · Clarify which fit supplies each radius

**Location** IV, VI   |   **Review** A · C p. 6

Identify the IP2/CF2 slopes (0.879, 0.857 fm) separately from the two-fit electric mean (0.900 fm). Discuss a common estimator with correlation versus separate marginal results without a joint uncertainty. State the 0.110–0.909 validity interval and the extrapolated CF2 zero near 1.9. Link the distinction to Fig. 2 and the radius equation.

**Decision** Approved, high priority, textual only   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Keep optimized estimators. Identify slopes versus reported radii, finite interval and extrapolation limits. Clarify marginal uncertainties.

### 38 · Check the counterexample’s baseline and scope

**Location** Abstract, VI A   |   **Review** A · B · C p. 6

Verify each curve’s 0.06496% maximum relative to IP2 versus 0.12991% between extremes relative to IP2. Check radii, crossings and fixed-scale costs. Explain the chosen endpoints and the role of the data gap in any channel. Compare the ∼0.28% difference near 0.03 with available elastic constraints. The endpoints carry no statistical probability.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Verify and correct reference-relative versus pairwise differences throughout, including abstract. Retain the illustration and explain endpoints.

### 39 · Check timelike behavior and physical admissibility

**Location** VI A, Fig. 4   |   **Review** C p. 6

Examine the square-root discontinuity near z = −1 against the two-pion P-wave threshold. Check P(−1) and its derivative using C p. 6. Consider a spacelike-only qualification in text and caption or a new test about a dispersive baseline with fixed low-mass spectrum and documented coefficient constraints.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Briefly qualify spacelike illustration and timelike threshold limitation. No new dispersive analysis.

### 40 · Extend and challenge the generating grid

**Location** III, VI B   |   **Review** A · C p. 6–7

Compare the upper limit 0.941 and alternative 0.953 fm with the 0.92 ceiling. Consider extending to ≥1.0 fm. At fixed fitted slopes, check GE = 0.2249 and GM/μp = 0.1546 at 0.909 against 0.1714–0.1891 and 0.1814–0.2031. Test fitted-like and independent higher curvature, including shapes outside the library. Report bias and coverage by channel.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Extend generating radii to 1.00 fm. Timothy particularly supports this extension. Initially keep limited EP-like shape stress tests separate from the physically motivated ensemble.

## 09 · Present uncertainty and future tests

Decide which intervals, sensitivity summaries and projections the evidence supports.

### 41 · Explain the uncertainty construction

**Location** VI B, Fig. 5   |   **Review** A · B · C p. 7,9

Describe equal grid weighting, 324 versus 144 inputs and signed-quantile inversion. Explain raw electric errors versus locally scaled magnetic errors. Distinguish assumed-mixture coverage, frequentist coverage at fixed truth and a Bayesian interval. Report held-shape results 64.9% and 61.5%, electric span 41–90%, and verify the magnetic span including the low edges. Define bars and withheld shapes.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Coordinate coverage with 13, 35 and 40. Explain conditional calibration concisely and put details in companion or supplement.

### 42 · Distinguish conditional intervals from model shifts

**Location** VI B–E   |   **Review** A · B · C p. 7

Contrast shared noise at fixed estimator (0.900) with fitting the covariance (0.953). Put 0.869 and 0.808 alternatives in context. Compare the 0.84087 fm injection tail of 2–20/200 with a possible 95% interval. Decide how prominently to quote radii. Avoid a Gaussian puzzle significance or quadrature combination of shifts without a probability model.

**Decision** Approved, very high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Present sensitivity shifts together, separate covariance in generation from covariance in fits, and investigate conditional 95% intervals with sufficient replicas. No unsupported quadrature or spectroscopy significance.

### 43 · Consolidate the stability and covariance displays

**Location** VI, Fig. 6   |   **Review** A · C p. 7–9

Compare a single variation plot for rE, rM and R(0.50) with the existing tables. Include cut, h, covariance sharing, CFFs, phase and cases. Distinguish changes to data fits from injection biases. Plot paired shifts relative to 5%, show sample counts, and reduce the 27-window search to its interpretation and trial limitations.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Consolidate sensitivity displays for radii and ratio, separate refits from injections, shorten stability discussion.

### 44 · Decide the basis for a low-transfer forecast

**Location** VII A, Table VIII   |   **Review** A · B · C p. 8,10–11

Check collaboration clearance for internal BSA and cross-section inputs before circulation. Options include a documented forecast, one qualitative paragraph, public luminosity and acceptance estimates, or omission. If retained derive the yield scaling, exposure, polarization, background, efficiency, migration and overlap assumptions. Source the 3% and 5.6% terms and round projections.

**Decision** Approved, moderate priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Qualitative only. Link the possibility of a proton-untagged low-transfer measurement to the demonstrated difficulty of extrapolation. Omit detailed forecasts and quantitative projections.

### 45 · Clarify the positron discriminator

**Location** VII B, Fig. 7   |   **Review** A · B · C p. 8–9

Separate the >1.10 ratio implied by Case C from the model predictions. Verify Hall A medians 1.295 versus 0.895 and opposite signs at 239/241. Explain charge-average DVCS, relative scales and charge-odd radiative effects. Consider a labeled bound, distinct markers and sign fraction in the caption. Check placement near the discussion rather than amid references.

**Decision** Approved, very high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Emphasize the positron test in future measurements and conclusions. Distinguish the selection bound from predictions. Improve figure and briefly address experimental caveats.

## 10 · Plan the manuscript and figures

With the scientific scope settled, decide which evidence belongs in the main text.

### 46 · Set the section order and length

**Location** I–VIII   |   **Review** A · B · C p. 8,10

Compare cutting 2–3 pages and reinvesting one with B’s one-third reduction. Consider moving the BH mechanism, net criterion and electric weights earlier, combining fitting and finite-transfer results, and promoting hall consistency before radii. Compare appendices for provenance and for families, Table II, weighting anecdote, grids, failures and coverage. Keep enough motivation before using IP2/CF2.

**Decision** Approved, very high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Restructure around the physics and move technical detail to supplemental material. Aim for about two fewer main-text pages including additions.

### 47 · Refocus the introduction and literature

**Location** I   |   **Review** A · B · C p. 8,10

Consider opening with Moradi and Goharipour as proposals, followed by the study’s contributions. Compare retaining CODATA endpoints, muonic hydrogen and PRad with one modern reference and a shorter history. Verify the Mainz A1 initial-state-radiation precedent (Mihovilovič et al.). Develop the GPD moment/self-consistency link or omit the aside.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Introduce prior EP work earlier, shorten radius history, check Mainz ISR precedent and preserve author prose. Avoid an extended GPD moment discussion.

### 48 · Design an early kinematic comparison

**Location** II–III   |   **Review** A · B · C p. 4,9

Consider a −t versus electric-fraction map colored by experiment and case. Pair it with two scans chosen by an explicit overlap rule near 0.30. Plot data/Kelly BH against folded φ, mark accepted bins and overlay both full calculations. Label conventions, use original angles in fits and distinguish this purpose from the previously removed overlap plot.

**Decision** Declined   |   **Date** 2026-12-31   |   **Follow-up** None

Skip the proposed early figure. Reconsider only if an external reviewer requests it.

### 49 · Simplify the separation and ratio figures

**Location** IV, Figs. 1–2   |   **Review** A · B · C p. 2,9

Consider three contours at 0.20, 0.50 and 0.909 with constant-R directions and Kelly markers. Standardize or flag different scales. Give the ratio more space, retain one form-factor representation and add items 12 and 14. Check that only 31 points above 0.698 remain (14 Saylor, 17 Lee). Identify the contributors and the slope of the plotted curve.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Combine with 14–15. Retain three form factor panels, reduce contours to one representative row, consider 0.494 and verify sparse upper coverage.

### 50 · Align hall, slope and sensitivity displays

**Location** V–VI   |   **Review** A · B · C p. 6,9

Explain or align the extra 0.65 point, label fitted data versus simulation bars, distinguish local symbols and define ΔR_K = 100(R_B − R_A)/R_K. Consider merging hall tables, one BH row and model tails in an appendix. Keep both scales of Fig. 4, mark 0.110 for grayscale, label IP2 and print the baseline-relative maximum from item 38.

**Decision** Approved, moderate priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Combine with 38, 43 and 46 at final figure production. Standardize comparisons, labels and uncertainties. Keep both scales of the radius example.

## 11 · Prepare the draft for circulation

Resolve wording, attribution and release choices after the scientific decisions.

### 51 · Choose the final title, abstract and conclusion

**Location** Front matter, VIII   |   **Review** A · B · C p. 1,10

Compare model-dependence, method-test and question-title proposals. Build the abstract from verified counts, cancellation, elastic and hall comparisons, dipole bias, extrapolation and optional positron numbers. Discuss whether conditional radii belong there. Consider four short closing paragraphs ending with lower −t and charge reversal. Preserve the author’s third-person style.

**Decision** Approved, very high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Implement last. Retain preferred working title. Defer numerical radii in abstract pending final reaction and uncertainty decisions. Aim for four concise closing paragraphs ending with experimental opportunities.

### 52 · Separate notation and define analysis terms

**Location** Throughout   |   **Review** A · B · C p. 7,10

Resolve A/B coefficients, shape α/β and case labels, C versus Case C, polynomial versus P-pole, Gaussian z versus conformal z, scale f versus electric fraction and H versus h. Define reflected pairs, the five scans, weighted retention, the space of the 5% shape extension and the transfers for ρ = −0.41 to −0.92. Use definitions from items 31 and 34.

**Decision** Approved, moderate priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Final notation and readability pass. Keep conventional notation where clear. Do not restore discussion declined under 31.

### 53 · Audit wording, citations and numerical precision

**Location** Throughout   |   **Review** A · B · C p. 7,10

Verify Antognini 2013 for 0.84087(39) and Pohl 2010 for 0.84184(67) throughout. Check Bias, Gepard and GepardCode. Fix electroproduction, steps, increase in, verb agreement and awkward BH selection phrasing. Use measurements, CFFs, pseudo-experiments and momentum-transfer consistently. Remove filler, lead with meaning, round with Monte Carlo precision and retain reproducible coefficients separately.

**Decision** Approved, moderate priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Combine with 52 during the final walkthrough. Audit references, prose and numerical precision. Preserve full coefficients for reproduction.

### 54 · Specify a reproducibility package

**Location** Appendix, availability   |   **Review** A · C p. 10–11

Discuss release of allowed data sources, code, versioned selections, exclusions, seeds and checks. Document native differentials, scale factors, nb/GeV⁴ per radian and φ_BMK = π − φ_Trento modulo 2π. Include one signed component row per hall and the numerical checks behind the figures. Distinguish restricted files from materials that can be shared.

**Decision** Approved, high priority   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Coordinate with 02. Refresh the internal archive. Prepare and check a separate potentially distributable package of permitted materials. Release venue and release itself undecided.

### 55 · Check permissions and the submission source

**Location** Back matter, release   |   **Review** A · B · C p. 10–11

Confirm affiliation, funding, acknowledgments and permission for C. Muñoz Camacho’s private communication. Review the decision in item 44 before sharing the forecast. Inspect the distribution copy for internal v9 notes, commented affiliations and private inputs. Check bibliography, cross-references, figure placement and separate readiness for colleagues, arXiv and PRC.

**Decision** Approved, final pre-submission task   |   **Date** 2026-12-31   |   **Follow-up** Deferred

Verify permissions, author details, funding, acknowledgments, private communication attribution, source hygiene and compilation for colleagues, arXiv and PRC. Follow 44 on the qualitative outlook. No outreach or distribution authorized.
