# PRC assessment and reproducibility audit

## Central result to pursue

How much of the two-dimensional proton electromagnetic response can existing unpolarized exclusive photon cross sections separate after normalization and non-BH uncertainties are profiled? Lead with that measurement at finite u = |t|. Present the radii as a test of extrapolation and external information. The lower edge is 0.110 GeV². Small inter-family spread alone cannot demonstrate independent measurements of both Sachs factors. A useful outcome even with weak separation is the best measured linear combination and a quantitative limit on the orthogonal combination.

## Earlier work and priority

* [Investigate fit failures](https://chatgpt.com/c/6a90720b-5c04-83e9-b00d-b4a9a65ac372) contains the proton implementation and later neutron extension. [Related convergence reminder](https://chatgpt.com/c/6a95715d-2540-83ea-b1f1-0fc3e17689cf) concerns bias from discarding higher orders.
* [Journal submission for radii](https://chatgpt.com/c/6a96f704-211c-83ea-95ff-36702914704d) covers an early letter. [Replica Case Analysis](https://chatgpt.com/c/6a9b061e-3a7c-83ea-af61-7bb2f1b1674d) covers interpretation of sensitivity plots. The later local Codex thread “Locate DVCS form factor conversation” recovered the September files.
* [Moradi et al., PRD](https://doi.org/10.1103/c8q9-vxtn) used Jo, nested selections and dipole, P-pole and fixed-Kelly comparisons. Their [Table V](https://arxiv.org/pdf/2512.06554) spans 0.779–0.815 fm for rE across Fits 5–8. Reproduce it using their error convention before introducing correlated scales.
* [Goharipour et al., PRD](https://doi.org/10.1103/myvz-hlyp) already tested several parameterizations including fixed F2. Their [Table I and Saylor scan](https://arxiv.org/pdf/2607.04481) include two representative thresholds, 0.265 and 0.343 GeV², retaining 193 and 142 points. They discuss values systematically below CODATA. Revise the draft's dipole-only characterization and distinguish numerical agreement from statistical compatibility. The shared data preclude an independent validation claim. The present Hall A 2017 selection gives 8/41/32 versus 8/42/32. Resolve the middle energy through row IDs, phi pairing, beam energies, rounding, KM15 version and exact selection. No third dedicated paper by this group surfaced in the search.
* [Hayward and Griffioen, Nucl. Phys. A (2020)](https://doi.org/10.1016/j.nuclphysa.2020.121767) optimized fit form and upper momentum-transfer limit together. Restore that second dimension using the [bias–variance study](https://arxiv.org/pdf/1804.09150) as precedent. Evaluate upper u limits 0.20, 0.30, 0.45, 0.60 and 0.91 GeV² where identifiable. Report lost experiments, effective rank and validation error at each limit. The lowest reachable u is much higher here. Truth-menu win frequencies and signed corrections are additional assumptions.
* Add the Georges and [Lee](https://arxiv.org/abs/2608.20585) samples sequentially after matching the earlier four experiments. Show the change in the profiled covariance and held-out predictions at every step. Quantify the effect of adding 12 GeV data separately from changing the parameterization and error model.

## What the September 5 archive supports

I loaded the six current experimental tables, checked every xB, Q², u and phi against the archived all-sample kinematics and used the cached KM15 predictions and BH quadratic coefficients with the current fit functions. The selected counts reproduce the manuscript. The table gives local refits with Hessian errors in fm, conditional on the listed model. No fresh PARTONS or full replica production was run.

| Sample | Fit | χ²/ndf as coded | rE | rM |
|---|---|---:|---:|---:|
| 1202 restricted | CF2/IP3 | 0.999 | 0.8769 ± 0.0238 | 0.8482 ± 0.0314 |
| 1202 restricted | CF2 + Kelly F2 | 1.006 | 0.8364 ± 0.0107 | 0.8389 ± 0.0038 |
| 1202 restricted | CF2 + YAHL18 F2 | 1.010 | 0.8402 ± 0.0106 | 0.8368 ± 0.0038 |
| 1060 without Saylor | CF2/IP3 | 0.853 | 0.8628 ± 0.0285 | 0.8604 ± 0.0348 |
| 1060 without Saylor | CF2 + Kelly F2 | 0.853 | 0.8496 ± 0.0133 | 0.8437 ± 0.0048 |
| 1060 without Saylor | CF2 + YAHL18 F2 | 0.851 | 0.8502 ± 0.0130 | 0.8405 ± 0.0047 |
| 1202 restricted | CF2/IP3 without extra 5% error | 1.332 | 0.8989 ± 0.0216 | 0.8145 ± 0.0272 |
| 1060 without Saylor | CF2/IP3 without extra 5% error | 1.120 | 0.8854 ± 0.0262 | 0.8150 ± 0.0306 |

The final two rows retain the 5% sample. Removing only the diagonal error is a stress test. The nominal shift in rE from imposing Kelly is −0.0405 fm, comparable to the entire historical radius difference. Saylor inclusion shifts rE upward for the free fit and down for fixed F2. Quantify these changes with paired replicas. For fixed F2, GM = GE + (1+τ)F2, so the magnetic radius inherits external information. Propagate external covariance or label the small errors conditional. Kelly and YAHL18 share elastic information.

The draft's September 4 median pair (0.873, 0.824) differs from the September 5 signed-bias-corrected modes (0.8884, 0.8226). The later electric median is 0.8881. Its mode-centered shortest contiguous 68.3% interval is [0.8438, 0.9318]. Every one of 13,824 entries in radius_bias_variance_study.csv requests only two replicas. The paired threshold table has two draws across five thresholds, hence sample covariance rank at most one. Neither the quoted intervals nor a covariance-subtracted systematic are ready. The archived raw versus excess envelopes are 0.0223 versus 0.0206 fm for rE and 0.0234 versus 0.0230 fm for rM. These do not justify a substantial reduction.

## Work to do before a production run

1. **Audit data and conventions.** Compare Gepard 98's 1,933 loaded rows with the stale 2,640 comment. Check whether Jo and Saylor overlap in events or share calibrations. Inspect Saylor line 3002 (malformed at u=1.412), 40 valid rows with systematics above 100%, and the +8.82% fitted scale on predictions under the 4% prior. Avoid attributing the discrepancy to reconstruction without evidence. Show full, excluded and both published cuts. Prefer the five-sample control as primary if the shape discrepancy remains unexplained. Resolve Lee's three negative residual variances under 31% subtraction. None passes the nominal cut. Audit the published normalization decomposition and document that Georges uses total systematics pointwise plus a free scale. Compare grouped energy/setting nuisances. Count Gaussian constraint observations consistently in ndf.
2. **Replace an assumed purity error with tested alternatives.** dataset_point_errors adds (0.05 times measured cross section) squared to the variance, hard-coded on in several final paths. This links weights to fluctuations. Compare reference-prediction scaling and coherent residual templates by dataset and angle. Inject DVCS plus interference into pseudo-data while selecting with a different model, including points with large cancelling components. Account for KM15 training overlap. Validate BH-only units, flux, helicity averaging, radians, phi mapping and bin centering at identical points first. Archived Georges profiled χ² per point is about 9 and 10 million for VGG99 and GK16 versus 2.10 for KM15. Investigate outliers and implementation before drawing physics conclusions. Check integration near propagator peaks, radiative corrections and elastic input dependence in published bin corrections. Keep threshold selection and contamination uncertainty distinct.
3. **Measure separation.** In u bins use F1²+τF2² = (GE²+τGM²)/(1+τ) and (F1+F2)² = GM². Fit local GE² and GM² with explicit within-bin variation. Profile shared scales, plot both eigenvectors and confidence ellipses, and publish the covariance across bins. Show leave-one-experiment-out changes. Use a flexible bounded z expansion as an independent shape test. Flag regions relying on smoothness. PRad is an extrapolation comparison. The elastic overlay routine uses one selected fit, while the interpolation plot averages families. Align them or label each explicitly.
4. **Repair the simulation comparison.** In _closure_bootstrap_win_probabilities the group draw is shared but the truth index is redrawn inside the family loop. Draw one list of truth IDs per bootstrap for all families. A local 20,000-draw check on the archived eight families and 105 synthetic truths changed the CF2/IP3 weight from 17.72% to 16.11% and the continuous-mixture rE median from 0.8882 to 0.8895 fm. This is a diagnostic on noisy inputs. Pair pseudo-data across families too. Keep failures in the denominator, retry identical failed draws with multiple starts, inspect poles and profile slopes before rejecting high orders. Separate within-truth variance from the RMS of per-truth mean errors. The draft's current RMS expression over raw draws would include variance twice if added to variance again.
5. **Validate intervals on unseen truths.** Hold out complete shape families, vary curvature independently, fluctuate correlated scales, repeat selection, weighting and bias correction inside each outer trial. Compare raw and corrected centers, central and shortest intervals and empirical 68% and 95% coverage by truth. Win fractions measure ranking stability. They are not posterior probabilities. For a first convergence test use 300 draws per scenario and 1,000 paired threshold draws, then double or change seed. Require changes small relative to reported precision. At 1,000 trials, nominal 68% coverage has about 1.5 percentage points of Monte Carlo error. Cache BH coefficients and shared draws, vectorize the bootstrap, and parallelize across trials with one BLAS thread per worker. Separate direct KM15 production from optional PARTONS comparisons after regression testing.

## Manuscript corrections

Use u = −t and τ = u/(4Mp²) throughout, with Q² = −q² reserved for lepton virtuality. Differentiate in u. For normalized Sachs factors write P = 1 + Σ aᵢuⁱ, IP = 1/P, CF = 1/(1+a₁u/(1+a₂u/…)), D1 = (1+a₁u)⁻². The slopes are a₁, −a₁, −a₁ and −2a₁. Specify the sign and units of the BH prefactor and the interference term in any decomposition. Define the nuisance likelihood, active family set, pilot, truth weights, correction and interval in equations. Correct “complimentary” to “complementary”. Replace the Lamb-shift description of [Fleurbaey et al.](https://doi.org/10.1103/PhysRevLett.120.183001) with 1S–3S spectroscopy. Complete KM15, Gepard, VGG, GK, PARTONS and data-release citations. Update both PRD records. Freeze one output manifest for abstract, tables, captions and conclusions. Do not promote a competitive independent radius claim without calibrated coverage.

## Reproduce the local check

From this directory run the following Python in an interpreter using the environment in README.md. The cache lives in the ignored archive.

```python
import extract_emff_from_dvcs_bh as e
from pathlib import Path
import pandas as pd, numpy as np
k=pd.read_csv('archive/bh_model_kinematics.csv')
specs=[]
for key,d,n in [('jo2015',e.load_clas6_gepard_dataset(),.05),('halla_defurne2015',e.load_halla_defurne_gepard_datasets(),.028),('halla_defurne2017',e.load_halla_defurne2017_gepard_datasets(),e.HALLA_DEFURNE2017_GLOBAL_SCALE_FRAC),('saylor2018',e.load_saylor_supplement(e.DEFAULT_SAYLOR_FILE),.04),('halla_georges2022',e.load_georges_supplement(e.DEFAULT_GEORGES_FILE),0),('pass1',e.load_clas12_pass1_csv(Path(e.DEFAULT_PASS1_CSV)),.31)]:
 h=k[k.dataset==key].reset_index(drop=True)
 d=d.reset_index(drop=True)
 for c in ['xB','Q2','t_abs','phi_deg']:
  np.testing.assert_allclose(h[c],d[c],atol=1e-8)
 for c in ['bh_A','bh_B','bh_C']:d[c]=h[c]
 mask=abs(1-h.km15_bh/h.km15_ep)<=.05
 if key=='saylor2018':mask &= h.t_abs>=.343-1e-12
 print(key,mask.sum())
 specs.append(dict(key=key,kind=key.replace('halla_georges','georges'),label=key,norm_frac=n,unconstrained_norm=n==0,data=d[mask]))
for s in [specs,[v for v in specs if v['key']!='saylor2018']]:
 for f,a,b in [(e.fit_sachs_family_multi_measurements,'E:CF2|M:IP3',True),(e.fit_sachs_ge_family_fixed_kelly_f2_multi_measurements,'CF2',True),(e.fit_sachs_ge_family_fixed_yahl18_f2_multi_measurements,'CF2',True),(e.fit_sachs_family_multi_measurements,'E:CF2|M:IP3',False)]:
  t=f(s,a,add_moradi_bh_systematic=b)
  print(f.__name__,b,*[t[x] for x in ['valid','N','chi2_ndof','rE_fm','rE_fit_err_fm','rM_fm','rM_fit_err_fm']])
```

