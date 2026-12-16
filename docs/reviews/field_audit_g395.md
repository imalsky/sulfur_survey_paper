# Independent review of the NIRSpec reduction recipe

## A. Verdict

**The recipe is a defensible starting point for a homogeneous transmission-spectrum survey. I would retain most of it, but I would not yet approve it as a fully validated, unattended production reduction.**

The extraction is recognizably a BOWIE-ALIGN Eureka! reduction, particularly the HAT-P-30b variant. The three major scientific decisions made by the maintainer are also defensible.

| Decision | Verdict |
|---|---|
| Shared orbital geometry across detectors and visits | **Keep.** There is direct published precedent, and it is particularly appropriate for a homogeneous retrieval survey. |
| Fixed quadratic limb darkening from 3D Stagger | **Keep as the nominal analysis.** Test sensitivity to the stellar model and coefficient treatment. |
| Independent fitted error multiplier for every light curve | **Keep.** Supplement it with correlated-noise diagnostics. |
| Automatic residual-based step search | **Replace before further production use.** |
| Eureka! 1.4, jwst 2.0.1, CRDS 1535 | **Keep pinned.** The project's own controlled comparison supports using the newer calibration. |
| Identical extraction settings for all planets | **Keep as a starting configuration**, with documented exceptions based on detector diagnostics. |
| Current convergence and acceptance tests | **Strengthen.** They do not establish that a spectrum is scientifically reliable. |

The most important finding is that **the BOWIE-ALIGN papers do not prescribe one immutable Eureka! configuration**. Their common reduction was primarily Tiberius. Their Eureka! analyses deliberately varied extraction, outlier rejection and limb darkening between targets. Kirk et al. explicitly explain this in [arXiv:2612.07154, Appendix A.2](https://arxiv.org/abs/2612.07154).

A second important finding is that some of the most consequential problems can already be demonstrated in the saved survey products. They are not hypothetical objections to the recipe.

I made no file changes. I inspected the papers, driver, installed Eureka! source, existing reduction products and posterior samples, and performed additional numerical checks entirely in memory.

---

## B. AGAINST items, ranked by expected scientific effect

The rankings below concern risk to the **shape and uncertainty of the transmission spectrum**, particularly after a constant detector offset has been marginalized in the retrieval.

### 1. Automatic detection and treatment of flux steps

**Risk: hundreds of ppm, potentially several bin uncertainties, wavelength-dependent.**

The current search has no convincing published precedent in the papers I checked.

There *is* published precedent for automated identification of a tilt using a diagnostic independent of the transit flux. Alderson et al. used a running median of the spatial PSF width to locate the largest discontinuity and subsequently modeled a step. They also removed the integration containing the transition.

- [Alderson et al., arXiv:2211.10488, Methods, fitting pipelines 5 and 11](https://arxiv.org/abs/2211.10488)
- [Ahrer et al., arXiv:2509.12479, §§3.1.2–3.1.3](https://arxiv.org/abs/2509.12479)
- [Carter & May et al., arXiv:2407.13893, Methods, White Light Curve Analysis and Spectrophotometric Light Curve Fitting](https://arxiv.org/abs/2407.13893)

I found three concrete problems in the survey data.

| Observation | Finding from the saved products |
|---|---|
| WASP-39b | Integration 270, counting from zero, has a white-light residual of approximately **+1,188/+978 ppm** on NRS1/NRS2 in my reconstruction. It is the integration containing the tilt transition. |
| TOI-1130b | The three exposures contain 891 integrations each. **Neither exposure boundary is eligible for the proposed step search on either detector.** Both fall within the contact-exclusion windows. |
| WASP-96b | Only **six candidate times per detector** survive the 60-integration/contact restrictions, out of 152 integrations. |

There is also a statistical problem. The denominator in `step_search` is the variance expression for differences of independent **means**. For Gaussian samples the large-sample variance of a median is approximately \(\pi/2\) times that of a mean. Consequently, the nominal significance is overstated by a factor of approximately 1.25 even before considering temporal correlation, overlapping windows and the search over candidate times.

The repeated search does not exclude a previously fitted event, and the step-amplitude starting value of the other detector can come from a different candidate time.

**Recommended replacement**

1. Read exposure identifiers and integration times before fitting.
2. Produce a standard visit diagnostic containing normalized flux, residuals, trace position, trace width, spectral shift, background, exposure boundaries and transit contacts.
3. Examine those diagnostics across the **entire visit**, including ingress and egress.
4. Use automated change detection on trace width and position to flag candidate events for review. Use FGS guide-star information where necessary.
5. Distinguish a mirror tilt, exposure transition, stellar anomaly, pointing disturbance and isolated bad integration.
6. For a confirmed tilt, fit one physical event time with independent detector amplitudes and independent spectroscopic amplitudes. Mask the integration or integrations spanning the transition.
7. For exposure boundaries, use the known boundary times and explicitly evaluate whether separate normalization is necessary and identifiable.
8. Save a reviewed event manifest. A visit with no confirmed event should receive no step parameters.

An automatic search can remain as a **quality-control alert**. It should not independently decide which discontinuities enter the astrophysical fit.

### 2. Applying the nominal extraction without a target-acquisition and trace-quality exception

**Risk: tens to hundreds of ppm, wavelength-dependent. Particularly important for WASP-127b.**

Fu et al. report that WASP-127b was incorrectly placed in the slit and that only approximately 10% of its flux was captured. They fixed the orbital geometry externally.

[Fu et al., arXiv:2501.02081, §2.2](https://arxiv.org/abs/2501.02081)

The saved reduction independently shows why this merits a special review.

- White error multipliers are **3.13 and 5.08**.
- The fitted white NRS2 residuals correlate with the recorded spatial centroid at approximately \(r=0.44\).
- After curvature correction, the median spectral peak is around row 17 on NRS1 and row 18 on NRS2. The nominal extraction center is row 15.
- Approximately 4.7% of the usable NRS2 median-frame columns have their maximum outside the nominal nine-row aperture. Some maxima may be contaminants.
- My additional fit including the recorded position and width changes the NRS2 median depth by approximately **71 ppm**, with a **33 ppm** dispersion in the changes across wavelength.

The published work acknowledges the acquisition problem but finds the pointing sufficiently stable for its analysis. That does not automatically establish the suitability of this particular optimal extraction.

**Fix:** quarantine WASP-127b for a trace-centered extraction comparison, aperture sweep, pointing decorrelation test, external-geometry comparison and independent reduction. Introduce equivalent diagnostics for every survey visit.

### 3. No systematic correlated-noise assessment

**Risk: understated uncertainties by tens of percent in affected channels, occasionally much more.**

This is the largest general omission from the recipe.

- [Ahrer et al., arXiv:2612.07155, §2.1 and Fig. 17](https://arxiv.org/abs/2612.07155) examine excess noise over 2–60 minutes across the BOWIE-ALIGN sample.
- [Kirk et al., arXiv:2410.08116, §3 and Appendix A](https://arxiv.org/abs/2410.08116) provide white and spectroscopic residual-binning diagnostics.
- [Bennett et al., arXiv:2508.10579, §§3.1–3.2](https://arxiv.org/abs/2508.10579) propagate correlated-noise inflation into transmission-spectrum errors.
- [Mayo et al., arXiv:2501.00609, §III.1.5](https://arxiv.org/abs/2501.00609) inspect Allan-deviation plots for G395M.

The installed Eureka! fitter makes its RMS-versus-bin-size plot only when `isplots_S5 >= 3`. The template sets it to 1. The custom white fitter does not produce this diagnostic either.

My approximate ten-minute residual-binning check gives the following ratios of measured RMS to the white-noise prediction.

| Planet | White NRS1 | White NRS2 |
|---|---:|---:|
| WASP-39b | 1.18 | 1.17 |
| HAT-P-26b | 1.11 | 0.94 |
| TOI-1130b | **1.71** | **1.44** |
| WASP-127b | 1.18 | 1.27 |
| WASP-96b | 1.02 | 0.97 |
| HAT-P-12b | 1.20 | — |
| WASP-166b | **1.61** | — |

These are diagnostic estimates at one timescale, obtained from reconstructed white fits. The median corresponding spectroscopic ratios are generally close to unity. That distinction matters. White-light correlated noise can affect the orbit even when individual channels appear satisfactory.

**Fix:** retain `scatter_mult`, calculate residual-binning curves for every white and spectroscopic fit, examine cross-channel covariance, and require a further systematics or uncertainty analysis where excess noise persists. Avoid applying a second indiscriminate inflation factor.

### 4. Weak extraction-stage outlier rejection without complementary detector inspection

**Risk: approximately 50–150 ppm or more for individual contaminated bins.**

`p7thresh=60` is a genuine Eureka! demo setting. It is nevertheless unusually permissive relative to the reported NIRSpec extraction thresholds.

| Published work | Extraction rejection |
|---|---|
| May & MacDonald, GJ 1132b | 7σ/19σ |
| Bennett, GJ 1132b G395M | 20σ/30σ |
| Mayo, WASP-166b | 10σ |
| Survey | **60σ** |

Sources: [arXiv:2310.10711, §3.1](https://arxiv.org/abs/2310.10711), [arXiv:2508.10579, §3.2](https://arxiv.org/abs/2508.10579), [arXiv:2501.00609, §III.1.3 and Table 2](https://arxiv.org/abs/2501.00609).

The BOWIE-ALIGN papers' quoted 5σ rejection is not evidence that they set `p7thresh=5`. The quoted thresholds concern, at least in part, background rejection.

The potential consequence is demonstrated by the project's HAT-P-30b calibration experiment, where individual unflagged hot pixels shifted two bins by 129.5 and 63.7 ppm.

**Fix:** compare 10, 20, 30 and 60 on representative bright, faint and few-group observations. Assess the distribution of extracted residuals, bad-pixel maps and transit-depth differences. Retain 60 only if that comparison supports it. Add inspection of median spectra and two-dimensional time-series images.

### 5. Automatic rejection of a final transmission-spectrum bin based on its neighbours

**Risk: loss of a real atmospheric feature, including a sulfur feature.**

This is in `methods.md` rather than the current `compare.py`.

A real absorption feature is precisely the kind of signal that can produce a bin that differs significantly from nearby bins. The published BOWIE-ALIGN treatments predominantly identify bad detector columns, corrupted integrations and problematic wavelength channels using data-quality evidence.

See [Claringbold et al., arXiv:2601.13104, §3.1.1](https://arxiv.org/abs/2601.13104) and [Meech et al., arXiv:2503.24280, §3.2.1](https://arxiv.org/abs/2503.24280).

**Fix:** change the six-neighbour test into a flag for investigation. Drop a bin only after establishing an instrumental or reduction failure. Require a second extraction or a pixel-level investigation for any candidate in the molecular bands used by the survey.

### 6. Treating the comparison-grid pass bar as a sufficient test of the science spectrum

**Risk: acceptance of wavelength-dependent biases of tens to hundreds of ppm, or rejection of a valid reduction.**

The particular thresholds are reasonable internal targets for agreement. They are not a published field standard.

The implementation also has an important limitation. Stage 4 and Stage 5 are run on the comparison grid, while the science products use another grid. Differences introduced by binning, clipping, effective wavelength coverage and limb darkening can therefore evade the comparison.

For TOI-1130b, the published spectrum is derived by **fitting at native resolution and subsequently binning the depths**. Your comparison instead bins the flux first. Matching the nominal wavelength edges does not reproduce that experiment.

[Barat et al., arXiv:2605.02036, §III.2 and Appendix B.3](https://arxiv.org/abs/2605.02036)

There is a further implementation issue in Eureka! 1.4. `generate_LD.py` constructs interior LD bandpasses from successive lower edges of the input file. For bins with gaps or overlaps, the LD range can differ from the flux range. I verified such gaps or overlaps in the TOI-1130b and WASP-127b comparison grids.

**Fix:** retain the current thresholds as a review trigger, record unshifted offsets, inspect coherent residuals, verify actual contributing pixels, and perform a comparison that also exercises the science grid. Section C below expands on this.

### 7. Fixed chain length with no enforced convergence criterion

**Risk: commonly a few ppm for the simple spectroscopic fits, potentially appreciably larger for correlated white-fit parameters and steps.**

The chain length reproduces the HAT-P-30b white-light setting. It does not demonstrate convergence for the larger joint model.

Carter & May require at least 50 autocorrelation times. Bennett uses 250 walkers and 25,000 steps, including 5,000 burn-in steps, for the six-light-curve joint fit.

[arXiv:2407.13893, Methods, Spectrophotometric Light Curve Fitting](https://arxiv.org/abs/2407.13893) and [arXiv:2508.10579, §3.2](https://arxiv.org/abs/2508.10579).

The saved `orbit.json` files give:

| Planet | Longest estimated autocorrelation time | Retained steps divided by that time | Retained steps for 50 times |
|---|---:|---:|---:|
| WASP-39b | 127 | 15.8 | 6,350 |
| HAT-P-26b | 94 | 21.3 | 4,700 |
| TOI-1130b | 89 | 22.4 | 4,470 |
| WASP-127b | 117 | 17.1 | 5,850 |
| WASP-96b | 91 | 21.9 | 4,570 |
| HAT-P-12b | 61 | 32.7 | 3,060 |
| WASP-166b | 69 | 29.2 | 3,430 |

**None passes this conservative check.** The custom white code calls `integrated_time(..., tol=0)`, which suppresses its insufficient-length check.

I also examined all 416 saved survey science-bin chains, reconstructing the 2,000 retained steps for 50 walkers. About **335 of 416** have an estimated maximum parameter autocorrelation time exceeding 40 steps, so they fall short of 50 retained autocorrelation times. Their radius medians are much more reassuring: the median first-half versus second-half difference is approximately 0.03–0.05 of a posterior standard deviation across the targets, with the largest about 0.14.

This supports numerical stability of most bin medians, but does not certify convergence.

**Fix:** keep the walker count if desired, run adaptive extensions, require stable autocorrelation estimates, check independent starts, and retain the white chains. A practical initial budget would be 8,000–12,000 total white steps and 4,000–6,000 spectroscopic steps, subject to the diagnostics.

### 8. Circular orbit imposed without a target-specific eccentricity check

**Risk: often negligible for relative spectral depths, but potentially significant for inferred geometry.**

The clearest counterexample is TOI-1130b. Borsato et al. give \(e=0.052162\) and \(\omega=141.11^\circ\), and the JWST paper adopts the literature eccentricity.

- [Borsato et al., DOI 10.1051/0004-6361/202450974, §4 and Table A.4](https://doi.org/10.1051/0004-6361/202450974)
- [Barat et al., arXiv:2605.02036, Appendix B.1](https://arxiv.org/abs/2605.02036)

I repeated the joint white and spectroscopic fits in memory with those values, keeping the same basic nuisance model. The fitted \(a/R_\star\) changed from approximately 14.01 to 13.55, and inclination from 87.66° to 87.50°. The median spectroscopic depth changed by less than **0.03 ppm** on either detector in this test.

That is good evidence that the circular approximation is not responsible for this particular failed comparison. It also demonstrates that the fitted circular geometry is physically different.

**Fix:** record \(e,\omega\) per target and adopt published values when significant. A circular approximation is acceptable when its impact has been demonstrated and documented.

### 9. Assuming the development driver describes the actual production history

**Risk: reproducibility failure and potentially incorrect science products on reprocessing.**

The requested `driver_dev` and the deployed `driver` differ in `white_fit.py`, `reduce.py`, `compare.py` and `queue.sh`. Moreover, `driver_dev/queue.sh` explicitly assigns `D=$R/driver`.

The saved WASP-39b result records the older search's approximately 55/34 significance, whereas `RECIPE_USED.md` describes the newer 37/23 result. The existing survey Stage 3 folders also lack the new completion markers.

**Fix:** identify one canonical, versioned production driver. Record the Git revision, configuration hashes, reference files, event manifest and software versions for every run. Distinguish historical runs from proposed reruns in the methods record.

---

# C. Full setting-by-setting audit

## C1. Sources and interpretation of the tables

The following citation keys refer to primary papers whose relevant sections I examined. The section references apply wherever the keys appear in the subsequent tables.

| Key | Checked source and relevant sections |
|---|---|
| **H30** | Claringbold et al., HAT-P-30b, [2601.13104](https://arxiv.org/abs/2601.13104), §§3.1.1–3.1.2, 3.2.2, 3.3, Tables 1–2 |
| **W15** | Kirk et al., WASP-15b, [2410.08116](https://arxiv.org/abs/2410.08116), §§3.1–3.3, 8.1.1, Appendices A–B |
| **T4** | Meech et al., TrES-4b, [2503.24280](https://arxiv.org/abs/2503.24280), §§3.1–3.3 |
| **W94** | Ahrer et al., WASP-94Ab, [2505.11224](https://arxiv.org/abs/2505.11224), §§3.2–3.5 |
| **K7** | Ahrer et al., KELT-7b, [2509.12479](https://arxiv.org/abs/2509.12479), §§3.1.1–3.1.3, 3.2–3.3 |
| **N2** | Fairman et al., NGTS-2b, [2603.18332](https://arxiv.org/abs/2603.18332), §§2.1–2.3 |
| **W17** | Kirk et al., BOWIE-ALIGN colours and WASP-17b, [2612.07154](https://arxiv.org/abs/2612.07154), Appendix A.2 and Appendix D |
| **BA** | Ahrer et al., BOWIE-ALIGN population analysis, [2612.07155](https://arxiv.org/abs/2612.07155), §§2–2.1, 4.4–4.5 |
| **ERS** | Alderson et al., WASP-39b G395H ERS, [2211.10488](https://arxiv.org/abs/2211.10488), Methods, Data Reduction, Eureka! pipeline, Light Curve Fitting pipelines 1–11, Transmission spectral analysis |
| **CM** | Carter & May et al., WASP-39b synthesis, [2407.13893](https://arxiv.org/abs/2407.13893), Methods, White Light Curve Analysis, Spectrophotometric Light Curve Fitting, Wavelength Binning Investigation and a Dependence on Limb-Darkening |
| **GM** | May & MacDonald et al., GJ 1132b G395H, [2310.10711](https://arxiv.org/abs/2310.10711), §§3.1–3.4 |
| **GB** | Bennett et al., GJ 1132b G395H and G395M, [2508.10579](https://arxiv.org/abs/2508.10579), §§3.1–3.4 |
| **M166** | Mayo et al., WASP-166b, [2501.00609](https://arxiv.org/abs/2501.00609), §§II, III.1.1–III.1.6, Tables 2–3 |
| **C12** | Crouzet et al., HAT-P-12b, [2507.18722](https://arxiv.org/abs/2507.18722), §§2, 3.1.1–3.2.2, 5.1–5.2 |
| **G26** | Gressier et al., HAT-P-26b, [2509.16082](https://arxiv.org/abs/2509.16082), §§II, III.1, Table 1 |
| **B1130** | Barat et al., TOI-1130b, [2605.02036](https://arxiv.org/abs/2605.02036), §§II.2–III.3, Appendices A.1, B.1, B.3 |
| **BO** | Borsato et al., TOI-1130 system, [DOI 10.1051/0004-6361/202450974](https://doi.org/10.1051/0004-6361/202450974), §4 and Table A.4 |
| **F127** | Fu et al., WASP-127b, [2501.02081](https://arxiv.org/abs/2501.02081), §2.2 |
| **R96** | Radica et al., WASP-96b, [2604.05049](https://arxiv.org/abs/2604.05049), §§II.1, II.3–II.4, Appendix A.2 |
| **L178** | Lothringer et al., WASP-178b, [2503.15472](https://arxiv.org/abs/2503.15472), §3.1.1 and Table 1 |
| **NG10** | NGTS-10b exposure-offset example, [2605.04936](https://arxiv.org/abs/2605.04936), Methods, Data Reduction and Light Curve Fitting, Extended Data Figs. 1–3. This is a PRISM phase curve, used only as exposure-boundary precedent. |

For software behavior I used the installed packages in `../.eureka-env/lib/python3.12/site-packages/`, including Eureka! 1.4, `jwst` 2.0.1 and ExoTiC-LD 3.2.1. These are separate sources of implementation evidence from the papers.

### Effect notation

The field generally does not publish controlled changes in ppm for every individual ECF setting. Assigning a precise empirical value to every switch would be misleading.

I use the following approximate sensitivity categories where a controlled measurement is unavailable. The reference uncertainty is one **individual R100 science-bin depth error**, denoted \(s\).

| Code | Estimated depth sensitivity |
|---|---|
| **0** | No direct effect, or inactive setting |
| **L** | Usually below 0.1 \(s\), roughly 0–8 ppm for a good giant-planet observation |
| **M** | Approximately 0.1–0.5 \(s\), often 5–40 ppm |
| **H** | Approximately 0.5–2 \(s\), often 30–150 ppm |
| **X** | Can exceed 2 \(s\), especially for a failed reduction or instrumental anomaly |
| **σ** | Primarily affects uncertainty or weighting |
| **C** | Mostly common depth level or detector offset |
| **λ** | Wavelength-dependent |
| **local** | Concentrated in one or several bins |
| **\*** | Quantified by a paper, an existing project experiment, or my numerical checks |

These are risk estimates, not independent contributions to be added in quadrature. Effects for low-S/N WASP-127b can be substantially larger in ppm.

`SILENT` means that the exact setting is not specified in the relevant papers I checked. It does not mean that no publication anywhere has used it.

---

## C2. Input data, observation selection, versions and calibration

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| Starting product | `uncal.fits` | H30, W15, T4, K7, W17, GM, GB start from raw products | MATCHES | M–H λ relative to other calibrations | Keep |
| Detector processing | Separate Stage 1–4 reductions | ERS, H30, W15, GM | MATCHES | H λ if combined incorrectly | Keep |
| G395H detectors | NRS1 and NRS2 | All G395H examples | MATCHES | X λ if omitted | Keep |
| G395M detector | NRS1 only | M166 §II, C12 §2, GB | MATCHES | 0 | Keep |
| Public science data | MAST public NIRSpec observations | ERS, G26, B1130 | MATCHES | 0 for correct inventory | Preserve identifiers and checksums |
| Visit selection | One named transit per phase-one target | Individual studies generally use the relevant transit visits | COMMON | 0 for included visits, X for missing data | Separate phase-one completion from survey completion |
| WASP-39b visit | 1366/3 | ERS, CM | MATCHES | 0 | Keep |
| HAT-P-26b visit | 1312/3 | G26 §II | MATCHES | 0 | Keep |
| TOI-1130b visit | 3385/2 | B1130 §II.3 | MATCHES | 0 | Preserve its three exposure identities |
| WASP-127b visit | 2437/1 | F127 §2.2 | MATCHES | X λ acquisition exception | Special review |
| WASP-96b visit | 4082/1 | R96 §II.1 | MATCHES | 0 | Keep |
| HAT-P-12b visit | 1281/2 | C12 §2 | MATCHES | 0 | Keep |
| WASP-166b visit | 2062/3 | M166 §II | MATCHES | 0 | Keep |
| Excluded eclipses and other planet | Manifest exclusion | Standard transit selection, B1130 §II | COMMON | X if misidentified | Keep |
| PRISM and F322W2 excluded in phase one | Explicit manifest exclusions | CM analyzes both in the combined solution | SILENT | No effect on current extraction, affects final orbit | Include when implementing full survey |
| Transit phase guard | Predicted or measured center inside visit | B1130 §II.2 uses a refined timing solution | COMMON | X if wrong planet | Keep, improve time standards |
| Manifest time conversion | MJD UTC + 2,400,000.5 compared with BJD TDB | ERS uses barycentric mid-integration times | AGAINST | L for broad guard, potentially X at boundaries | Convert time systems correctly |
| TA rejection by file size | More than \(10^8\) bytes | Not a published science-selection criterion | SILENT | 0 normally, X if valid short segment omitted | Verify exposure type and complete integration sequence |
| Product deduplication | Filename uniqueness | Routine processing | COMMON | 0 | Keep |
| Download verification | File size against archive | Routine engineering | COMMON | 0 | Add checksum/FITS metadata verification |
| Eureka! version | 1.4 | W15/K7 0.11 development, T4 1.1, M166 0.10 | COMMON | L–H λ depending on implementation | Keep pinned and document |
| `jwst` version | 2.0.1 | H30/W15/T4 1.12.2, GB/G26 1.14.0, M166 1.13.3 | COMMON | L–H λ | Keep with regression tests |
| CRDS context | `jwst_1535.pmap` | H30 1253, K7 1242, GB 1241/1253 | COMMON | H–X local* | Keep pinned |
| Same context across sample | Yes | GB reruns earlier observations with updated references. BA values uniform analysis | COMMON | M–H λ | Keep |
| Context supplied by queue environment | `CRDS_CONTEXT` export | Exact mechanism unstated | SILENT | X if bypassed | Assert actual context in Python and save provenance |
| Per-target catalog source | NASA composite table | Papers generally use literature ephemerides and stellar analyses | COMMON | L–M C/λ | Keep source snapshot and references |
| Coherent system parameter set | Composite values from potentially different papers | CM, G26, B1130 use coherent global or dynamical solutions | SILENT | M C, larger if inconsistent | Prefer coherent solutions where available |
| Duration | Archive `pl_trandur` | Literature durations or derived geometry | COMMON | L, used for guard/prior | Keep as initial guard only |

### Calibration changes that actually matter

The best evidence for this particular project is `reductions/HAT-P-30b_checks/testB_version_bins/result.json`.

| Quantity | NRS1 | NRS2 |
|---|---:|---:|
| Affected wavelength | 3.596 µm | 4.736 µm |
| Affected column | 1861 | 1353 |
| Older mask reference | 0074 | 0073 |
| Newer mask reference | 0077 | 0079 |
| Old reduction minus current | −129.5 ppm | −63.7 ppm |
| After masking the identified column in old reduction | −1.1 ppm | +2.3 ppm |
| Whole-spectrum RMS difference after that mask | 1.3 ppm | 2.1 ppm |

This is a particularly strong controlled result. The affected pixels acquired `DO_NOT_USE + HOT` flags in the updated masks. The evidence points directly to data-quality reference changes.

Other published calibration lessons are consistent with this:

- ERS, Methods, Data Reduction, found early superbias reference quality problematic, especially on NRS1.
- GM §3.2 describes how an updated default superbias was preferable for GJ 1132b, although scaling had helped GJ 486b.
- GB §§3.1–3.3 explicitly reprocessed earlier G395H data with updated pipeline/reference choices.

I found no evidence supporting a universal correction in ppm when moving from 1.12.2/1253 to 2.0.1/1535.

**Do not revert the survey to the old context solely to match H30.** Preserve the controlled test as the justification for the newer context. The version experiment changed multiple software components, so it does not independently isolate every code-version effect.

---

## C3. Stage 1 — detector processing

These settings apply to both gratings unless noted.

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `suffix` | `${detector}_uncal` | Raw detector input, H30, W15, GM | MATCHES | 0 | Keep |
| Group scaling | Default pipeline | Default processing in H30, C12 | COMMON | 0–L | Keep |
| DQ initialization | Enabled | C12, W15, GM | MATCHES | H–X local* | Keep and archive mask references |
| `custom_mask` | False | Standard CRDS masks, sometimes supplemented manually, W15, N2 | COMMON | H local if new defects | Add supplemental review |
| `mask_file` | Placeholder | Inactive | SILENT | 0 | Leave inactive |
| `skip_saturation` | False | C12, W94, GM | MATCHES | X λ if saturation missed | Keep |
| `update_sat_flags` | False | Extra flags generally discussed for saturated data | COMMON | 0 unsaturated, X saturated | Check saturation maps |
| `expand_prev_group` | False | No demonstrated need for these unsaturated gratings | SILENT | 0–M λ | Keep conditional |
| `dq_sat_mode` | `percentile` | Inactive without extra flagging | SILENT | 0 | Keep |
| `dq_sat_percentile` | 50 | Inactive | SILENT | 0 | Keep |
| `dq_sat_columns` | Five zero pairs | Inactive | SILENT | 0 | Keep |
| IPC correction | Skipped by Eureka! default | No specific intervention reported in H30, W15 | SILENT | 0–L λ | Keep |
| `skip_superbias` | False | H30, W15, K7, C12 | MATCHES | M–H C/λ | Keep |
| `custom_bias` | False | H30 scales standard reference. ERS also tested custom pseudo-bias | MATCHES | M C/λ | Compare on unusual observations |
| `superbias_file` | Placeholder | Inactive | SILENT | 0 | Keep |
| `bias_correction` | `smooth` | H30 §3.1.1 | MATCHES | M C/λ | Keep nominally |
| `bias_group` | 1 | H30, W15, K7 | MATCHES | L–M C/λ | Keep |
| `bias_smooth_length` | 30 | H30 quotes 30 | MATCHES | L–M C/λ | Document integration units |
| Bias scaling statistic | Median off-trace data divided by median reference | Scaling supported by H30/W15. Exact implementation generally unspecified | COMMON | M C/λ | Save time series |
| Bias smoothing by segment | Separate file-level Hanning smoothing | Exact boundary treatment unstated | SILENT | L–M at segment joins | Check boundary discontinuities |
| `skip_refpix` | False | C12 explicitly uses RefPixStep | MATCHES | L–M λ | Keep |
| `refpix_corr` | False | Additional manual PRISM correction is not standard for these gratings | COMMON | 0 | Keep |
| `npix_top` | 8 | Inactive | SILENT | 0 | Keep |
| `npix_bot` | 8 | Inactive | SILENT | 0 | Keep |
| `skip_linearity` | False | C12, W94, R96 | MATCHES | L–H λ, illumination-dependent | Keep |
| `custom_linearity` | False | Standard reference use in H30, C12 | COMMON | L–M λ | Keep |
| `linearity_file` | Placeholder | Inactive | SILENT | 0 | Keep |
| Persistence correction | Skipped for NIRSpec | Pipeline behavior | COMMON | L normally | Examine unusual illumination histories |
| `skip_dark_current` | False | W94, C12 TEATRO, B1130 | MATCHES | L–M λ, larger for faint spectra | Keep |
| `skip_jump` | False | H30, W15, T4, K7, W17 | MATCHES | L–H local | Keep nominally |
| `jump_rejection_threshold` | 10 | H30, W15, T4, K7, W17, R96 | MATCHES | L–H local | Keep, test few-group data |
| Short-ramp threshold handling | Other `jwst` thresholds unchanged | M166 tests jump omission for three groups | SILENT | M local | Record actual algorithm and thresholds |
| `minimum_sigclip_groups` | Eureka! default 100 | Not specified in checked papers | SILENT | L–M local | Record, particularly on short ramps |
| `skip_clean_flicker_noise` | True | Papers use their own group-level correction, H30, GM | COMMON | 0–M λ | Avoid double-applying alternative corrections |
| `grouplevel_bg` | True | H30, W15, T4, W17, GM, GB | MATCHES | H if removed, λ and σ | Keep |
| Group subtraction position | Within ramp fitting, after preceding detector steps | W15, T4, ERS apply before slope fitting | MATCHES | M–H λ/σ | Keep |
| Background direction | Column by column | H30, T4, ERS | MATCHES | H λ/σ | Keep |
| `bg_deg` | 0 | T4 explicitly uses zero-order fit | MATCHES | L–M λ | Keep |
| `bg_method` | `median` | Median-based rejection in H30/T4, implementation details incomplete | COMMON | L–M λ | Correct description in recipe |
| `p3thresh` | 3 | H30/T4 nominal threshold, GM also 3 | MATCHES | L–M λ/local | Keep |
| `bg_row_by_row` | False | Column-only correction common in BOWIE. C12 CASCADe also subtracts rows | MATCHES | L–M λ | Keep for nominal grating recipe |
| `bg_y1` | 6 | Overridden by curved mask | SILENT | 0 | Document inactive |
| `bg_y2` | 26 | Overridden by curved mask | SILENT | 0 | Document inactive |
| `bg_x1` | None | No restriction for row correction | SILENT | 0 | Keep |
| `bg_x2` | None | No restriction | SILENT | 0 | Keep |
| `masktrace` | True | H30, T4, GM, GB | MATCHES | H λ if absent | Keep |
| `expand_mask` | 10 pixels | H30 §3.1.1 | MATCHES | L–M λ | Keep, verify mask visualization |
| Trace detection | Median last-group frame, smoothed column maxima | Masking common, exact locator unstated | SILENT | M–X λ if misplaced | Verify on every target |
| `window_len` | 11 | Exact smoothing width unspecified | SILENT | L normally | Keep |
| `ignore_low`, NRS1 | 600 | T4 extraction starts at 600, Stage 1 anchor unstated | SILENT | L–M blue edge | Keep with WCS check |
| `ignore_low`, NRS2 | None | NRS2 trace near detector boundary, T4 | SILENT | L blue edge | Inspect first columns |
| `ignore_hi` | None | Not specified | SILENT | L red edge | Keep |
| `skip_ramp_fitting` | False | H30, T4, ERS, C12 | MATCHES | X if omitted | Keep |
| Ramp algorithm | `OLS_C` | N2 explicitly uses standard least-squares ramp. Others generally report default pipeline | COMMON | L–M λ | Keep |
| Ramp weighting | Standard optimal OLS weighting | Default-like reduction, H30 | COMMON | L–M λ/σ | Keep |
| Ramp first/last group | None/None | No custom group trimming reported for H30 | COMMON | L–M λ | Check saturation and group behavior |
| One-group ramp suppression | True | Exact switch unstated | SILENT | 0 normally, H local when active | Record incidence |
| `skip_gain_scale` | False | GB §3.1 explicitly includes gain scaling | MATCHES | L, principally σ | Keep, record actual completion |
| `maximum_cores` | 32 requested | Not scientific | SILENT | 0 | Keep |
| Stage 1 `ncpu` | 32 | Not scientific | SILENT | 0 | Keep |

### Important implementation corrections for Stage 1

**First**, the 30-element smoothing window is applied to the scale factor as a function of integration number within each segment. Calling it a window of 30 detector pixels is inaccurate for the installed implementation.

**Second**, `ignore_low` does not discard the detector columns. It extends the trace-center value at the anchor column to smaller column indices.

**Third**, the Stage 1 trace mask uses an upper-exclusive Python slice. Away from detector boundaries, `expand_mask=10` masks 20 rows, corresponding to offsets −10 through +9. It does not literally mask 21 centered rows.

**Fourth**, a `jump_rejection_threshold=10` setting does not establish that every possible branch of the `jwst` jump algorithm runs at 10σ. Eureka! sets the ordinary threshold, while `jwst` retains separate short-difference thresholds and selects between statistical methods according to the available differences and integrations. This deserves explicit recording for WASP-166b.

---

## C4. Stage 2 — calibration

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `suffix` | `${detector}_rateints` | ERS, M166, C12 | MATCHES | 0 | Keep |
| Assign WCS | Enabled | ERS, C12, GB | MATCHES | H λ if incorrect | Keep |
| `extract_2d` | Enabled | C12, M166 | MATCHES | L–M edges | Keep |
| `srctype` | Enabled | C12, M166 | MATCHES | L | Keep |
| `skip_wavecorr` | True | C12 CASCADe omits Wavecorr. TEATRO and M166 describe including it | MATCHES | L–M λ, larger for miscentering | Check wavelength calibration, especially WASP-127b |
| `skip_flat_field` | True | ERS, GM, GB, C12, M166 explicitly skip | MATCHES | L–M λ in stable data | Keep |
| `skip_photom` | True | H30, T4, W94, GM, GB, M166 | MATCHES | Usually L, σ | Keep |
| `skip_extract_1d` | True | M166 explicitly skips for Eureka! optimal extraction | MATCHES | 0 given custom extraction | Keep |
| Pipeline background subtraction | Skipped | Standard when doing custom subtraction, GB | COMMON | 0–M | Keep |
| Pipeline resampling | Skipped | ERS, M166 native detector extraction | COMMON | M λ/σ if resampled | Keep |
| Pathloss correction | Skipped | Exact setting largely unstated for BOTS | SILENT | L normally, potentially H λ for slit losses | Special check for acquisition failures |
| Barshadow/MSA/master background | Skipped | Inapplicable to this fixed-slit TSO use | COMMON | 0 | Keep |
| Other irrelevant instrument steps | Skipped | Standard mode selection | COMMON | 0 | Keep |

The paper notes were too cautious about the flat-field decision. It is particularly well supported outside BOWIE-ALIGN. Skipping flat field and absolute photometric calibration is established practice for relative NIRSpec time-series spectroscopy.

I would additionally verify the wavelength solution against the stellar spectrum as ERS did, or through a calibrated reference comparison as in C12 §3.1.2. This is important when `wavecorr` is disabled.

---

## C5. Stage 3 — extraction and background

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `suffix` | `${detector}_calints` | M166, ERS | MATCHES | 0 | Keep |
| `calibrated_spectra` | False, convert to electrons | Relative-count extraction, GM, M166 | MATCHES | L depth, M σ | Keep, verify variance units |
| `xwindow`, NRS1 | `[600,2044]` | T4 `[600,2040]`, G26 500–2042, L178 trims 575 and 10 | COMMON | L interior, M edges | Keep with WCS verification |
| `xwindow`, NRS2 | `[5,2044]` | T4 `[5,2040]`, G26 5–2043 | COMMON | L interior, M edges | Keep |
| `ywindow` | `[0,32]` | Full SUB2048 spatial extent, ERS/M166 geometry | COMMON | L–M λ | Keep |
| `src_pos_type` | `gaussian` | Gaussian trace/position estimates, M166, N2, B1130 | MATCHES | L normally, H if incorrect | Keep |
| `record_ypos` | True | ERS, B1130, M166 | MATCHES | 0 directly | Use in diagnostics |
| `dqmask` | True | W15, M166 | MATCHES | H–X local* | Keep |
| Actual DQ criterion | Odd DQ, `DO_NOT_USE` bit | N2 also explicitly handles several other flags | COMMON | M–H local | Audit remaining flagged pixels |
| `expand` | 1 | Integer-pixel extraction, ERS, GM | MATCHES | L λ | Keep |
| `ff_outlier` | False | Conservative for deep transits, compatible with background-only clipping | COMMON | L–H local | Keep with trace-pixel checks |
| `bg_thresh`, first pass | 5σ | H30, W15, W94, K7, R96 | MATCHES | L–M local | Keep |
| `bg_thresh`, second pass | 5σ | W15, K7, R96 explicitly double iterative | MATCHES | L–M local | Keep |
| Background-only temporal rejection | Enabled | BOWIE treatments support time clipping, ERS describes background clipping | MATCHES | L–M local | State that trace pixels are excluded |
| `bg_hw`, NRS1 | 8 | H30, W15, W17 | MATCHES | L–M λ | Keep |
| `bg_hw`, NRS2 | 10 | H30, W94, GM | MATCHES | L–M λ | Keep |
| `bg_deg` | 0 | H30, W94, K7, ERS constant fit | MATCHES | L–M λ | Keep |
| `bg_method` | `median` | Robust rejection common, exact implementation unspecified | COMMON | L–M λ | Describe estimator correctly |
| `p3thresh` | 5 | H30, W94, K7, T4 | MATCHES | L–M local | Keep |
| Second 1/f correction | Integration-level column subtraction | W15, T4, GB, ERS | MATCHES | M–H λ/σ | Keep |
| `curvature` | `correct` | W15, W94, K7, T4, ERS, GM | MATCHES | H λ if absent | Keep |
| Curvature algorithm | Smoothed center of mass and integer rolls | GM §3.1, ERS Eureka! V1 | MATCHES | L normally, X if miscentered | Inspect residual trace |
| Curvature reference image | Reused median frame | ERS uses median segment products. Exact sharing differs | SILENT | L–M λ | Check segment dependence |
| Effective center | Row 15 after straightening | Standard centered extraction, ERS | COMMON | X for displaced trace | Measure actual residual center |
| `spec_hw` | 4 | H30, W15, T4, W94, K7, W17, M166 | MATCHES | L–M λ, H if off-center | Keep nominally |
| Actual extraction width | 9 pixels | W15, T4, M166, ERS Eureka! V1 | MATCHES | L–M λ | Keep |
| Extraction method | Optimal | H30, W15, T4, M166, GM | MATCHES | L–M λ, σ | Compare box extraction for difficult targets |
| `fittype` | `meddata` | Median profile, ERS, GM, M166 | MATCHES | L–M λ | Keep |
| `median_thresh` | 5 | M166 and GB | MATCHES | L–M local | Keep |
| Profile `window_len` | 13 | B1130 uses smoothed median image. M166 explicitly reports no spectral smoothing | SILENT | L–M local | Compare 1/13/21 |
| `prof_deg` | 3 | Inactive with `meddata` | SILENT | 0 | Keep |
| `p5thresh` | 10 | Inactive in the `meddata` profile branch | SILENT | 0 | Document inactive |
| `p7thresh` | 60 | GM 7/19, M166 10, GB 20/30 | AGAINST | M–X local | Test 10–30 against 60 |
| Optimal-extraction variance | Model counts, background and read-noise term | Optimal noise weighting common, specific implementation unstated | COMMON | L–M λ, σ | Verify variance propagation |
| No aperture optimization | Fixed aperture/background for everyone | W17 explicitly permits tuning, M166 and GB optimize precision | AGAINST | L normally, H–X exceptional | Require diagnostic aperture comparison |
| No complementary bad-column inspection | Automatic later mask only | H30, W94, T4, B1130, M166 inspect additional columns | AGAINST | H–X local | Add median-image and stacked-spectrum checks |
| `ncpu` | 32 | Computational setting | SILENT | 0 | Keep |
| `nfiles` | 1 | Exact batching unspecified | SILENT | L at segment edges | Verify consistent chronology |
| `max_memory` | 0.5 | Computational setting | SILENT | 0 | Keep |
| `indep_batches` | False | Shared treatment sensible for stable traces | SILENT | L–M λ | Keep, inspect changes between exposures |
| `testing_S3` | False | Full observations | MATCHES | 0 | Keep |
| `save_output` | True | Required for subsequent stages | COMMON | 0 | Keep |
| `save_fluxdata` | False | Storage choice | SILENT | 0 directly | Retain for difficult visits or reproducible diagnostics |

### Background estimator discrepancy

This is worth correcting in the paper itself.

In the installed `S3_data_reduction/background.py`, `bg_deg=0` invokes a zero-degree `np.polyfit` on the accepted background pixels. The result is a **clipped arithmetic mean**.

`bg_method=median` controls the scale used for iterative rejection:

\[
s_{\mathrm{bg}}=\operatorname{median}\left(|r_{j+1}-r_j|\right).
\]

It does not make the fitted background a median. This applies to the group-level correction through the same background code.

There is also a small asymmetry. The Stage 3 metadata set `bg_y2 = src_ypos + bg_hw + 1`, while the polynomial fitter starts the upper background at `bg_y2 + 1`. Thus, the polynomial subtraction excludes one additional upper pixel relative to the symmetric interpretation of `bg_hw`. The temporal background rejection has the expected symmetric exclusion.

I would document the effective behavior. I would not automatically change the code based on this discrepancy without a controlled comparison.

### A further uncertainty-propagation concern

The installed implementation reads `VAR_RNOISE` in `nirspec.py` and uses it in the optimal extraction variance in `optspex.py`.

Consequently, the assertion in `methods.md` that the input errors count photon noise only is incorrect.

There is also a potential unit-conversion problem worth investigating. In the installed `bright2flux.py`, `rate2count` multiplies `v0` by integration time once, although the input is a variance-like quantity associated with a rate. The gain conversion elsewhere explicitly uses the squared gain. Whether the final weighting is correct should be checked with known ramp variances.

I have not demonstrated a resulting depth bias. A fitted multiplier can absorb an overall error-scale discrepancy, but cannot undo incorrect relative pixel weights used during extraction.

---

## C6. Stage 4 — wavelength binning, clipping and limb darkening generation

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `nspecchan` | None | Explicit input edges override automatic channel creation | SILENT | 0 | Keep |
| `wave_input` | Two-column predefined edge file | Shared grid in H30, T4, W15 | MATCHES | M λ | Keep |
| G395H science grid | Published HAT-P-30b grid for everyone | BOWIE deliberately uses common R100/R400 grids | MATCHES | L–M λ | Keep |
| Nominal resolution | R100 | H30, T4, W15, GB, M166, R96 | MATCHES | M λ relative to other resolutions | Keep |
| Actual H grid resolution | Approximately 100.5 using midpoint/width | Published grid adopted | MATCHES | L | Call it approximately R100 |
| G395H nominal bin count | 30/31 | H30 product, T4 comparable grid | MATCHES | 0 | Report actual retained counts |
| G395H retained bin count | 30/30 on all five phase-one H visits | Edge trimming common, e.g. CM, L178 | COMMON | Edge coverage only | Update methods description |
| G395H NRS1 white limits | 2.762710–3.723716 µm nominal | CM 2.725–3.716, W94 ~2.8–3.7 | COMMON | L–M C | Keep with effective-range reporting |
| G395H NRS2 white limits | Nominal 3.823792–5.2054 µm, survey ends at 5.153894 | K7 ~3.82–5.16, CM 3.829–5.172 | COMMON | L–M C | Report actual limits |
| `compute_white` | True | All principal reductions | MATCHES | Required | Keep |
| White band derived from retained edges | Yes | Full detector bands common, exact edge choice varies | COMMON | L C | Keep |
| `s4_order` | None | Inapplicable to NIRSpec | COMMON | 0 | Keep |
| `allapers` | False | Only one selected aperture | SILENT | 0 | Keep after selection |
| Wavelength binning order | Bin flux before fitting | H30, T4, M166, CM | MATCHES | M–H λ* | Keep |
| Pixel selection | Pixel center within half-open interval | Specific implementation usually unstated | COMMON | L–M local | Save actual pixel membership |
| Spectroscopic flux statistic | Mean of unmasked extracted pixels | Summing or averaging equivalent for constant membership | COMMON | L normally, H if changing masks | Monitor effective throughput |
| Channel errors | Quadrature sum divided by accepted pixel count | Independent-pixel propagation common | COMMON | σ, M if correlated | Validate with residuals |
| `MIN_BIN_COVERAGE` | 0.5 | No common published 50% rule found | SILENT | M–H edge | Keep as minimum, record coverage |
| Coverage estimator | Global wavelength endpoints plus half median pixel | Exact method unstated | SILENT | M–H edge/gaps | Count valid contributing pixels too |
| Science overlap tolerance | \(10^{-6}\) µm | Numerical convention | SILENT | 0–L local | Check actual pixel duplication |
| Comparison grid overlaps | Allowed | Archive rounding can require tolerance | SILENT | L–H local | Verify widths and LD ranges |
| Bin edge output precision | Six decimals in µm | Numerical convention | SILENT | L local | Preserve full precision internally |
| `mask_columns` | No explicit manual list | H30, T4, W94, M166, B1130 use additional masks | AGAINST | H local | Add reviewed per-target masks |
| `mad_sigma` | 15 | H30 quotes 15σ for a different column statistic | SILENT | M–H local | Treat as complementary mask |
| `mad_box_width` | 20 requested, 21 effective | H30 reports 20-pixel rolling mean | SILENT | L normally, M local | Document actual 21-point median |
| Column statistic | Temporal MAD and departure from mean light curve | H30 uses count deviations, T4 uncertainty-based deviations | SILENT | H local for persistent dilution | Add count/profile-based tests |
| `recordDrift` | False | B1130, ERS, N2 measure positional changes | AGAINST | 0 directly, M–H missed systematics | Record dispersion drift |
| `correctDrift` | False | Many stable BOTS analyses avoid resampling | COMMON | L normally | Keep unless demonstrated necessary |
| `clip_unbinned` | False | H30 describes binned clipping. T4 examines both | COMMON | L–H local | Test native time-series masking where needed |
| `clip_binned` | True | H30, T4, W17, R96 | MATCHES | L–M local | Keep |
| `sigma` | 5 | H30, W15, W94, K7, W17 | MATCHES | L–M local | Keep |
| `box_width` | 25 integrations | H30, T4, W17 | MATCHES | L–M λ | Check against cadence |
| Actual smoothing statistic | Moving mean | W17 describes boxcar, H30/T4 call it rolling median | COMMON | L normally, M at edges/events | Correct documentation |
| White clipping | Same settings as bins | M166 investigates white and spectroscopic curves | COMMON | L–M C | Inspect clipped times |
| `maxiters` | 5 | R96 Appendix A.2 uses five iterations | MATCHES | L | Keep |
| `boundary` | `fill` | Exact boundary handling unstated | SILENT | L at series ends | Keep |
| Boundary padding | Global median | Unstated | SILENT | L–M ends | Inspect steep ramps |
| `fill_value` | `mask` | Masking rather than replacing common, W17 | COMMON | L–M local | Keep |
| `compute_ld` | `exotic-ld` | H30, W15, GM | MATCHES | M–H λ | Keep |
| `exotic_ld_grid` | `stagger` | H30, W15, W94, GM | MATCHES | M–H λ | Keep within model domain |
| Instrument throughput | `JWST_NIRSpec_G395H` or `G395M` | Instrument-dependent LD, ERS, M166 | COMMON | L–M λ | Verify range and extrapolation |
| Stellar effective temperature | Target catalog, H30 6304 K | H30 Table 1, 6304 K | MATCHES | L–M λ | Keep, propagate plausible variation |
| Stellar gravity | Target catalog, H30 4.36 | H30 Table 1 | MATCHES | L–M λ | Keep |
| Metallicity | Target catalog, H30 +0.13 | H30 Table 1 | MATCHES | L–M λ | Check metallicity convention |
| `minmu` | 0.2 | Exact cutoff unstated in H30 | SILENT | ~4 ppm C and 1–2 ppm shape in project test* | Keep, disclose |
| Stellar interpolation | Nearest grid point | H30 identifies grid, not interpolation | SILENT | L–M λ, larger near limits | Compare interpolation |
| H30 effective stellar grid point | 6500 K, 4.5, 0.0 | Exact effective point unpublished | SILENT | L–M λ | Record actual grid nodes |
| LD generation for white light | Separate broad-band coefficients | GM, GB | MATCHES | M C | Keep |
| LD generation for spectroscopy | Per channel | H30, GM, CM | MATCHES | M–H λ | Keep |
| Gapped-grid LD handling | Successive lower edges used internally | Papers intend coefficients for actual channels | AGAINST | L–M local, potentially larger at gaps | Construct LD using each actual pair of edges |
| Blue-throughput extrapolation | Eureka! automatic polynomial extension for G395H | ERS also checks throughput. GB ExoTiC-JEDI cuts at 2.814 µm | SILENT | M blue edge | Run blue-cut sensitivity |
| `exotic_ld_direc` | Local shared data cache | Computational convention | SILENT | 0 if identical grid | Hash model and response files |
| LD prefetch | Isolated subprocess, 900 s timeout | Engineering choice | SILENT | 0 | Keep |
| `spam_file` | Placeholder | Inactive | SILENT | 0 | Keep |
| PHOENIX rescaling | Unset | Inactive with Stagger | SILENT | 0 | Keep |
| Custom intensity/throughput files | Unset | Default ExoTiC-LD use common, ERS also tested custom throughput | COMMON | L–M λ | Keep nominally |

### The actual wavelength coverage

I inspected the Stage 4 HDF5 files. The G395H science grid currently used in the survey is:

- **NRS1:** 30 bins, nominal edges 2.762710–3.723716 µm.
- **NRS2:** 30 bins, nominal edges 3.823792–5.153894 µm.

Every phase-one G395H target discarded the final nominal NRS2 bin at 5.1539–5.2054 µm. It had approximately 41–44% coverage.

The HAT-P-30b historical check used 31 NRS2 bins. This difference should be stated clearly when comparing the historical benchmark with the survey.

For the half-covered-bin rule, I recommend retaining it as the maintainers' minimum inclusion criterion while adding three checks:

- Fraction of expected detector pixels remaining after permanent masks.
- Effective photon-weighted wavelength.
- Sensitivity of the forward-model bin integration to the actual available wavelength range.

For SO₂ near 4.05 µm, the gross coverage of the adopted gratings is good. The greater concern there is the integrity of individual detector columns and the stability of neighbouring channels.

---

## C7. Stage 5 — orbit, transit model and priors

### What the field does with NRS1 and NRS2

The statements in `recipe_notes/recipe.md` are broadly correct for the **nominal BOWIE Eureka! reductions**, but the conclusion that the white fits are always separate is too strong.

| Paper | White-light geometry | Spectroscopic geometry |
|---|---|---|
| W15 Eureka! | Separate detectors | Each detector's solution |
| W15 Tiberius | Separate detectors | Weighted mean |
| T4 Eureka! | Separate detectors | Detector-specific Tiberius solution for comparison |
| W94 Eureka! | Separate detectors | Each detector's solution |
| K7 Eureka! | Separate, plus combined experiment | Individual solutions nominally |
| H30 Eureka! | Separate, plus simultaneous experiment | Individual solutions nominally |
| H30 Tiberius | Separate | Weighted mean |
| W17 Eureka! | Separate | Fixed from white |
| ERS WASP-39b | Predominantly detector-specific analyses | Multiple choices, including one detector's geometry for both |
| CM WASP-39b | Joint across seven JWST curves and external observations | Common fixed geometry |
| GM GJ 1132b | Joint visits within detector | Weighted detector mean |
| GB GJ 1132b | Joint across six white curves from four visits | Common fixed geometry |
| G26 HAT-P-26b | External global orbital solution | Common fixed geometry |
| R96 WASP-96b | Global joint solution | Common fixed geometry |

**Most of the single-target BOWIE Eureka! papers start by fitting the detectors separately.** Shared solutions have strong direct precedent in homogeneous analyses, multi-visit analyses and several of the independent BOWIE reductions.

The most directly relevant controlled test is H30 §3.1.2. Its simultaneous white fit changed the spectra by average vertical shifts of 32 ppm on NRS1 and 26 ppm on NRS2, without a significant shape change.

CM also shows the value of homogeneous geometry and modeling. The NIRISS–G395H mean offset decreased from 343 ± 16 ppm to 138 ± 16 ppm in the synthesized analysis. Several changes were made together, so this cannot be attributed exclusively to the joint geometry.

**My recommendation is to keep the joint fit as the survey solution and use separate white fits as a diagnostic.** Compare their posteriors and transit durations before accepting the joint solution.

The required implementation is one \(a/R_\star\) and inclination per planet, one \(T_0\) per visit, and independent detector/visit depth, limb darkening, normalization, slope and noise parameters. A single numerical \(T_0\) shared between distinct visits would be incorrect. A shared linear ephemeris is appropriate only where timing variations are negligible.

### Settings

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| White input | Stage 4 `flux_white`, `err_white`, `mask_white` | Standard white curves, GM, GB | MATCHES | H if wrong curve | Keep |
| Dedicated white code | `white_fit.py` | GB and CM use joint fits, exact software differs | SILENT | L if validated, X if mismatched | Regression-test against Eureka! single-detector fit |
| `multwhite` | False in Stage 5 | Custom fitted white solution supplied externally | SILENT | 0 | Keep |
| Avoid stock `multwhite` reading channel 0 | Yes | Implementation-specific | SILENT | H–X if wrong curve used | Correct decision for installed code |
| White normalization | Divide flux and error by mean | Relative-flux normalization common | COMMON | 0–L | Keep |
| White invalid-value masking | Mask and finite checks | Standard data-quality selection | COMMON | L–H local | Also require positive errors |
| Time basis | Mid-integration BMJD TDB | ERS, M166 | MATCHES | H if incorrect | Keep |
| `time_offset` | Floor of minimum BMJD | Time-centering convention | SILENT | 0 | Keep |
| Detector timestamps | Each detector's own time array | Appropriate for independent readouts | COMMON | L normally | Preserve actual timestamps |
| Joint \(a/R_\star\) | Shared across detectors | H30 combined test, CM, GB | MATCHES | Mostly C, 26–32 ppm H30* | Keep |
| Joint inclination | Shared across detectors | H30, CM, GB | MATCHES | Mostly C, M λ | Keep |
| Joint \(T_0\) within visit | Shared across detectors | H30 combined test, CM, GB | MATCHES | L–M C/λ | Keep |
| Shared geometry across visits | Required by methods, not implemented in current driver | GB, CM, GM | AGAINST | M–H C/λ across visits | Implement before multi-visit production |
| Separate \(T_0\) across visits | Intended | Appropriate for timing variations, B1130 | COMMON | X if timing variations ignored | Implement |
| White \(R_p/R_\star\) | Separate per detector | CM, GB | MATCHES | Avoids forcing an achromatic spectrum | Keep |
| White normalization and slope | Separate per detector | W15, H30, GB | MATCHES | H λ if forced common | Keep |
| White error scale | Separate per detector | M166, independently fitted noise in CM | MATCHES | σ and M geometry | Keep |
| White quadratic LD | Fixed per detector | H30, GM | MATCHES | M–H C/λ | Keep with sensitivity test |
| Spectroscopic orbital parameters | Fixed to white medians | H30, W15, CM, GB, M166 | MATCHES | M–H C/λ if orbit biased | Keep nominally |
| Orbit uncertainty propagation | None into channel posteriors | Common two-stage literature practice | COMMON | σ; correlated between bins | Evaluate posterior-draw sensitivity |
| Historical H30 `white_fixed` | Independent detector solution | H30 §3.1.2 | MATCHES | C tens of ppm | Keep as historical benchmark |
| Survey `fixed` | External joint solution | CM, GB | MATCHES | C tens of ppm | Keep |
| Transit function | `batman_tr` | H30, W15, T4, K7, CM, M166 | MATCHES | L | Keep |
| Transit symmetry | Symmetric planet | Nominal transmission spectra in these studies | COMMON | M λ for significant asymmetry | Check exceptional targets |
| `compute_ltt` | False | No light-travel term commonly reported for primary transit fits | COMMON | L | Keep |
| Exposure integration | Instantaneous midpoint model | Often unstated | SILENT | L normally, several ppm at long cadence | Check longest integrations |
| Fixed period | Per target | H30, W15, T4, K7, M166 | MATCHES | L if ephemeris adequate | Keep |
| H30 period | 2.8106 d | H30 §3.1.2 | MATCHES | L | Keep |
| Eccentricity | Zero for all targets | H30/W15/T4/K7 circular, B1130 adopts literature eccentricity | AGAINST | L–H C/λ, target-dependent | Use target-specific eccentricity |
| \(\omega\) | 90° | K7, T4, M166 | MATCHES | 0 for circular orbit | Set consistently with eccentricity |
| Catalog start values | Period, epoch, \(a/R_\star,i,R_p/R_\star\) | Standard literature initialization | COMMON | 0 if converged | Keep |
| Epoch propagation | Nearest integer orbital epoch | Standard for linear ephemeris | COMMON | X for stale TTV systems | Check each predicted transit |
| TOI-1130b start | Measured 2460543.0656 BJD TDB | B1130 uses refined timing | COMMON | Prevents failed fit | Keep and cite determination |
| Start must contain half duration on each side | Yes | Exact rule unpublished | SILENT | 0 unless rejecting partial transit | Keep as completeness check |
| Survey \(a/R_\star\) prior | Uniform 0.6–1.4 times catalog | Broad priors common, CM/M166 use different parameterizations | SILENT | L normally, H if constrained by bound | Check posterior and duration consistency |
| Survey inclination prior | Uniform 75–90° | Broad inclination or impact-parameter prior common | SILENT | M for grazing/central cases | Consider \(b\) parameterization |
| Survey \(T_0\) prior | Data span minus \(T_{14}/4\) at both ends | Literature or broad timing priors | SILENT | L normally, X for multimodal case | Keep with phase guard |
| H30 \(a/R_\star\) prior | Uniform [3,12] | Exact bounds unpublished | SILENT | L | Keep benchmark |
| H30 inclination prior | Uniform [70,90] | Exact bounds unpublished | SILENT | L | Keep benchmark |
| H30 \(T_0\) prior | ±0.05 d | Broad timing priors common | COMMON | L | Keep benchmark |
| Radius prior | Uniform [0,0.5] | ERS pipeline 5 flat priors, CM [0,0.3], G26 [0,0.2] | COMMON | L normally | Keep, monitor bounds |
| Radius guard | Within 30% of catalog | Exact guard unpublished | SILENT | 0 unless failing | Keep, add duration and shape checks |
| Prior-edge guard | 1% for \(a/R_\star,T_0\) | Exact limit unpublished | SILENT | 0 directly | Check all important parameter boundaries |
| Inclination guard | None | Physical boundary at 90° often permissible | SILENT | M for central transits | Flag boundary concentration, do not automatically reject |
| Transit feasibility guard | No explicit \(b<1+r\) prior | Physical transits required | SILENT | L normally, X if poor initialization | Enforce physically permitted transits |
| Conditional median point estimates | Componentwise median | Quantile reporting common, M166 | COMMON | L–M for correlated distributions | Compare posterior-predictive model |

### My numerical eccentricity and exposure checks

I performed additional weighted least-squares fits using the Stage 4 time series, the same quadratic coefficients and the same basic transit-plus-linear-nuisance model. These included re-fitting white geometry and each spectroscopic radius ratio. They are sensitivity checks rather than new production posteriors.

| Test | Median depth change, NRS1/NRS2 | Dispersion of change across bins |
|---|---:|---:|
| TOI-1130b, published eccentricity and \(\omega\) | −0.02 / −0.01 ppm | <0.1 ppm |
| TOI-1130b, free normalization jumps at both exposure joins | −104 / −3 ppm | **103 / 141 ppm** |
| WASP-39b, remove transition integration 270 | +15.7 / +12.7 ppm | 5.6 / 8.2 ppm |
| WASP-127b, include spatial position and width | −15 / +71 ppm | 22 / 33 ppm |
| WASP-96b, include spatial position and width | −2 / +3 ppm | 28 / 3 ppm |
| HAT-P-12b, remove first five integrations | +1.9 ppm | 3.3 ppm |
| HAT-P-12b, include spatial position and width | −1.1 ppm | 9.7 ppm |
| WASP-166b, include spatial position and width | −0.8 ppm | 5.1 ppm |

The TOI-1130b result is particularly informative. Its exposure breaks nearly isolate the transit in the middle exposure. Free normalization of that exposure is exceptionally degenerate with transit depth. The large sensitivity does **not** demonstrate that there are real jumps. It demonstrates why blindly adding two step parameters would be unsafe.

A separate approximate finite-integration test at the saved geometry gave depth changes of about 4 ppm for WASP-96b, below 1 ppm for WASP-39b and smaller still for the other visits. I would still include a supersampling check for unusually long integrations.

---

## C8. Limb darkening

The choice to fix both coefficients is sound. It should be described as a deliberate survey choice with multiple precedents, rather than the unique BOWIE-ALIGN treatment.

| Published reduction | \(u_1\) | \(u_2\) |
|---|---|---|
| H30 Eureka! | Fixed | Fixed |
| W15 Eureka! nominal | Fixed | Free |
| W15 Eureka! second reduction | Fixed | Fixed |
| W94 Eureka! | Fixed | Free |
| T4 Eureka! | Free | Free |
| K7 Eureka! | Free | Free |
| W17 Eureka! | Free | Fixed |
| H30 Tiberius | Fixed | Fixed |
| GM Eureka! | Fixed | Fixed |
| GB Eureka! | Fixed, MPS2 | Fixed, MPS2 |
| CM spectroscopic | Fixed | Fixed |
| M166 Eureka! | Free | Free |
| C12 TEATRO spectroscopic | Fixed | Fixed |
| B1130 spectroscopic | Fixed | Fixed |
| R96 nominal exoTEDRF | Gaussian prior | Gaussian prior |
| R96 independent Eureka! | Four-parameter law, fixed | Four-parameter law, fixed |

W94's description contains an inconsistent ordinal for the coefficient it calls \(u_1\), but the fitted and fixed parameter names make its one-free-coefficient treatment clear.

The strongest controlled evidence is:

- **W15 §8.1.1:** freeing both coefficients in Tiberius produced a median depth approximately 32 ppm deeper than with both fixed.
- **CM, wavelength-binning investigation:** for G395H at R100, the discrepancy between binning before and after fitting fell from 110 ± 29 ppm with free LD to 37 ± 27 ppm with fixed LD. Above 4.5 µm it fell from 181 ± 51 ppm to 87 ± 48 ppm.

Those CM measurements are differences between binning procedures under different LD prescriptions. They should not be quoted as the direct bias of fixed LD.

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `limb_dark` | `quadratic` | H30, W15, T4, K7, GM, M166 | MATCHES | L–M λ | Keep |
| `u1` | Fixed | H30, GM, CM | MATCHES | M–H C/λ | Keep |
| `u2` | Fixed | H30, GM, CM | MATCHES | M–H C/λ | Keep |
| `u1` EPF start | 0.2 | Replaced by generated coefficients | SILENT | 0 | Keep |
| `u2` EPF start | 0.2 | Replaced by generated coefficients | SILENT | 0 | Keep |
| `u1` prior bounds | [0,1] fixed | Inactive | SILENT | 0 | Reconsider if freeing |
| `u2` prior bounds | [0,1] fixed | Inactive | SILENT | 0 | Reconsider if freeing |
| `use_generate_ld` | `exotic-ld` | H30, GM | MATCHES | M λ | Keep |
| `ld_file` | None | Generated models used | COMMON | 0 | Keep |
| `ld_file_white` | None | Custom white code reads HDF5 coefficients | SILENT | 0 | Keep |
| `recenter_ld_prior` | True | Inactive for fixed coefficients | SILENT | 0 | Document inactive |
| LD uncertainty treatment | No coefficient uncertainty | Common in fixed-LD reductions | COMMON | σ and correlated wavelength shifts | Perform alternative-LD sensitivity fits |

I recommend uniform nominal fixed LD, with two sensitivity reductions for representative targets:

1. Fit one coefficient using a physically allowed parameterization or an informative prior.
2. Repeat using another stellar grid or interpolation scheme.

Include a high-impact-parameter system such as HAT-P-30b, a cool host such as TOI-1130 and a hotter F star. For high-impact transits, unconstrained free coefficients are particularly vulnerable to geometry degeneracy.

---

## C9. Systematics, error treatment and step model

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| Baseline model | Multiplicative linear polynomial | H30, W15, T4, K7, CM | MATCHES | M–H λ if insufficient | Keep nominally |
| `c0` | Free, start 1 | H30, M166 | MATCHES | C normalization | Keep |
| `c0` prior | Uniform [0.9,1.1] | Flat priors common, M166 Gaussian | COMMON | L | Keep |
| `c1` | Free, start 0 | H30, W15, K7, CM | MATCHES | M–H λ | Keep |
| `c1` prior | Uniform [−0.1,+0.1] per day | Exact bounds unstated | SILENT | L if interior | Check posterior edges |
| Time centering | Detector mean | Standard numerical convention | COMMON | 0–L | Keep |
| No quadratic baseline | Default | H30, W15, CM use linear. C12 CASCADe includes quadratic | MATCHES | M–H λ in exceptional cases | Test when residuals warrant |
| No exponential ramp | Default | BOWIE nominal studies mostly linear | MATCHES | L–H λ | Inspect beginning of time series |
| No initial trim | `manual_clip=None` | M166 explicitly no trim, L178 no trim. GB FIREFLy trims 100, C12 CASCADe trims five | MATCHES | L normally, H if settling | Keep as starting rule, require inspection |
| No x-position regressor | Default | H30 linear only. ERS/W94/K7 ExoTiC-JEDI test x/y | MATCHES | L–M λ | Measure and test |
| No y-position regressor | Default | H30 nominal, M166 includes it | MATCHES | M–H λ for some visits | Diagnostic comparison |
| No FWHM regressor | Default | H30 nominal, M166 includes width, ERS uses width for tilt | MATCHES | M–H λ for some visits | Diagnostic comparison |
| No common-mode correction | Default | BOWIE nominal fits. B1130 uses common mode in final product | MATCHES | L–M λ | Compare for red-noise cases |
| No GP | Default | H30, CM spectroscopic. G26 uses GP | MATCHES | L–H λ and σ | Add only when justified |
| No spot model | Default | Common for quiet observations | COMMON | X λ for active hosts | Inspect for crossings and contamination |
| White likelihood | Independent normal, scale term included | Standard noise likelihood, M166 | COMMON | M σ | Keep |
| Spectroscopic likelihood | Eureka! scaled uncertainties | M166 | MATCHES | M σ | Keep |
| H30 original error scale | None | Three spectroscopic free parameters, H30 | MATCHES | σ underestimated in project experiment | Historical benchmark only |
| Survey `scatter_mult` | Free per white curve | M166 | MATCHES | σ; white parameter weighting | Keep |
| Spectroscopic `scatter_mult` | Free per bin | M166, error inflation in T4, W17, R96 | MATCHES | ~0.04 \(s\) depth change H30*, significant σ | Keep |
| Multiplier start | 1 | Exact start largely unpublished | SILENT | 0 if converged | Keep |
| Multiplier prior | Uniform [0.01,10] | M166 uses Gaussian, other works use jitter or rescaling | SILENT | L for long curves, M σ for short | Keep, test logarithmic prior |
| Permit multiplier below one | Yes | M166 permits values below one | COMMON | σ | Keep |
| No retrieval-level reinflation | Yes | Appropriate if light-curve noise handled adequately | COMMON | σ | Keep conditional on residual checks |
| No red-noise diagnostic requirement | Yes | BA, W15, GB, C12, M166 examine residual noise | AGAINST | M–X σ | Require RMS-binning checks |
| Step identification | White residuals alone | ERS PSF width, K7 guide stars and flux | AGAINST | X λ | Replace |
| Search after joint fit | Yes | No equivalent search found | AGAINST | H–X | Diagnostic only |
| Median search window | 15 integrations | No matching physical-timescale rule found | AGAINST | H–X | Use cadence-aware diagnostics |
| Four-block statistic | Slope-canceling combination | No matching published procedure found | AGAINST | H–X | Retire as fitting decision |
| Point-scatter estimate | MAD of successive differences | Robust noise estimate reasonable | COMMON | L–M σ | Retain as a diagnostic |
| Step significance denominator | \(\sigma_{\rm pt}\sqrt{5/15}\) | Does not account for median variance or correlations | AGAINST | False significance | Calibrate empirically |
| Contact exclusion | Exclude entire 60-point spans overlapping ingress/egress | Published tilt corrections do not require this exclusion | AGAINST | X λ | Inspect all integrations |
| Minimum usable integrations | 60 | No published equivalent | AGAINST | Incomplete visit assessment | Replace search requirement |
| Detection threshold | 10 nominal σ | No verified calibration for this statistic | AGAINST | H–X | Event review and injection test |
| Select maximum across detectors | Yes | Physical events compared across detectors, K7 | SILENT | M–H | Require coherent evidence |
| Search/refit iteration | Repeat to three events | No matching procedure found | AGAINST | X if same event repeatedly fit | Use unique reviewed events |
| Maximum step count | Three, fail on fourth | No physical justification | AGAINST | X visit rejection | Flag anomalous visit for review |
| Step timing start | Candidate midpoint | Unspecified | SILENT | L–M | Use identified physical time |
| Step time prior | ±10 integrations | K7 fits timing, exact prior not given | SILENT | L–H depending on constraint | Base on diagnostics |
| Shared step time | Same physical event for both detectors | K7 and ERS identify same event, CM models both | COMMON | L–M | Keep for confirmed tilts |
| Independent step amplitudes | Per detector | ERS, K7 | MATCHES | H λ if common amplitude forced | Keep |
| Step amplitude prior | Uniform ±0.1 | ERS pipeline 11 uniform, exact bounds unstated | SILENT | L normally | Keep broad, test sensitivity |
| Multiplicative factor | \(1+\sum_j A_jH(t-t_j)\) | Single step in K7, ERS, CM | COMMON | L for small multiple steps | Consistent model in both fits |
| Spectroscopic step timing | Fixed at white solution | K7 §3.1.3, ERS pipeline 11 | MATCHES | L–M λ | Keep |
| Spectroscopic step size | Free per channel | ERS pipeline 11, K7 | MATCHES | H λ if omitted | Keep |
| `steptimeN` convention | Days from first integration | Eureka! implementation detail | SILENT | X if shifted | Unit-test against actual integration indices |
| Transition integration masking | None | ERS pipelines 5 and 11 explicitly remove transition data | AGAINST | ~13–16 ppm in WASP-39b test* | Mask affected integrations |
| Exposure jumps | Treated like unknown tilt events | NG10 uses known exposure offsets | AGAINST | X λ, degeneracy near contacts | Use exposure IDs and identifiability test |
| Event reporting | `orbit.json` | Recording event information appropriate | COMMON | 0 | Retain additional diagnostic evidence |

### Is a fitted error multiplier scientifically preferable?

For this survey, **yes**, compared with treating the original propagated errors as exact.

The custom white likelihood correctly includes the normalization term:

\[
\ln \mathcal L=-\frac12\sum_i
\left[
\frac{(f_i-m_i)^2}{s^2\sigma_i^2}
+\ln(2\pi s^2\sigma_i^2)
\right].
\]

That is the appropriate likelihood for an unknown multiplicative Gaussian error scale.

The literature uses several related approaches:

- M166 explicitly fits `scatter_mult`.
- T4 and W17 include fitted error-inflation parameters.
- R96's primary reduction includes additive inflation.
- G26 fits a white-noise jitter term and a Gaussian process.
- Tiberius reductions commonly rescale photometric uncertainties to reduced \(\chi^2=1\).
- C12 CASCADe uses bootstrap uncertainty estimation.
- GB applies a correlated-noise correction.

The HAT-P-30b results support your choice:

| Quantity | NRS1 | NRS2 |
|---|---:|---:|
| Fitted median multiplier | 1.288 | 1.331 |
| Depth RMS change from original | 2.05 ppm | 3.23 ppm |
| Original median error | 41.1 ppm | 57.5 ppm |
| With fitted multiplier | 53.3 ppm | 76.0 ppm |
| Independent sampler-repeat depth RMS | 1.24 ppm | 1.59 ppm |

These are from `test1_error_multiplier` and `test2_sampler_noise`. The small changes in medians are expected. With a uniform multiplicative scaling of the entire light curve's uncertainties, the conditional optimum of the transit parameters is normally unchanged.

The remaining problem is temporal structure. A multiplier rescales diagonal errors. It cannot represent a slowly varying residual that resembles a transit or a correlated spectral error.

---

## C10. Sampler, optimizer, EPF and inactive alternatives

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `fit_method` | `[emcee]` | H30, W15, T4, K7, GM | MATCHES | L if converged | Keep |
| `run_myfuncs` | `batman_tr, polynomial` | H30, W15, T4 | MATCHES | M λ | Keep nominally |
| Optional `step` | Added when event identified | K7, ERS | MATCHES | H λ | Require reviewed event |
| `fit_par` | Local rendered EPF | Eureka! implementation | COMMON | 0 | Preserve rendered file |
| `old_fitparams` | None | Fresh fits | COMMON | 0 | Keep |
| `lsq_first` | True | W15, K7 use initial optimization | MATCHES | L–M via initialization | Keep |
| `lsq_method` | Powell | Exact optimizer generally unpublished for Eureka! | SILENT | L if reliable | Check success |
| `lsq_tol` | \(10^{-7}\) | Exact tolerance unstated | SILENT | L | Keep |
| `lsq_maxiter` | None | Default optimizer limit | SILENT | L | Record termination |
| White optimizer | Bounded Powell, posterior objective | Similar initial optimization, W15, K7 | COMMON | L–M | Call it likelihood optimization |
| White `xtol` | \(10^{-8}\) | Unspecified | SILENT | L | Keep |
| White `ftol` | \(10^{-10}\) | Unspecified | SILENT | L | Keep |
| White `maxfev` | 200,000 | Unspecified | SILENT | 0 if converged | Keep |
| Optimizer success test | Finite objective only | Insufficient as a convergence test | AGAINST | H if failed optimizer accepted | Require successful termination and alternative starts |
| `old_chain` | None | Fresh chain | COMMON | 0 | Keep |
| White walkers | 50 | H30 §3.1.2 | MATCHES | L–M Monte Carlo | Keep or increase for expanded model |
| Spectroscopic walkers | 50 | H30 spectroscopic count unstated, B1130 uses 50 in white analysis | COMMON | L | Keep |
| Minimum white walkers | `max(50,2d+2)` | Ensemble-sampling safeguard | SILENT | 0 normally | Keep |
| White steps | 3,000 | H30 | MATCHES | M for joint geometry | Extend adaptively |
| Spectroscopic steps | 3,000 | Variable, T4 1,000, CM 1,100 with 200 walkers | COMMON | L using observed repeat tests | Extend as required |
| White burn-in | 1,000 | H30 | MATCHES | L–M | Confirm against traces |
| Spectroscopic burn-in | 1,000 | T4 discards half, CM discards 100 | COMMON | L | Confirm against traces |
| Fixed stopping rule | Stop at specified steps | CM and GB explicitly check autocorrelation | AGAINST | L–H | Enforce convergence |
| White autocorrelation estimate | `tol=0` | CM and GB require sufficient chain length | AGAINST | σ, possible biased geometry | Enforce and retain chains |
| White walker spread | \(10^{-4}\max(|x|,10^{-3})\) | Local initialization around optimum common | SILENT | L–H for secondary modes | Check multiple dispersed starts |
| Walker clipping at prior edges | Small interior displacement | Exact implementation unstated | SILENT | M for boundary solutions | Inspect initial conditioning |
| White seed | 1234 for starting cloud | Reproducibility convention | SILENT | L Monte Carlo | Also seed sampler's random state |
| Spectroscopic seed | 1000 + process | Reproducibility convention | SILENT | L Monte Carlo | Prefer stable per-channel seed |
| Posterior summary | 16th, 50th, 84th | W17, M166 | MATCHES | L | Keep |
| `per` EPF nominal Gaussian | Fixed, width \(10^{-5}\) d | Fixed period, H30 | MATCHES | 0 from placeholder prior | Document fixed |
| `t0` EPF bounds | Fixed, [0,10] relative days | White geometry held fixed | COMMON | 0 | Keep |
| `inc` EPF bounds | Fixed, [0,90] | Same | COMMON | 0 | Keep |
| `a` EPF bounds | Fixed, [1,100] | Same | COMMON | 0 | Keep |
| `ecc` EPF bounds | Fixed, [0,1] | Same | COMMON | 0 from bounds | Make value target-specific |
| `w` EPF bounds | Fixed, [0,180] | Circular convention | SILENT | 0 | Permit full angle if eccentric |
| `ncpu` in sampler | 1 | Computational setting | SILENT | 0 | Keep |
| `allapers` | False | Single selected extraction | SILENT | 0 | Keep |
| `force_positivity` | False | Phase-curve option inactive | SILENT | 0 | Keep |
| `interp` | False | No interpolation needed for ordinary transit cadence | COMMON | 0 | Keep |
| `spotcon_file` | None | No spot-contrast model active | SILENT | 0 | Keep |
| `spotcon_file_white` | None | Inactive | SILENT | 0 | Keep |
| `recenter_spotcon_prior` | True | Inactive | SILENT | 0 | Keep |
| `common_mode_file` | Unset | Inactive | SILENT | 0 | Keep |
| `common_mode_name` | Unset | Inactive | SILENT | 0 | Keep |
| `pixelsampling` | Unset | Inactive | SILENT | 0 | Keep |
| `ydeg` | Unset | Inactive | SILENT | 0 | Keep |
| `oversample` for starry | Unset | Inactive, distinct from batman exposure integration | SILENT | 0 | Keep |
| `inputdirlist` | Unset | `multwhite` disabled | SILENT | 0 | Keep |
| `run_nlive` | `'min'` | Dynesty inactive | SILENT | 0 | Keep |
| `run_bound` | `'multi'` | Dynesty inactive | SILENT | 0 | Keep |
| `run_sample` | `'auto'` | Dynesty inactive | SILENT | 0 | Keep |
| `run_tol` | 0.01 | Dynesty inactive | SILENT | 0 | Keep |
| `dynesty_checkpoint` | False | Inactive | SILENT | 0 | Keep |
| `dynesty_resume` | False | Inactive | SILENT | 0 | Keep |
| `dynesty_checkpoint_every` | 600 s | Inactive | SILENT | 0 | Keep |
| `dynesty_checkpoint_file` | None | Inactive | SILENT | 0 | Keep |
| `dynesty_maxiter` | None | Inactive | SILENT | 0 | Keep |
| `dynesty_maxcall` | None | Inactive | SILENT | 0 | Keep |
| `run_dynamic` | False | Inactive | SILENT | 0 | Keep |
| `run_nlive_batch` | `'auto'` | Inactive | SILENT | 0 | Keep |
| `run_pfrac` | 0.5 | Inactive | SILENT | 0 | Keep |
| `exoplanet_first` | False | PyMC inactive | SILENT | 0 | Keep |
| `tune` | 3,000 | PyMC inactive | SILENT | 0 | Keep |
| `draws` | 1,500 | PyMC inactive | SILENT | 0 | Keep |
| `chains` | 3 | PyMC inactive | SILENT | 0 | Keep |
| `target_accept` | 0.85 | PyMC inactive | SILENT | 0 | Keep |
| `kernel_inputs` | Time | GP inactive | SILENT | 0 | Keep |
| `kernel_class` | Matérn 3/2 | GP inactive. G26 uses this kernel | SILENT | 0 | Keep |
| `GP_package` | `celerite` | GP inactive. G26 uses celerite | SILENT | 0 | Keep |

A small reproducibility issue is worth correcting. The custom white fit initializes its local random generator with 1234, but that alone does not explicitly seed the `emcee` transition generator. The saved value in `orbit.json` should identify both random states if exact reruns are intended.

---

## C11. G395M — direct comparison with the published reductions

### HAT-P-12b, program 1281

Crouzet et al. analyzed the 816 integrations with 30 groups each using two independent pipelines.

[Crouzet et al., arXiv:2507.18722, §§2–3 and 5](https://arxiv.org/abs/2507.18722)

| Setting | TEATRO | CASCADe | Survey |
|---|---|---|---|
| Calibration | jwst 1.10.2, contexts 1097/1100/1170 | jwst 1.13.4, context 1188 | 2.0.1/1535 |
| Starting files | Uncal | Uncal | Uncal |
| Jump | 6σ, neighbour flagging disabled | Pipeline jump after custom correction | 10σ |
| Bias | Standard | Standard | Scaled, smoothed group 1 |
| 1/f correction | Integration-level background | Group-level and integration-level, columns and rows | Group-level and integration-level columns |
| Group trace mask | — | 21-pixel source region | Nominal ±10 pixels |
| Flat and photom | Skipped | Skipped | Skipped |
| Wavecorr | Included | Omitted from selected steps | Skipped |
| Trace | Gaussian and third-order polynomial | Polynomial | Median-profile straightening |
| Extraction | Five-pixel total aperture | Six-pixel total aperture | Nine-pixel optimal aperture |
| Background | Median, starts five pixels from trace | Median row and column correction | Clipped constant fit |
| Spectroscopic grid | 117 bins of 0.02 µm | Same, with alternative resolutions tested | 58 R100 bins, plus published comparison |
| Clipping | 3σ, 31 integrations, five iterations | Additional bad-pixel filtering | 5σ, 25 integrations |
| Early integrations | No corresponding mandatory discard described | First five removed owing to early drift | None removed |
| Systematics | Linear trend | Quadratic time, FWHM and row position | Linear |
| Limb darkening | Quadratic STAGGER via ExoTETHyS, free white, fixed spectral | Calculated similarly | Fixed quadratic Stagger via ExoTiC-LD |
| Geometry | White-derived timing and impact parameter | TEATRO timing and adopted orbital parameters | White-fitted geometry |
| Sampling/errors | PyMC, two chains, 10,000 tuning and 100,000 draws, alternative error estimate | Bootstrap | emcee and fitted multiplier |

The survey is a legitimate independent reduction. It is materially different from both HAT-P-12b pipelines.

C12 §5.2 finds a roughly −95 ppm wavelength-dependent difference across the published spectrum between TEATRO and CASCADe, despite good aggregate agreement between their uncertainties. That result is particularly relevant to the survey's pass bar.

### WASP-166b, program 2062

This is the strongest directly applicable G395M Eureka! source.

[Mayo et al., arXiv:2501.00609, §§II–III.1.6, Tables 2–3](https://arxiv.org/abs/2501.00609)

The paper uses 8,880 integrations, three groups per integration, SUB2048 and NRS1.

| Setting | Published Eureka! reduction | Survey |
|---|---|---|
| Eureka! | 0.10 for Stages 2–6 | 1.4 |
| Stage 1 | MAST rateints, jwst 1.13.3 | Custom raw reduction |
| Jump | Default, tested skipping with negligible difference | Ordinary threshold 10 |
| Stage 1 custom bias/group subtraction | Not in adopted reduction | Both applied |
| Flat, photom, extract_1d | Skipped | Skipped |
| Wavecorr | Described as included | Skipped |
| Trace curvature | Gaussian estimation and integer shifts | Center-of-mass integer shifts |
| `bg_hw` | **8** | **8** |
| `spec_hw` | **4** | **4** |
| `bg_thresh` | [10,10] | [5,5] |
| `p3thresh` | 2.5 | 5 |
| `median_thresh` | **5** | **5** |
| `p7thresh` | 10 | 60 |
| Profile smoothing | None reported | 13-column cleaning window |
| Bad columns | Ten manually identified columns | Automatic MAD-based selection |
| `sigma` | 3 | 5 |
| `box_width` | 5 | 25 |
| `maxiters` | 20 | 5 |
| Spectral coverage | 2.80–5.17 µm | 2.88–5.143816 µm |
| R100 bins | 62 | 58 |
| Main published spectrum | 132 bins of 0.01797 µm | Comparison grid approximately 0.018 µm |
| Alternative grid | 600 bins, approximately R1000 | None |
| White geometry | Fit \(T_0,a/R_\star,i\) | Fit \(T_0,a/R_\star,i\) |
| Spectroscopic geometry | Fixed from white | Fixed from white |
| Limb darkening | Both quadratic coefficients free | Both fixed |
| Systematics | Linear time plus spatial centroid and width | Linear time |
| Error scaling | `scatter_mult` free | `scatter_mult` free |
| Manual integration removal | None after inspection | None |
| Sampler | Dynesty, 2,000 live points, tolerance 0.001 | emcee |

M166's extraction optimization is also informative. The tested configurations produced white-light MAD values from 196 to 203 ppm. That is only a few percent spread, supporting the use of a good common aperture as long as exceptions are identified.

M166's fitted white error multiplier was 1.737 ± 0.013. Your saved white result is 1.725. This is encouraging independent agreement for that particular noise estimate, even though the underlying extraction and systematics differ.

### The seven G395M C choices

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `ignore_low` | 766 | C12 CASCADe defines source region beginning near 600. Exact Eureka! anchor unpublished | SILENT | L–M blue edge | Keep after verifying both observations |
| `bg_hw` | 8 | **M166 Table 2 selects 8**, GB §3.2 uses >8 | MATCHES | L–M λ | Reclassify as published precedent |
| `xwindow` | `[766,2044]` | M166 uses approximately 1,320 illuminated columns, C12 extends extraction region | SILENT | L interior, coverage loss blue | Keep for stated range |
| `ywindow` | `[0,32]` | M166 and C12 SUB2048, full spatial region sensible | COMMON | L | Keep |
| `bg_method` | `median` | M166 and GB report median backgrounds, C12 explicitly uses medians. Installed implementation differs | COMMON | L–M λ | Document clipped-mean behavior |
| Science grid range | 2.88–5.143816 µm | M166 2.80–5.17, C12 centers 2.85–5.17, GB 2.726–5.181 | SILENT | Edge data omitted | Acceptable for 3–5 µm focus |
| White band | Same science-grid outer edges | M166/GB use broad detector bands | COMMON | L–M C | Keep and state explicitly |

### Other G395M decisions inherited from G395H

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| Jump threshold | 10 | C12 TEATRO 6, M166 default, GB skips | SILENT | L–M local | Test 6/10/off by group count |
| Scaled smooth bias | Group 1, 30 | H30 precedent for H, no comparable direct M precedent found | SILENT | L–M C/λ | Compare standard superbias |
| Group-level background | Enabled | C12 CASCADe and GB | MATCHES | M–H λ/σ | Keep |
| Group rejection | 3 | GB §3.2 | MATCHES | L–M λ | Keep |
| Group mask | 10 | C12 CASCADe 21-pixel region, GB ±6 | COMMON | L–M λ | Keep |
| Stage 1 smoothing | 11 | Exact M setting unstated | SILENT | L | Keep |
| Ramp | OLS_C | Standard ramp in C12 | COMMON | L–M | Keep |
| Skip photom | True | C12, M166, GB | MATCHES | L | Keep |
| Skip flat | True | C12, M166, GB | MATCHES | L–M | Keep |
| Skip wavecorr | True | C12 CASCADe omits, M166 includes | MATCHES | L–M λ | Validate WCS |
| Skip extract_1d | True | M166 | MATCHES | 0 | Keep |
| Optimal extraction | Yes | M166, GB | MATCHES | L–M | Keep |
| Curvature correction | Yes | M166, GB | MATCHES | H if disabled | Keep |
| Aperture | 4 | M166 explicitly selects 4 | MATCHES | L–M | Keep |
| Constant background | Degree zero | M166 and GB constant backgrounds | COMMON | L–M λ | Keep |
| Background time rejection | [5,5] | M166 [10,10], BOWIE [5,5] | COMMON | L–M local | Compare on representative visits |
| Background spatial rejection | 5 | GB 5, M166 2.5 | MATCHES | L–M local | Keep, compare |
| Profile | Median data, threshold 5 | M166 and GB | MATCHES | L–M | Keep |
| Profile cleaning window | 13 | M166 no smoothing, GB 20 | SILENT | L–M local | Test |
| `p5thresh` | 10 | Inactive | SILENT | 0 | Keep |
| `p7thresh` | 60 | M166 10, GB 20/30 | AGAINST | M–H local | Test smaller thresholds |
| Constant resolution edge ratio | 201/199 | M166 and GB use R100, exact formula unpublished | COMMON | L λ | Keep |
| Number of complete bins | 58 | M166 62 over larger range | SILENT | Coverage only | Keep |
| Binned clipping | 5, width 25 | M166 3, width 5, C12 3, width 31 | COMMON | L–M local | Track rejection fraction |
| MAD mask | 15, width 20 | M166 uses manual column mask | SILENT | H local | Add inspection |
| LD mode | `JWST_NIRSpec_G395M` | Mode-dependent models in GB | COMMON | L–M λ | Keep |
| Fixed Stagger quadratic | Both fixed | C12 spectral STAGGER, GB fixed MPS2, M166 both free | COMMON | M λ | Keep with sensitivity comparison |
| Linear time model | Yes | C12 TEATRO and GB | MATCHES | L–H λ | Compare with C12 CASCADe and M166 alternatives |
| Free error scaling | Yes | M166 | MATCHES | σ | Keep |
| Fixed spectral geometry | Yes | C12 TEATRO, M166, GB | MATCHES | M C/λ | Keep |
| No mandatory early trim | Yes | M166, C12 TEATRO | MATCHES | L for checked case* | Inspect each visit |

The actual G395M wavelength ranges I measured from the Stage 4 spectral files are 2.879267–5.175044 µm for HAT-P-12b and 2.878514–5.174314 µm for WASP-166b. These support the selected detector window.

The 58-bin result follows directly from the chosen full-bin rule,

\[
\lambda_{j+1}=\lambda_j\frac{201}{199}.
\]

With the arithmetic midpoint as the bin center, this gives \(R=100\) exactly before output rounding.

---

## C12. Comparison against published spectra

### Is the pass bar reasonable?

**As an internal trigger for investigation, yes. As a universal statistical definition of a successful reduction, no.**

There is no common published threshold of median absolute difference below 0.5 combined σ, fewer than 5% of bins beyond 2σ and an error ratio of 0.7–1.4.

The published comparisons use several different statistics.

| Study | Measured pipeline agreement |
|---|---|
| ERS, Methods, Transmission spectral analysis | Across eleven analyses, average inter-pipeline dispersion 199 ppm and average reported uncertainty 221 ppm at ten-pixel resolution. Each analysis was within 2.95σ of the weighted spectrum. |
| H30 §3.3 | Approximately 7 ppm overall mean difference, yet approximately 100 ppm wavelength-dependent difference across the spectrum. |
| W15 §§3.3, 8.1.1 | Median offset 38 ppm versus median depth precision 55 ppm, plus an unresolved NRS2 slope. |
| T4 §3.3 | Median differences of 6 and 28 ppm, below median precisions of 79 and 101 ppm for the two reductions. |
| GB §3.4 | Three reductions generally agree within 1σ without offsets, with some wavelength-dependent LD differences. |
| C12 §5.2 | 69% within 1σ and 95% within 2σ using the quadratic **mean** of the two uncertainties, alongside wavelength-dependent structure. |

The C12 statistic uses a different denominator from your quadrature sum. Its normalized differences cannot be directly substituted into your threshold.

### Statistical interpretation

For two independent Gaussian measurements of the same depth with correctly estimated uncertainties,

\[
z=\frac{d_1-d_2}{\sqrt{\sigma_1^2+\sigma_2^2}}
\]

has an expected median absolute value of 0.6745 and an expected fraction above 2σ of 4.55%.

Therefore, the 0.5 criterion is stricter than the expectation for independent measurements.

However, these are reductions of the **same photons**. Their measurement errors are positively correlated. If the uncertainties are equal and their correlation is \(\rho\),

\[
\operatorname{median}|z|\simeq0.6745\sqrt{1-\rho}.
\]

The 0.5 threshold corresponds to approximately \(\rho>0.45\). That is plausible for two similar reductions, but the correlation is unknown and depends on binning, extraction and noise treatment.

The fitted constant offset also reduces the residual scatter slightly. Finally, individual wavelength bins can share detector systematics.

The 5% tail criterion is sensitive to bin count. In a 30-bin detector spectrum, one outlier passes and two fail. Even under independent Gaussian residuals with no fitted offset, the probability of two or more such points is approximately 40%.

### Actual phase-one results

From the existing `compare.json` products, which use their respective published grids:

| Target | Detector | Compared bins | Median \(|z|\) | Beyond 2σ | Error ratio | Offset ppm | Result |
|---|---|---:|---:|---:|---:|---:|---|
| WASP-39b | NRS1 | 29 | 0.237 | 0% | 0.963 | −19 | Pass |
| | NRS2 | 29 | 0.202 | 0% | 1.000 | −15 | Pass |
| HAT-P-26b | NRS1 | 112 | 0.349 | 0% | 0.882 | +8 | Pass |
| | NRS2 | 115 | 0.359 | 0% | 0.897 | +25 | Pass |
| TOI-1130b | NRS1 | 28 | 0.526 | 0% | 1.399 | +21 | Fail |
| | NRS2 | 39 | 0.503 | 0% | 1.489 | +10 | Fail |
| WASP-127b | NRS1 | 23 | 0.487 | 0% | 0.999 | +142 | Pass |
| | NRS2 | 33 | 0.728 | 6.1% | 0.998 | +146 | Fail |
| WASP-96b | NRS1 | 86 | 0.333 | 0% | 1.479 | +48 | Fail |
| | NRS2 | 91 | 0.518 | 0% | 1.588 | +124 | Fail |
| HAT-P-12b | NRS1 | 115 | 0.453 | 0.9% | 0.841 | +12 | Pass |
| WASP-166b | NRS1 | 128 | 0.220 | 0.8% | 0.931 | +43 | Pass |

Four planets pass and three fail.

I would investigate the failures in this order:

1. **WASP-127b:** acquisition, extraction centering, wavelength solution, slit losses and independent reduction.
2. **TOI-1130b:** exposure boundaries, native-fit versus pre-binning, common-mode correction, orbital model and the NRS1 spectral autocorrelation identified in B1130 Appendix B.3.
3. **WASP-96b:** comparison-product provenance, additive versus multiplicative noise, PCA removal of detector drift, LD and the adopted global orbit. R96 §II.1 reports approximately 7% improvement in white scatter after removing the drift component. This does not by itself explain your 48–59% error excess.

### Detailed acceptance settings

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| Published reference | Separate comparison only | Independent comparisons in ERS, BA, GB | MATCHES | 0 on extraction | Keep |
| Second Stage 4–5 run | Published bin edges | Common bins for pipeline comparisons, T4, ERS | COMMON | M λ | Keep |
| Shared orbit between grids | Orbit from science grid | Controlled comparison reasonable | COMMON | L–M C | Keep |
| Exact match claim | Same nominal edges implies same measurement | CM and B1130 demonstrate binning-order effects | AGAINST | M–H λ | Compare binning method and actual pixels |
| Comparison column mask | Recalculated on comparison range | Exact behavior unpublished | SILENT | M–H local | Report differences or freeze verified masks |
| Published grid width interpretation | Archive full widths inferred | Data-product-specific | SILENT | H local if wrong | Verify against original tables |
| `EDGE_TOL_UM` | \(10^{-5}\) µm | Numerical convention | SILENT | L | Keep |
| Dropped published bins | Under 50% coverage | Exact cutoff unpublished | SILENT | Edge selection | Log and quantify retained fraction |
| Radius estimate | 50th percentile | Standard, M166 | MATCHES | L | Keep |
| Uncertainty | 16th/84th percentile differences | Common posterior reporting | MATCHES | L | Keep |
| Depth conversion | \(d=r^2\) | Standard transmission definition | MATCHES | 0 | Keep |
| Depth uncertainty | \(2r\) times symmetric radius error | Standard first-order propagation | COMMON | L | Prefer transformed quantiles |
| Comparison uncertainty | Quadrature sum | Common approximate residual statistic, C12 uses related normalization | COMMON | σ overstated for correlated reductions | Identify as descriptive |
| Offset estimator | Inverse-variance-weighted mean difference | Constant alignment common, W15, CM | COMMON | Removes C | Keep, retain absolute comparison |
| Offset groups | One per visit and detector | BA §4.4, CM mode offsets | COMMON | Protects C, loses some broadband information | Keep with detector-offset sensitivity |
| Median absolute threshold | <0.5 combined σ | No exact precedent located | SILENT | Selection effect | Use as review trigger |
| Tail threshold | <5% beyond 2 combined σ | C12 reports a related fraction | SILENT | Selection effect | Report count and finite-sample expectation |
| Error-ratio lower limit | 0.7 | No exact field threshold | SILENT | Selection effect | Investigate lower errors |
| Error-ratio upper limit | 1.4 | No exact field threshold | SILENT | Selection effect | Investigate higher errors |
| Linear residual slope | Weighted fit in ppm/µm | H30, C12, W15 | MATCHES | Diagnoses H λ | Keep |
| Slope uncertainty | Unscaled diagonal covariance | Ignores correlated differences | SILENT | σ | Use block/covariance sensitivity |
| Shape test affects pass | No | H30 and W15 explicitly investigate slopes | AGAINST | H λ | Require a documented shape review |
| Feature-band differences | Not explicitly tested | BA comparison includes molecular-band information | AGAINST | M–H λ | Add differential SO₂, CO₂, continuum tests |
| Failure behavior | Non-zero exit and review | Survey-specific engineering | SILENT | Protects against uncontrolled replacement | Keep |
| Interim spectrum retained | Yes under methods | Survey-specific decision | SILENT | Selection effect | Keep clearly labeled and exclude from final homogeneous claims |
| Science CSV written before pass | Yes | Engineering convention | SILENT | X if consumed prematurely | Require explicit accepted status upstream |
| Five-sigma neighbour rule | Specified in methods, absent from driver | No automatic equivalent located | AGAINST | X local | Flag and investigate |
| Multiple independent pipelines | Existing published comparison, no second uniform in-house reduction | ERS, BA, C12, GB use independent reductions | AGAINST | M–H λ failure detection | Add independent extraction for benchmarks and failures |

### Recommended pass procedure

I would preserve the maintainers' three numerical criteria for an initial automatic classification. Then add:

- **Absolute comparison** before detector offsets.
- **Shape comparison** after offsets, including a linear slope, runs of same-sign residuals, and broad wavelength structure.
- **Feature comparison**, using at least the SO₂ region near 4.05 µm, neighbouring continuum and the strong CO₂ region.
- **Error calibration** against white-noise expectations, time-binned residuals and a second reduction.
- **Science-grid comparison** using the same input light curves but independently derived depths where feasible.
- **Formal disposition** of any failure, with an identified cause or an explicit scientific exception.

A spectrum with a low median difference can contain an important coherent sulfur-band bias. A spectrum with an error ratio of 1.45 can be scientifically preferable if the comparison paper underestimated its errors.

---

## C13. Diagnostics, execution, disk use and bookkeeping

These are the remaining template and procedural choices. Most do not directly change a transit depth, but some influence whether a problem is detectable.

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| `isplots_S1` | 1 | Detector inspection is common, M166 | SILENT | 0 directly | Save trace-mask and bias diagnostics |
| S1 `nplots` | 5 | Exact count unstated | SILENT | 0 | Keep |
| `isplots_S3` | 1 | Extraction diagnostics in M166, B1130 | SILENT | 0 directly | Increase for benchmarks and failures |
| S3 `nplots` | 5 | Unstated | SILENT | 0 | Keep |
| S3 `vmin` | 0.97 | Plot choice | SILENT | 0 | Keep |
| S3 `vmax` | 1.03 | Plot choice | SILENT | 0 | Keep |
| S3 `time_axis` | `y` | Plot choice | SILENT | 0 | Keep |
| `isplots_S4` | 1 | Visual inspection common | SILENT | 0 directly | Retain column-mask figures |
| S4 `vmin` | 0.97 | Plot choice | SILENT | 0 | Keep |
| S4 `vmax` | 1.03 | Plot choice | SILENT | 0 | Keep |
| S4 `time_axis` | `y` | Plot choice | SILENT | 0 | Keep |
| `isplots_S5` | 1 | Insufficient for installed RMS and chain diagnostics, BA, GB | AGAINST | Missing σ checks | Set ≥3 or compute diagnostics separately |
| `nbin_plot` | None | Plot choice | SILENT | 0 | Keep |
| `hide_plots`, S1 | True | Batch operation | SILENT | 0 | Keep |
| `hide_plots`, S2 | True | Batch operation | SILENT | 0 | Keep |
| `hide_plots`, S3 | True | Batch operation | SILENT | 0 | Keep |
| `hide_plots`, S4 | True | Batch operation | SILENT | 0 | Keep |
| `hide_plots`, S5 | True | Batch operation | SILENT | 0 | Keep |
| `verbose`, S1 | True | Logging convention | SILENT | 0 | Keep |
| `verbose`, S3 | True | Logging convention | SILENT | 0 | Keep |
| `verbose`, S4 | True | Logging convention | SILENT | 0 | Keep |
| `verbose`, S5 | True | Logging convention | SILENT | 0 | Keep |
| `topdir`, S1–S5 | Per-target root | Engineering choice | SILENT | 0 | Include visit in future paths |
| S1 `inputdir` | `uncal/` | Standard raw input | COMMON | 0 | Keep |
| S1 `outputdir` | Detector/Stage1 | Engineering choice | SILENT | 0 | Keep |
| S2 `inputdir` | Newest Stage 1 | Engineering choice | SILENT | X if stale | Use explicit run ID |
| S2 `outputdir` | Detector/Stage2 | Engineering choice | SILENT | 0 | Keep |
| S3 `inputdir` | Newest Stage 2 | Engineering choice | SILENT | X if stale | Use explicit run ID |
| S3 `outputdir` | Detector/Stage3 | Engineering choice | SILENT | 0 | Keep |
| S4 `inputdir` | Newest completed Stage 3 | Engineering safeguard | SILENT | 0 normally | Keep with hashes |
| S4 `outputdir` | Science/published variant | Engineering safeguard | SILENT | 0 | Keep |
| S5 `inputdir` | Newest respective Stage 4 | Engineering choice | SILENT | X if stale | Use explicit lineage |
| S5 `outputdir` | Variant and process chunk | Engineering choice | SILENT | 0 | Keep |
| Template substitution | `targets.toml` plus detector defaults | Reproducible configuration useful, GM publishes control files | COMMON | 0 if correct | Save exact rendered inputs |
| Unknown target/detector | Error | Engineering safeguard | SILENT | 0 | Keep |
| S5 `skip_channels` | Complement of assigned channels | Computational choice | SILENT | 0 | Verify channel and coefficient indexing |
| S5 processes | Up to 32 | Computational choice | SILENT | 0 | Keep |
| Channel assignment | Round-robin | Computational choice | SILENT | 0 | Keep |
| BLAS threads per S5 process | One | Computational choice | SILENT | 0 | Keep |
| Historical CPU affinity | 24–55 | Computational choice | SILENT | 0 | Record as historical |
| Actual queue affinity | 8–37 and 38–67 | Computational choice | SILENT | 0 | Correct recipe documentation |
| Lane count | Two | Computational choice | SILENT | 0 | Keep |
| Process oversubscription | 32 workers on 30 CPUs per lane | Computational choice | SILENT | 0 except speed | Match concurrency to affinity if beneficial |
| Download concurrency | Four files | Engineering choice | SILENT | 0 | Keep |
| Download ahead | Two targets | Engineering choice | SILENT | 0 | Keep |
| Free-space thresholds | 25/40 GiB | Engineering choice | SILENT | 0 | Keep |
| Disk polling | 20 s | Engineering choice | SILENT | 0 | Keep |
| Timeouts | Download 3 h, S1–3 4 h, S4 1 h, white 2 h, S5 10 h | Engineering choice | SILENT | 0 if completed | Extend for adaptive chains |
| Download retries | Four, 120 s delay | Engineering choice | SILENT | 0 | Keep |
| Stage 5 channel completeness | File count plus channel-number check | Reproducibility safeguard | SILENT | 0 | Keep |
| Stage 3 completion marker | `STAGE3_COMPLETE` in development code | Reproducibility safeguard | SILENT | 0 | Keep, hash settings |
| Resume only after all detectors | Required by development driver | Sensible safeguard | SILENT | 0 | Keep |
| Earlier products moved aside | Timestamped directory | Sensible safeguard | SILENT | 0 | Keep |
| Failure to move products | Stops target | Sensible safeguard | SILENT | 0 | Keep |
| Existing S5 refusal | Yes | Sensible safeguard | SILENT | 0 | Keep |
| Compare freshness | Refuse fits older than orbit | Development safeguard | SILENT | 0 | Also compare hashes |
| HAT-P-26b/TOI-1130b old orbit schemas | No `steps` field | Development renderer expects `orbit["steps"]` | AGAINST | Rerun failure or provenance ambiguity | Version orbit schema, validate explicitly |
| Canonical driver | `driver_dev` reviewed, queue invokes `driver` | Does not establish reproducible production configuration | AGAINST | X if divergent | Consolidate and version |
| Cleanup of raw products | Delete after both Stage 3 completions | Storage policy | SILENT | 0 directly | Retain download manifest and checksums |
| Cleanup of S1/S2 | Delete after Stage 3 | Storage policy | SILENT | 0 directly | Preserve diagnostics, references and masks before deletion |
| Reference files excluded from disk total | Yes | Accounting convention | SILENT | 0 | Keep separate cache accounting |
| Wall-clock measurements | Historical H30 run | Hardware-specific | SILENT | 0 | Report as benchmark only |
| Aborted 32-process fit | Logged and restarted | Engineering history | SILENT | 0 if superseded | Keep provenance |
| White posterior retention | Summary only | Insufficient for subsequent correlated geometry checks | AGAINST | σ and reproducibility | Save chain, log probability and diagnostics |

I would avoid introducing an external pipeline for every target purely as a formal requirement. A second independent pipeline for each known-answer target, each major instrumental regime and every problematic visit would give most of the diagnostic benefit. The published independent reductions can fulfil part of that role, provided the comparison is genuinely independent.

---

## C14. Survey-level decisions in `methods.md`, Data

These choices affect interpretation of the reduced spectra and should be included in the eventual paper's methods.

| Setting | Our value | Published practice | Class | Likely effect | Recommendation |
|---|---|---|---|---|---|
| Homogeneous raw reduction | Every public eligible mode | BA, CM | MATCHES | Reduces uncontrolled M–H λ differences | Keep |
| Published spectra used for benchmarks | Yes | ERS, BA, GB | COMMON | 0 directly | Keep |
| Published NIRISS/MIRI retained | Yes | Multi-instrument literature commonly combines independent data | COMMON | M–H λ/C | Record different geometry and LD assumptions |
| Offset per detector/visit | Independent | BA §4.4, CM | COMMON | C, potential feature degeneracy | Keep |
| Offset prior | ±600 ppm | BA uses detector offsets, exact range survey-specific | SILENT | C, retrieval degeneracy | Check posterior boundaries |
| Bluer group reference | Yes | Choice of zero point conventional | COMMON | 0 under consistent relative model | Keep |
| Marginalizing offsets | Yes | Common retrieval strategy | COMMON | σ, degeneracy | Test offset sensitivity |
| No starspot correction | Uniform rule | Quiet-star analyses often do not require one | COMMON | Potential X λ for active stars | Retain independent activity checks |
| Mask known spot crossing | HD 189733b F322W2 | Outside the grating-specific audit | SILENT | H–X λ if unaddressed | Verify in separate NIRCam audit |
| Select lower-error overlapping mode | Cut at handoff | CM examines and offsets overlapping modes, BA uses detector offsets | SILENT | M–H λ | Test alternative handoffs |
| Retrieval begins at 1.02 µm | Survey choice | Outside G395H/M reduction | SILENT | 0 on grating depths | Hold for retrieval review |
| Native bins below R100 | Other modes | Resolution-dependent binning standard | COMMON | 0 for these gratings | Keep for other modes |
| Published modes remain at release resolution | Yes | Individual product use common | COMMON | 0 on current extraction | Keep with correct forward-model integration |
| Common grid for plots only | Yes | Avoids repeated interpolation | COMMON | 0 on fitted spectra | Keep |
| Catalog host parameters | Composite table | Literature-dependent stellar properties usual | COMMON | M λ through LD | Record source measurements |
| Planet mass and \(a/R_\star\) from most precise measurement | Retrieval-side rule | Can differ from transit-only fit | SILENT | Retrieval consistency | Reconcile with adopted white geometry |
| Superseded published files | Separate archive | Engineering policy | SILENT | 0 | Preserve provenance |
| No additional retrieval inflation | Yes | Defensible after validated time-series errors | COMMON | σ | Keep subject to correlated-noise checks |

---

# D. What I could not establish

1. **Exact unpublished BOWIE-ALIGN control files.** The papers do not establish every internal ECF switch, numerical prior, clipping implementation, `minmu`, profile threshold or initialization setting. I have not interpreted silence as confirmation.

2. **An Eureka! recipe for NGTS-2b in its individual paper.** Fairman et al. §§2.1–2.2 describe ExoTiC-JEDI and Tiberius. The later BOWIE-ALIGN population paper reports Eureka! and Tiberius products for the sample. The individual paper does not supply the missing Eureka! settings.

3. **A published automatic residual-step procedure equivalent to the development driver.** I found direct precedent for searching PSF-width changes, visually identifying events, checking positional diagnostics, using FGS data, fitting known discontinuities, normalizing different portions of time series and masking transition integrations. I did not find the four-block transit-residual detection procedure or its proposed significance threshold in the checked literature.

4. **A universal effect of the newer jwst release.** The project's HAT-P-30b experiment establishes a particular bad-pixel reference-file effect. I could not assign separate, universal ppm corrections to every change between the two pipeline releases.

5. **Full white-light convergence from the saved products.** I could inspect `orbit.json` autocorrelation estimates and the saved spectroscopic chains. The custom white fitter does not preserve the full posterior chain. Independent-start and multimodality checks therefore remain incomplete.

6. **End-to-end controlled extraction variants for every planet.** My additional numerical comparisons used existing Stage 4 products. They test light-curve modeling choices, not alternative reductions of the raw ramps. I did not modify the workspace, download replacement data or rerun the production pipeline.

7. **The complete final 20-planet dataset.** The inspected phase-one driver defines seven visits. It does not yet implement the full multi-visit, multi-instrument orbital solution in `methods.md`. An audit of PRISM and NIRCam would require their own instrument-specific templates.

8. **A physical justification for every accepted or excluded individual bin.** In particular, nominal agreement with a literature wavelength table does not establish identical contributing detector pixels, throughput or effective wavelength.

---

## Final recommendation

I would make the following the official survey prescription.

- **Retain** the BOWIE-derived detector calibration, group-level and integration-level 1/f treatment, nine-pixel optimal extraction as the starting aperture, R100 science grids, joint geometry, fixed Stagger limb darkening and fitted per-light-curve noise multipliers.
- **Replace** the automatic step-selection rule with an evidence-based event manifest and transition masks.
- **Require** detector and trace inspection, temporal residual-binning diagnostics, convergence tests and targeted comparison of alternative extraction parameters.
- **Implement** the actual multi-visit shared orbital solution and target-dependent eccentricity.
- **Retain** the existing pass bar as a trigger for investigation, augmented with absolute-depth, wavelength-dependent and molecular-feature comparisons.
- **Resolve WASP-127b, TOI-1130b and WASP-96b individually** before treating their spectra as accepted homogeneous products.

The scientific case for a common reduction is strong. The field precedent supports using a common methodology while allowing documented, instrumentally justified exceptions. That is the approach I would be comfortable defending in a referee report.

## The brief this review answered

You are an independent expert reviewer of a JWST transit data-reduction recipe. Read-only: change no file. You may
search the web and read papers; cite only papers you have checked exist (give the arXiv id or DOI and the section).

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey of 20 giant exoplanets reduces every public
NIRSpec (G395H, G395M, PRISM) and NIRCam grism transit in-house with Eureka! 1.4 at R = 100, to get homogeneous
3-5 um transmission spectra for atmospheric retrievals. The maintainer's rule: follow the published papers and the
field's common practice as closely as possible; every departure must be known and justified.

Read:
- reductions/RECIPE_USED.md        every setting now in use (G395H, then "Survey reductions", then G395M), with a
                                   source key per setting (R = BOWIE-ALIGN paper text, D = Eureka! demo default,
                                   C = our own choice, M = maintainer decision, P = per-target table)
- reductions/recipe_notes/recipe.md  what the BOWIE-ALIGN Eureka! papers state, with quotes, and the gaps they leave
- reductions/recipe_notes/downloads/ the saved paper texts (arXiv ids in the file names)
- reductions/driver_dev/           the driver (reduce.py, white_fit.py, compare.py, templates/*.ecf, *.epf, targets.toml)
- methods.md, section "Data"       the survey's data rules
- planets/literature/pdf/*.txt     other saved paper texts

Task. Independently establish what the field does for NIRSpec G395H and G395M transit reductions (the BOWIE-ALIGN
papers; the JWST ERS WASP-39b papers; other published Eureka! NIRSpec BOTS reductions; and, where Eureka! practice
is thin, ExoTiC-JEDI / Tiberius / FIREFLy practice). Then audit our recipe against it, setting by setting.

For EVERY setting and decision in RECIPE_USED.md and in the driver's templates (do not skip the small ones), give
one row: setting | our value | what the papers/field do (with citation) | class | likely effect on an R = 100
depth (ppm or fraction of a bin error, and whether it is wavelength-dependent) | recommendation.
Classes: MATCHES (a named paper does the same), COMMON (field-typical though our source paper is silent),
SILENT (no paper states it; our choice is reasonable), AGAINST (the field does something else, or it is unusual).

Be sure to cover, with your own judgement and evidence:
1. One orbit (a/R*, inclination, mid-transit time) shared by NRS1 and NRS2 in a joint white-light fit, and shared
   by all visits of a planet, against fitting each detector separately. What do most papers do? What is best
   practice when the aim is a homogeneous spectrum for retrieval?
2. Limb darkening fixed to ExoTiC-LD Stagger 3D quadratic values per bin, against fitting one or both coefficients.
3. A fitted error multiplier per light curve (Eureka! scatter_mult) against other error treatments.
4. Mirror tilt events and exposure-boundary jumps: how papers identify them (by eye, guide-star data, trace
   position/FWHM) and model them; is any automatic residual search published? Our current automatic step search
   was reviewed and found unsafe (blind at ingress/egress; can refit one jump). What should a survey do instead
   that follows precedent?
5. jwst 2.0.1 with CRDS pmap 1535 against the versions the papers used; known changes that move G395H spectra.
6. Stage 1: jump threshold 10, group-level background subtraction with trace mask, bias correction "smooth"
   group 1 window 30, ramp fit; Stage 2: skipped photom, flat field, wavecorr, extract_1d.
7. Stage 3: optimal extraction half-width 4, background half-widths 8/10, median column background, outlier
   thresholds, curvature correction, window choices; Stage 4: outlier clipping, MAD column mask, R = 100 bins on
   the published HAT-P-30b bin edges for every G395H planet; half-covered bins dropped.
8. Stage 5: linear-in-time baseline only, no trimming of early integrations, e = 0 and fixed period, uniform
   priors, emcee 50 walkers x 3000 steps with 1000 burn-in (is that converged for these fits?), geometry fixed in
   the spectroscopic fits.
9. G395M: NRS1 only, constant R = 100 from 2.88 um, the seven "C" choices at the end of RECIPE_USED.md. What did
   the published G395M reductions of HAT-P-12b (program 1281) and WASP-166b (program 2062) do?
10. The pass bar against published spectra (median |diff| < 0.5 sigma, < 5 % of bins beyond 2 sigma, error
    ratio 0.7-1.4): is this a reasonable acceptance test by the field's standard of pipeline-to-pipeline agreement?
11. Anything the field routinely does that this recipe lacks (e.g. 1/f treatment details, time-series outlier
    rejection, Allan-variance checks, x/y or FWHM decorrelation, multiple independent pipelines).

Form of the answer: (a) a short verdict; (b) the list of AGAINST items ranked by expected effect on the spectrum,
each with the citation and the fix that would bring it in line; (c) the full table; (d) what you could not check.
