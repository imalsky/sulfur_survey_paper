# Referee report — JWST sulfur survey

**Recommendation — Major revision before launch.** The methodology can support a valuable survey of **model-conditional atmospheric S/O constraints**, including genuinely informative measurements and limits. I would reject a paper that equates posterior narrowing with elemental detection, treats all 14 planets as equally informative, or claims an obliquity-dependent formation signature from this sample.

I reviewed the requested documents, all 14 run specifications and chemistry configurations, relevant implementation code and the interim HD 189733b posterior. No files were changed. References below use filenames relative to the repository, abbreviated where unambiguous. The handoff and your subsequent decisions take precedence.

## Ranked findings

### 1. Critical — The planned reductions include incorrect astronomical events

**Verified.** The survey builder expects two G395H visits each for WASP-39b, HAT-P-26b and TOI-1130b, and four NIRCam visits for HD 189733b. The observation inventory and STScI records establish the following corrections.

| Planet | Retain for transmission | Exclude |
|---|---|---|
| WASP-39b | 1366/003 G395H | [5634/001 eclipse](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/5634/) |
| HAT-P-26b | 1312/003 | [1312/104 eclipse](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/1312/) |
| TOI-1130b | 3385/002 | [3385/001 observes planet c](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/3385/) |
| HD 189733b | 1633/004 and 005 | [1185/001 and 1274/001 eclipses](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html) |

`scratch/survey_build/planets.py:28-41,61-73`, `scratch/survey_decisions/sample_check/candidates.csv:32,132,436,750`.

WASP-39b's public 1366/002 F322W2 and 1366/004 PRISM transits are missing from the builder. The builder also falls back to published `INTERIM` inputs when reductions are missing (`build_survey.py:288-318,334-335`).

**Inferred.** This blocks the planned rebuild. Establish a program/observation/planet/event manifest before processing. Record overlap and saturation cuts separately. TOI-1130 has [approximately two-hour transit timing variations](https://arxiv.org/html/2605.02036v1), requiring appropriate visit epochs within the shared geometry. These findings concern the rebuild, without implicating the interim spectra.

### 2. Critical — The S/O classification lacks an operational definition

**Verified.** The handoff specifies posterior narrowing without thresholds. S/O has a four-decade log-uniform prior. Failed chemical solves receive zero likelihood. The report calculates contraction for Kzz alone, and its conditioning parameters omit S/O (`survey_prelaunch_handoff.md:50-55`, `wasp39b_all.yaml:70-76`, `docs/method.md:119-121`, `nautilus_report.py:176-185,217-237`, `constants.py:151-153`).

**Inferred.** Prespecify and calibrate a classification on log S/O.

- **Measured** requires substantial contraction, two likelihood-supported boundaries away from prior edges, and identifiable sulfur-sensitive spectral structure after marginalizing nuisance parameters.
- **Limit** requires one supported boundary. Quote a directional 95% bound and its dependence on the opposite prior edge.
- **Unconstrained** covers weak contraction, prior-dominated bounds and unresolved competing solutions.

Compare against the distribution surviving temperature and numerical validity checks without observational weighting. Examine rejection versus S/O, metallicity, temperature and mixing. A failed numerical validation warrants withholding the classification. A finite lower prior bound cannot establish sulfur detection.

### 3. Critical — The population comparison is severely confounded

**Verified.** Recounting the actual sample gives five aligned, four misaligned and five ambiguous/unmeasured planets. Above the table's 6100 K threshold, **NGTS-2b is the sole aligned planet against three misaligned planets**. Its UV proxy is WASP-17. All three misaligned planets use HD 149026. TOI-1130c's obliquity cannot be assigned to b.

`obliquity/obliquity.csv:2-19`, `hosts_params/uv_assignment.csv:6,10,15,20`, `survey_methodology.md:140-142`.

**Inferred.** The hot-host comparison perfectly confounds alignment with UV proxy identity. Treat it as descriptive. For broader population estimates, use hierarchical likelihoods from weighted posterior samples divided by the corresponding individual priors, retaining limits and weak constraints. Report effective sample sizes, selection effects and leave-one-planet-out sensitivity. Avoid formation or migration claims.

### 4. High — Temperature strongly controls the inferred abundance

**Verified.** The interim HD 189733b fit gives S/O 8.63× solar, correlation 0.80 with Tirr, and correlation 0.67 for log S/H with Tirr. Its strongest sulfur contribution is H₂S at 3.78 µm (`notes.md:229-255`).

My independent weighted calculation from `output/survey_reports/hd189733b_all_nautilus/nautilus_posterior.npz` reproduces the published internal median.

| Posterior Tirr subset | Median S/O, solar |
|---|---:|
| Lowest quartile, <1589 K | 5.37 |
| Highest quartile, >1736 K | 12.95 |

**Inferred.** Retain the wide prior. Publish joint distributions, conditional intervals, edge probabilities and S/H calculated row-by-row alongside O/H. Quantify which wavelength regions supply the constraint. G395H's detector gap removes precisely the region of maximum H₂S sensitivity in this example (`notes.md:1337-1338`). The interim result uses Fu's corrected spectrum and cannot establish the final uncorrected-data result (`notes.md:1297-1302`).

### 5. High — Reduction agreement does not establish uncertainty calibration

**Verified.** The comparison script still enforces RMS <1σ and fewer than 10% outside 2σ. It records the error ratio without enforcing it. The original recipe fixes separate detector orbits and omits the multiplier. Its illustrative \(a/R_\star\) upper bound of 12 excludes the nominal HAT-P-26b and TOI-1130b values.

`reductions/driver/compare.py:23-25,44-77`, `RECIPE_USED.md:63-70`, `hatp26b_survey.yaml:5`, `toi1130b_survey.yaml:5`.

BOWIE-ALIGN Eureka! reductions had target-specific tuning. WASP-15b retained a detector slope. Kepler-12b shows visit-dependent clouds and H₂S in only one visit (`eureka_recipe/recipe.md:28-37,377-379`, `notes.md:1484-1488`).

**Inferred.** Implement today's exact acceptance criteria, define the sigma denominator and compare matched bin integrals. Test correlated residuals, spectral slopes, shared-orbit uncertainty, limb darkening and visit consistency. Scatter scaling cannot remove chromatic covariance. Complete the spot audit and quantify residual contamination after offsets. HAT-P-12b's paper explicitly did not investigate unocculted heterogeneity (`literature/answers.md:40-42`).

### 6. High — Chemistry and cloud assumptions can dominate S/O

**Verified.** Earlier fixed-parameter WASP-39b tests moved SO₂ by −122 ppm for dayside geometry and −98 ppm for two limbs. A 1σ mass perturbation moved CO₂ by −131 ppm. The cloud prescription previously changed inferred S/O by approximately sixteenfold. UV proxies differ substantially below 200 nm (`notes.md:1669-1683`, `survey_prelaunch_handoff.md:40-48,57`).

The configurations disable condensation and ion chemistry. Mie opacity enters only radiative transfer (`w39b_survey.yaml:72-80,126-132`, `docs/method.md:39-47`).

**Inferred.** These tests establish plausible systematic sensitivity, without quantifying final posterior bias. The HD 189733b UV test concerns an H₂S-dominated atmosphere and cannot validate SO₂-dominated planets. Examine Mie abundance, particle radius and haze correlations jointly, particularly around the overlapping 8.7 µm feature. Report S/O as the inferred gas-column elemental input. Condensate sequestration, omitted H⁻ and metal opacity, and hot-atmosphere chemistry restrict interpretation.

### 7. High — The absorber and temperature checks need stronger coverage

**Verified.** The 14-molecule list includes CS and H₂CO. The screen defaults to zero additional prior states, tests installed tables and skips uncertified states. CS₂ is installed locally with missing hot bands and air broadening, yet remains hardcoded as lacking opacity (`wasp39b_all.yaml:45-47`, `opacity_leave_one_out.py:36-64,123-136,199-205`, `data/exomolop/provenance.json:74-99`, `constants.py:159-161`).

RT accepts 220–2980 K and chemistry up to 6000 K. The 100-bar bottom error at Tint 200 K remains unmeasured. Earlier cold, strongly mixed cases differed by up to 628 ppm when extended deeper (`docs/method.md:66-69`, `notes.md:969-989`).

**Inferred.** Require diverse certified states, explicit CS₂/C₂H₄ coverage, combined omitted-opacity checks and posterior verification. The HSO abundance alarm cannot bound spectral error. Test representative cold corners at the actual prior floor and report posterior mass below T(100 bar)=1450 K. Thermochemical polynomial coverage does not validate every kinetic rate.

### 8. High — The warm-start gate has limited statistical reach

**Verified.** Four exploration draws produced persistent alternative certified states differing by 39–69 ppm. The cold check compares jointly certified marginal quantiles only. HD 189733b passed, although nine sampled warm rejections recovered appreciable likelihood. Narrow synthetic modes escaped even 3000 live points (`notes.md:239-240,657-668`, `docs/method.md:154-181`, `survey_methodology.md:124-132`).

**Inferred.** Retain 1000 live points and the WASP-39b gate. Require completed sampling, executed checks, acceptable cold losses, sufficient reweighting support and stable S/O tails. Investigate recovered high-likelihood rejects using sampling weights. A skipped check cannot pass. Withhold affected results if unresolved. Avoid warm-run evidence claims.

### 9. High — One successful injection is insufficient

**Verified.** The proposed 95% inclusion test can pass an uninformative posterior. The generator uses its own forward model and one common injected offset for nonreference groups. The draft promises mismatched clouds and temperature (`survey_prelaunch_handoff.md:28`, `pipeline.py:745-793`, `survey_methodology.md:119-120`).

**Inferred.** Include informative and weak-sulfur injections, realistic distinct offsets and a mismatched atmosphere. Assess bias, contraction and false measurement classification. Keep the MIRI reference extension. Existing grid ladders already pass their 25 ppm criterion (`notes.md:1567-1574`). Blanket repeat seeds, separate cold twins and another interim campaign are unnecessary.

### 10. Moderate — Documentation conflicts remain

**Verified.** The drafts retain 16 planets and incorrectly attribute four published reductions. WASP-94Ab references NRS1 despite bluer NIRISS. HD 209458b includes MIRI despite handoff wording. Kepler-12b still uses an averaged spectrum. UV matching uses stellar Teff. The actual chemistry top is 10⁻⁸ bar (`survey_summary.md:46-56`, `wasp94ab_all.yaml:30-32`, `hd209458b_all.yaml:28-37`, `kepler12b_all.yaml:28-30`, `survey_prelaunch_handoff.md:40,51,92`, `w39b_survey.yaml:86-90`).

## Top 5 changes before launch — Inferred

1. Correct the transit manifest and prohibit unintended interim fallback.
2. Implement the agreed reduction tests and audit chromatic residuals.
3. Freeze S/O classification, numerical failure rules and population analysis.
4. Strengthen injection recovery, absorber coverage and cold-boundary validation.
5. Require a completed WASP-39b cold gate and verified final specifications.

## Top 5 limitations the paper must state — Inferred

1. Atmospheric gas-phase S/O is conditional on chemistry, clouds and temperature.
2. UV activity, one-dimensional geometry and fixed masses introduce unpropagated uncertainties.
3. Missing absorbers, temperature extrapolation and deep quenching restrict validity.
4. Correlated observational errors, stellar contamination and incomplete sampling can bias constraints.
5. Selection, unequal wavelength coverage and the confounded obliquity sample preclude strong population-level formation conclusions.