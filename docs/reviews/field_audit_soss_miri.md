# Independent audit of NIRISS SOSS and MIRI LRS

I inspected the survey rules, the existing G395 reduction recipe, the installed Eureka! 1.4 source and templates, the original reduction papers, and the archived numerical spectra. I also calculated several comparisons directly from the published spectrum files.

**No files were changed.** I did not run a reduction, so the recipes below are recommendations for validation, not tested configurations.

## Executive conclusions

| Question | Conclusion |
|---|---|
| Can Eureka! reduce MIRI LRS? | **Yes.** There are direct precedents on WASP-39b and HD 209458b. |
| Can Eureka! reduce SOSS? | **Yes, with significant qualifications.** Published examples exist, but the installed implementation lacks several corrections that have demonstrably affected transmission spectra. |
| Which SOSS pipeline would I choose? | **exoTEDRF for detector processing and extraction, followed by the survey's Eureka! light-curve fitting.** I would test a fully Eureka! reduction independently. |
| Is HD 209458b 2667/51 a transit? | **Yes, a badly truncated primary transit.** It contains ingress and only 19% of the full-transit interval. The existing survey white-light fitting procedure is unsuitable. |
| Is the WASP-39b drop beyond 10 µm real in the published data? | **Yes.** All three independent reductions recover a decrease of approximately 1,100 ppm. Its physical origin remains unresolved. |
| Is this a universal MIRI problem? | **No evidence for that.** Other targets exhibit very different behaviour. |
| Recommended MIRI science range | **5.0–10.0 µm for every planet**, initially. Reduce and publish the diagnostic spectrum through 12 µm separately. |
| Do the two existing Eureka! repairs apply? | **Yes, both modes use the affected shared code**, subject to the particular gain and extraction paths being exercised. |
| Most important additional concern | MIRI at \(R=100\) can have seriously undersampled systematics. A uniform bin-origin and bin-width robustness test is essential. |

The two most consequential findings for the survey are the incomplete HD 209458b transit and the recent demonstration that the timing of the SOSS 1/f correction can change the **shape** of the transmission spectrum.

---

# 1. The nine observations

I cross-checked the programme and observation identities against the [STScI TrExoLiSTS observing catalogue](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html) and the papers.

## 1.1 Observation identification

| Planet | Programme/observation | Mode | Groups | Integrations where established | Important qualification |
|---|---:|---|---:|---:|---|
| WASP-39b | 1366/1 | SOSS SUBSTRIP256 | 9 | 537 | Numerous independent reductions |
| WASP-96b | 2734/2 | SOSS SUBSTRIP256 | 14 | 280 | Additional 11 F277W integrations |
| HAT-P-12b | 1281/3 | SOSS SUBSTRIP256 | 15 | 254 | No F277W exposure |
| WASP-166b | 2062/4 | SOSS SUBSTRIP96 | 2 | 4,836 | Order 1, additional 20 F277W integrations |
| WASP-94Ab | 5924/4 | SOSS SUBSTRIP256 | 3 | 1,458 | Companion near detector edge |
| TOI-1130b | 3385/4 | SOSS SUBSTRIP256 | 2 | 1,320 | Planet b confirmed by paper, no F277W |
| WASP-39b | 2783/1 | MIRI SLITLESSPRISM | 100 | 1,779 | Unsaturated |
| HAT-P-12b | 1281/1 | MIRI SLITLESSPRISM | 150 | — | Published spectrum, incomplete method description |
| HD 209458b | 2667/51 | MIRI SLITLESSPRISM | 7 | 20,191 | Partial transit |

These are all primary-transit observations. For a production reduction I would take `NGROUPS`, integration numbering, subarray coordinates, actual exposure boundaries and timing from the downloaded headers. There are minor inconsistencies between papers' prose descriptions and catalogue values, particularly in the early WASP-39b SOSS literature.

### HD 209458b deserves immediate attention

The observation is listed in [programme 2667](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/2667/) as a transit. The original observation 1 was skipped and the executed visit appears as observation 51.

Chubb & Grant et al., [arXiv:2606.00177](https://arxiv.org/abs/2606.00177), §2 and Figure 1, explicitly state:

> “these observations only captured a partial transit: ingress plus 19% of full transit”

The observation took place on 14 July 2023. It lasted approximately 7.14 hours, with an extensive pre-transit baseline. The timing was wrong for capturing the complete event.

It is neither an eclipse nor a phase curve.

This has a direct consequence for `code/reduction_pipeline/`. The current prior on \(t_0\) excludes part of the data-span boundaries, and the procedure expects the white-light curve to determine \(t_0,a/R_*,i\). In this observation, the transit centre is outside the useful observed transit interval. The data cannot independently constrain the ordinary white-light geometry in the same manner as a complete transit.

**I would introduce a general coverage rule before reducing MIRI.** Any visit missing a complete transit and adequate baseline on both sides cannot qualify through the ordinary free-geometry procedure. It can be reduced for comparison using independently measured orbital parameters, with their uncertainty propagated.

For strict uniformity, the alternatives are to apply externally constrained geometry to all MIRI visits or to keep incomplete visits outside the primary in-house sample. I would retain the existing complete-transit method and classify incomplete visits separately pending that decision.

---

# 2. NIRISS SOSS reductions of the six targets

I distinguish an end-to-end Eureka! reduction from a reduction that uses Eureka! only for early calibration or light-curve fitting. Several papers described as using Eureka! fall into the latter categories.

## 2.1 WASP-39b — 1366/1

### Feinstein et al. (2023)

[DOI:10.1038/s41586-022-05674-1](https://doi.org/10.1038/s41586-022-05674-1), Methods, **Data Reduction** and **Light Curve Fitting**, Extended Data Table 1 and Extended Data Figure 5.

This is an unusually valuable comparison because six reductions were applied to the same observation.

> “We find broad agreement in the overall structure of the transmission spectra”

The important differences are as follows.

| Pipeline | Detector and calibration | Extraction | Light-curve fitting |
|---|---|---|---|
| **nirHiss**, adopted | Eureka! Stages 1–2, principally default JWST processing. STScI background scaled by 0.881. Smoothed F277W contaminant image scaled by 2.81. Integration-level residual stripe correction. | Midpoint of trace horns, LA Cosmic and 4σ cleaning, local interpolation, 24-pixel box. No explicit target-order deblending according to the comparison table. | `chromatic_fitting`, PyMC3/NUTS, quadratic time dependence, quadratic LD with ExoTiC-LD Gaussian priors of width 0.05. |
| **supreme-SPOON** | Standard detector corrections through reference pixels. Group-level scaled out-of-transit template and column medians, masking trace and bad pixels. Background measured using approximately x=300–500, y=210–250. Dark omitted. WCS, source type and flat applied. | Local hot-pixel correction, edge tracing, APPLESOSS and ATOCA, 25-pixel aperture, 5σ rejection. No explicit zeroth-order image subtraction. | `juliet`, approximately two-pixel spectral channels, linear trend, jitter, quadratic Kipping LD with theoretical priors of width 0.1. |
| **transitspectroscopy** | Starts from JWST `rateints`. STScI background scaled by 0.909 using x=500–800, y=210–250. Removes scaled out-of-transit spectrum and estimates residual stripes 20–35 pixels from trace. | Double-Gaussian correlation, spline trace, 30-pixel box, 5σ cleaning. | `juliet`, pixel-resolution curves, Matérn-3/2 GP, jitter, square-root LD with ATLAS-based priors. |
| **NAMELESS** | JWST detector calibration, WCS, source type and flat. Background scaling from low-percentile pixels. Integration-level scaled-median residual correction. | Second-derivative 4σ bad-pixel test, replacement of nonpositive pixels, Gaussian-smoothed trace and spline, 30-pixel box. | ExoTEP, `emcee`, linear time trend, fitted scatter and quadratic LD. |
| **iraclis** | `rateints`, flat-fielding, DQ screening, two-direction 5σ rejection and 2D interpolation. Sky and residual column corrections. | Drift-adjusted wavelength map, subpixel extraction, approximately 10 Å spectral and 1.5-pixel spatial sampling over ±25 pixels. | PyLightcurve, ExoTETHyS, quadratic time dependence and `emcee`. Spatial decontamination after fitting. |
| **FIREFLy** | JWST initial calibration with independent cosmic-ray cleaning and integration-level background/stripe correction. | Order 1, aperture selected by measured scatter, 120 approximately equal-count channels. | White-light MCMC, iterative `lmfit` spectroscopic fitting and quadratic LD. |

The analysis generally discarded the first 15 minutes because of an initial settling trend. The early wavelength calibration used the `spectrace_0023` reference. The principal coverage was order 1 from approximately 0.85–2.8 µm and order 2 below 0.85 µm. Intersecting zeroth orders were excluded or corrected.

**Public material:** [Feinstein's WASP-39b NIRISS repository](https://github.com/afeinstein20/wasp39b_niriss_paper). I did not establish a complete, directly reusable Eureka! Stage 1–5 control set for the adopted reduction. In particular, the adopted extraction was nirHiss.

### Carter & May et al. (2024)

[arXiv:2407.13893](https://arxiv.org/abs/2407.13893), Methods, **Data Selection**, **White Light Curve Analysis**, **Spectrophotometric Light Curve Fitting** and **Wavelength Binning Investigation**.

This is the most useful reference for the survey's intended light-curve methodology.

They adopted the lower-scatter **supreme-SPOON extraction** from the original ERS work. They determined orbital geometry jointly using other JWST modes and ancillary transit/RV information. Their SOSS white-light fit included a Matérn-3/2 GP. They then used **Eureka! for the spectroscopic light curves**, with a linear baseline, fixed geometry, `batman`, and theoretical quadratic LD in the adopted solution.

> “we exclude ∼100 columns that are impacted by zeroth-order contamination”

Their usable ranges are approximately 0.873–2.808 µm for order 1 and 0.630–0.853 µm for order 2.

Their binning tests are particularly important.

| Comparison | Reported difference |
|---|---:|
| Bin before versus after fitting, fixed LD | \(3\pm13\) ppm |
| Same comparison, fitted LD | \(32\pm14\) ppm |
| Fitted LD beyond 2.2 µm | \(123\pm58\) ppm |

This supports the survey's choice to fit binned channels at \(R=100\) with fixed theoretical LD.

**Controls are public.** [Zenodo 10161743](https://doi.org/10.5281/zenodo.10161743). I inspected the local copies of the order 1 and 2 \(R=100\) Stage 4 ECFs. They use explicit wavelength inputs, binned clipping at 5σ with a ten-point window, five iterations, masked replacements, drift recording without correction, and 3D limb darkening.

I could not verify a complete end-to-end SOSS Eureka! control set there. The extraction was performed upstream.

### Holmberg & Madhusudhan (2023)

[arXiv:2306.04676](https://arxiv.org/abs/2306.04676), §§4–7, especially Figures 17–18. Their JExoRES analysis covers both WASP-39b and WASP-96b.

They used JWST 1.5.3 calibrated integrations, including detector corrections, dark, linearity, jump, ramp and flat. They developed connected-region bad-pixel and snowball identification, used the scaled STScI background, mapped Gaia field sources, incorporated F277W information, and explicitly modelled dispersed contaminants.

Their extraction simultaneously fits spatial profiles of overlapping orders and a per-column background component, using a wide 60-pixel aperture. White curves were fitted with `batman`, `emcee`, a linear trend and fitted quadratic LD. Empirical low-resolution LD was subsequently used at higher resolution.

Their comparison of optimal extraction and a 40-pixel box is reassuring:

> “We find no significant difference between the two extraction methods”

Optimal extraction nevertheless improved the noise by more than 10% at the longest wavelengths. Their estimated field-star contamination reached approximately **250 ppm near 2.5 µm** in WASP-39b.

That is a significant warning for the sulfur survey. Agreement on target-order overlap does not establish that field contamination is negligible.

---

## 2.2 WASP-96b — 2734/2

This is the strongest available test of whether a simplified SOSS detector treatment is sufficient.

### Radica et al. (2023)

[arXiv:2305.17001](https://arxiv.org/abs/2305.17001), §§2.2.1–2.2.4, §§3.1–3.2 and Appendices A–C.

The adopted reduction was **supreme-SPOON**.

1. **Detector processing.** DQ initialization, saturation, superbias and reference pixels. A scaled zodiacal background and light-curve-scaled out-of-transit template were used to estimate the group-level column noise before linearity, jump and ramp fitting. The sky was restored before completing detector calibration. Dark was omitted.
2. **Calibration.** WCS and flat-fielding, permanent background removal, local 5σ bad-pixel interpolation and time-domain cleaning. No absolute flux calibration was required.
3. **Extraction.** Trace-edge centroids, APPLESOSS profiles, 25-pixel ATOCA extraction and a box-extraction comparison.
4. **Contamination.** F277W identified a strong zeroth order at x≈790, approximately 2.04 µm. It affects about 15 columns and can produce approximately 750 ppm of dilution. They estimated the contaminating signal using the neighbouring columns. They also modelled a dispersed field source with a PHOENIX stellar spectrum.
5. **Light curves.** First five integrations removed. `juliet`, `batman`, `dynesty`, a detector-position trend and jitter, quadratic Stagger-based LD priors, and spectroscopic geometry tied to the adopted system parameters. Order 2 was restricted to the blue region.

Their prescription for the 1/f estimation is explicit:

> “The core region of the target trace, any bad pixels, and bright background contaminants should also be masked during this procedure.”

They found a trace-width event near integration 200. It mattered for narrower extraction apertures, but their 25-pixel aperture largely suppressed its flux effect.

Appendix A provides three additional reductions.

| Pipeline | Differences |
|---|---|
| nirHiss | Initial Eureka! calibration, 0.448 sky scaling, correction of the 2.04 µm F277W contaminant, 24-pixel box. |
| transitspectroscopy | JWST `rateints`, 0.466 background scaling, integration-level 1/f, 30-pixel aperture, `juliet` and theoretical square-root LD. |
| NAMELESS | Independent background and integration-level 1/f estimate, 30-pixel extraction, ExoTEP and linear systematics with free quadratic LD. |

The adopted reduction was the one that corrected both significant forms of field contamination. The comparison and simulations in Appendix C show very little transmission-depth difference from target-order decontamination under the conditions of this observation.

Taylor et al., [arXiv:2305.16887](https://arxiv.org/abs/2305.16887), §2, reused the observation for atmospheric analysis. It should not be counted as an additional independent detector reduction.

### Wang et al.

[arXiv:2511.16771v2](https://arxiv.org/abs/2511.16771v2), §§2.2, 3 and 7.1, Figures 5 and 15.

This analysis uses **FIREFLy** and compares with a revised supreme-SPOON reduction.

- JWST 1.14 processing.
- Background scaling on the two sides of the background step, using the high-y detector region.
- Temporal cleaning and residual column correction.
- Cross-correlation and cubic alignment.
- Field-contamination treatment based on the Radica analysis.
- Approximately 28- and 25-pixel extraction widths.
- Small edge-column exclusions, BIC-selected linear time trend for order 1 and an additional positional term for order 2.
- `batman`, `lmfit`, white-light MCMC and spectroscopic fitting with fixed 3D theoretical LD and geometry, using ten-pixel bins.

There is an internal ambiguity that I would resolve from the authors' code before reproducing their detector treatment. Section 2.2 describes group processing, while §7.1 says:

> “FIREFLy did not include grouplevel 1/f removal”

I would not cite this paper alone as an unambiguous precedent for either choice.

### Radica et al. (2026)

[arXiv:2604.05049](https://arxiv.org/abs/2604.05049), §§2.2 and 2.4, Appendix A.1 and Appendix B, Figures 2, 9 and 10.

This is the most important recent methodological paper for the SOSS decision.

**exoTEDRF reduction**

- Group-level stripe correction and separately scaled background regions.
- Time-domain outlier detection in place of ordinary ramp jump treatment.
- PCA-based removal of image changes associated with drift, thermal behaviour and tilt.
- 30-pixel box extraction.
- Previously established contamination correction.
- exoUPRF light curves with fixed joint geometry, linear baseline, jitter and quadratic Stagger LD Gaussian priors of width 0.2.
- Native, \(R=300\) and \(R=100\) products.

**NAMELESS comparison**

- Separate calibration through the flat.
- Second-derivative detection and cubic repair.
- Split background correction.
- Temporal 4σ cleaning.
- Integration-level per-column fitting of the residual structure.
- 36-pixel box extraction.
- Matched subsequent light-curve fitting.

They report:

> “significant differences between the exoTEDRF and NAMELESS NIRISS/SOSS spectra redwards of ∼1.7 µm”

They isolated the principal difference by moving the exoTEDRF 1/f correction from the group level to the integration level. The resulting spectrum moved toward NAMELESS.

Group-level processing produced less scatter and substantially less off-diagonal covariance. The authors favour it, although this experiment does not prove an absolute ground truth.

**This finding directly challenges the use of an unmodified Eureka! SOSS Stage 3 background correction as the sole stripe correction.**

Public spectra are available through [Zenodo 17065171](https://doi.org/10.5281/zenodo.17065171). I verified the \(R=100\), prior-LD, linear-slope exoTEDRF spectrum inside the locally held archive.

---

## 2.3 HAT-P-12b — 1281/3

Heinke et al., [arXiv:2604.01219](https://arxiv.org/abs/2604.01219), §§2, 3.1–3.2, 5.1, 7 and Appendix B.

This paper is exceptionally relevant because it deliberately changes individual reduction decisions.

| Stage | Adopted method |
|---|---|
| Detector | exoTEDRF 2.0, JWST 1.12.5, CRDS context 1290. Two-pass processing with group-level background and 1/f corrections. |
| Calibration | STScI commissioning background from programme 1541/5, scaled using x=350–549 and y=230–249. Group-level background removed and restored, followed by integration-level correction. |
| 1/f | Achromatic scaling of the median stellar image using a preliminary white-light curve. Applied at both group and integration level. |
| Extraction | Measured trace, PHOENIX-informed wavelength calibration and 35-pixel box extraction. |
| Contaminants | No F277W. Two potential zeroth orders examined visually and tested with Gaussian interpolation. |
| White light | First integration removed, orders 1 and 2 fitted jointly, 0.85–2.83 and 0.60–0.85 µm, flat baseline and jitter, free quadratic LD, `juliet` and 5,000 live points. |
| Spectroscopic | Approximately \(R=125\), complete detector pixels, fixed geometry, theoretical quadratic Stagger LD and 500 live points. |

Their comparison of the alternate stripe treatment explicitly considers:

> “Applying the 1/ f noise correction only in the second stage”

That change drives differences of order 100 ppm, reaching approximately 400 ppm in some regions. Limb-darkening decisions also generate differences of at least approximately 125 ppm.

This is a second independent reason to take the SOSS group-level correction seriously.

**Controls are public:** [Zenodo 19356398](https://doi.org/10.5281/zenodo.19356398) contains their configuration files, scripts, notebooks and reduction variants according to the paper. These are exoTEDRF configurations.

---

## 2.4 WASP-166b — 2062/4

Mayo et al. (2025), [arXiv:2501.00609](https://arxiv.org/abs/2501.00609), §§III.2.1–III.2.4.

This is the important **SUBSTRIP96, two-group** case.

| Stage | Method |
|---|---|
| Detector | Ahsoka Stages 1–3, JWST 1.11.4. Standard initial corrections and supreme-SPOON group treatment. Sky estimated using x=5–401, y=5–21. Both groups processed, trace and field masking, scaled column correction, background restored. |
| Jump | Automatically skipped because there are only two groups. |
| Calibration | Linearity, ramp, gain and flat corrections. Permanent sky scaling of 0.76582. |
| Bad pixels | NaN, negative and 5σ anomalous pixels replaced using scaled median information. |
| Field stars | F277W examination found no consequential contamination. |
| Trace | PASTASOSS, with an approximately ten-pixel subarray-dependent adjustment. |
| Extraction | nirHiss-style 30-pixel box, tests from 24–36 pixels, order 1 only, approximately 0.85–2.81 µm, 5σ cleaning. |
| Fitting | Eureka! 0.10 Stages 4–6, `batman`, linear trend, fitted noise multiplier, quadratic Stagger LD priors, white geometry subsequently fixed. |
| Sampling | White MCMC 500 walkers, 20,000 steps, 15,000 burn-in. Spectroscopic 200 walkers, 7,500 steps, 1,500 burn-in. |
| Binning | Published \(R=100\), constant-width and pixel-resolution alternatives. |

The authors state:

> “All data reduction control files to reproduce these results and the reduced data are available on Zenodo.”

See [Zenodo 14503926](https://doi.org/10.5281/zenodo.14503926) and [15122285](https://doi.org/10.5281/zenodo.15122285). I verified the release references but did not inspect every file inside those releases.

This is an excellent precedent for separating SOSS-specific detector processing from Eureka! light-curve fitting.

---

## 2.5 WASP-94Ab — 5924/4

Mukherjee et al., [arXiv:2505.10910v2](https://arxiv.org/abs/2505.10910v2), Supplementary §§1.1–1.4 and Figure S8.

Three independent pipelines were applied. The principal science was morning/evening limb differences, which requires a different transit model from the survey's ordinary spherical transmission spectrum.

### FIREFLy

- Detector-level scaled stellar/background correction and column medians, including a brightness mask around 12 ADU.
- Background restored before linearity.
- Static 7σ, Laplacian and rolling eleven-integration cleaning, with additional higher-threshold masking.
- Integration-level residual correction.
- 31-pixel extraction.
- First ten integrations removed.
- White-light coverage approximately 0.85–2.75 µm.
- `catwoman` and `batman`, linear trends, `emcee`, timing constrained with NIRSpec, \(R=50\) channels and LD tests.

### Fu pipeline

- Calibration through dark subtraction.
- Masked group-level column correction, jump and ramp fitting.
- Cross-correlation, approximately 30-pixel extraction and rolling temporal cleaning.
- Mean/difference limb fitting with `catwoman`, a linear trend and adjusted theoretical LD.

### Eureka!

This is a direct precedent for much of the installed SOSS implementation.

> “We modified the Eureka! pipeline (71) to account for the NIRISS/SOSS data.”

The authors explain that they retained the standard JWST 1.15.1 Stage 1 processing and omitted the specialised group-level correction.

> “we did not correct for 1/ 𝑓 noise or apply group-level background subtraction at this stage.”

Their Stage 2 skipped photometric calibration. Stage 3 used PASTASOSS with the header pupil position, two 4σ background-clipping iterations, masking of the other order, integer-pixel straightening, constant background fitting with a 22-pixel half-width, and standard and optimal spectral extraction with a 17-pixel half-width and median-frame profile.

The order 1 range was approximately 0.86–2.8 µm. They employed a quadratic white-light baseline, fitted LD and scatter, followed by approximately 59 \(R=50\) channels, fixed white geometry, MPS2 theoretical LD and linear spectral trends.

The ordinary spherical spectra were consistent between reductions. The inferred limb differences were more sensitive to timing and fitting choices, at approximately the 100 ppm level.

The nearby companion WASP-94B is approximately 229 detector pixels away in the observed orientation. It warrants explicit inspection of the background and trace wings.

**Public products:** [Zenodo 15085825](https://doi.org/10.5281/zenodo.15085825). I could verify released spectra and pipeline references, but did not establish a complete visit-specific Eureka! ECF/EPF set.

This example supports the feasibility of a Eureka! SOSS pilot. It does not establish that omitting the group correction is harmless for every SOSS observation.

---

## 2.6 TOI-1130b — 3385/4

Barat et al., [arXiv:2605.02036](https://arxiv.org/abs/2605.02036), §§3.1–3.2, Appendices A.2 and B.2, Figures 2 and B3.

This is the 24 August 2024 transit of planet **b**. Observation 3 is the separate planet-c observation.

- **Detector:** exoTEDRF, superbias and reference pixels, no dark, scaled background and group-level column medians, restoration of the background, ramp processing.
- **Saturation:** peak signal below approximately 60% of saturation.
- **Calibration:** flat, permanent background correction and bad-pixel repair.
- **Image processing:** removal of three principal components.
- **Extraction:** box extraction, with ATOCA tested and found to have little impact.

> “We use a box half-width of 17 pixels”

- **Contaminants:** no F277W observation.
- **Fitting:** custom `batman`/`emcee`, linear systematics, white-light orbital fitting and theoretical ExoTiC-LD spectral coefficients.
- **Event:** a kink near MJD 60546.56, potentially associated with a tilt or high-gain antenna movement. They compared restricting the time series with the adopted divide-white treatment.
- **Binning:** native extraction subsequently combined into 50-pixel channels. The released spectrum contains 40 order-1 and two order-2 points.

There is some ambiguity between the white-light parameter description and a figure caption concerning LD. I would use the explicit fitting description when benchmarking.

Eureka! was used for their NIRSpec analysis. The SOSS detector/extraction pipeline was exoTEDRF.

---

# 3. MIRI LRS reductions of the three targets

## 3.1 WASP-39b — 2783/1

Powell et al. (2024), [arXiv:2407.07965](https://arxiv.org/abs/2407.07965), Methods, **Data Reduction**, individual Eureka!, Tiberius and SPARTA subsections, main Figure 2 and Extended Data Figure 1.

This is the strongest same-target precedent for the proposed MIRI recipe.

| Setting | Eureka! | Tiberius | SPARTA |
|---|---|---|---|
| Initial processing | Eureka! 0.9, JWST 1.8.3, context 1045 | Standard JWST group scale, DQ, saturation, reset, linearity, dark, reference pixels, ramp, gain and WCS | Independent nonlinearity, dark and ramp processing |
| Group handling | Historical JWST defaults apart from specified changes | Individual first/last settings not explicitly given | Discard first five and last group |
| Jump | 7σ | Skipped | Independent read-difference estimator |
| Flat | Historical JWST defaults | Skipped | Applied |
| Photometric calibration | Skipped | DN/s analysis | Independent calibration |
| Gain | 3.1 e⁻/DN | DN/s processing | 3.1 e⁻/DN |
| Detector region | Columns 11–61, rows 140–393 | Rows approximately 171–394 | Template-based extraction |
| Background | Sigma-clipped mean, ≥11 pixels from source | Linear fit to two ten-pixel regions separated from trace by eight pixels | Mean of columns 10–24 and 47–61 |
| Extraction | Optimal, ±5 pixels, cleaned median profile | Eight-pixel box, oversampled Gaussian trace and polynomial fit | Optimal, eleven pixels, normalized template |
| Cleaning | DQ, 5σ temporal/spatial background, 4σ 20-point spectral clipping | 5σ median replacement | 5σ spectral and 4σ temporal rejection |
| Initial trim | 10 integrations, also tested 120 | 300 integrations, about 80 minutes | 112 integrations, about 30 minutes |
| Systematics | Linear time, exponential, spatial position and width | Quadratic white trend, divide-white and linear spectral trend | Linear time, exponential and x/y |
| Transit fit | `starry`, NUTS, two chains, white fitted LD and orbital parameters, spectral external geometry and Stagger priors | `batman`, `emcee`, theoretical LD priors of width 0.1, external geometry and uncertainty rescaling | `emcee`, broad fitted white LD, fixed spectral LD and geometry |
| Spectral bins | 28 × 0.25 µm, 5–12 µm | Approximately 0.25 µm, shorter red coverage | 0.25 µm, 5–12 µm |

The Eureka! background prescription is particularly useful:

> “subtracting the mean of pixels separated from the source by 11 or more pixels”

They report that testing an experimental brighter-fatter linearity correction changed the spectrum by less than 1σ at every wavelength.

The Tiberius prose description and the released table do not match perfectly on the red endpoint. The released spectrum has 26 points, with the last centre at 11.375 µm. That should govern a numerical comparison to the release.

**Controls are public according to the paper:** [Zenodo 10055845](https://doi.org/10.5281/zenodo.10055845), including Eureka! ECF and EPF material. I did not verify every value in that compressed release.

---

## 3.2 HAT-P-12b — 1281/1

Heinke et al., [arXiv:2604.01219](https://arxiv.org/abs/2604.01219), Table 2, Figure 2, §7 and Appendix B.

The two released reductions are:

| Pipeline | Published product |
|---|---|
| **CASCADe** | Adopted spectrum, 39 points, centres 4.7–12.3 µm, approximately 0.2 µm bins |
| **TEATRO** | Independent comparison spectrum, 36 points, centres approximately 4.693–11.880 µm |

This is a genuine gap in the published methodological record. The authors refer to:

> “Bouwman et al. (in prep.), which will present the MIRI LRS data reduction”

I did not find a completed paper giving a reproducible detector-to-light-curve recipe for these specific MIRI data. Appendix B contains some methodological information, including background clipping, but it does not establish every detector, aperture, ramp and fitting choice.

**I would not infer those choices from the WASP-107b CASCADe and TEATRO reductions.** They provide related pipeline precedents, not evidence of the settings used on HAT-P-12b.

I found no publication of a full Eureka! transmission-spectrum reduction of this visit. There is a separate public Eureka! timing reduction discussed below.

---

## 3.3 HD 209458b — 2667/51

Chubb & Grant et al., [arXiv:2606.00177](https://arxiv.org/abs/2606.00177), §§2, 3.3–4, Figures 1, 3–4 and Appendix A, Figure 11.

### Primary ExoTiC-MIRI reduction

- Standard linearity, dark, 15σ jump threshold, ramp, gain and flat.
- Background calculated from cross-dispersion regions corresponding to columns `[12:22]` and `[50:68]`.
- Trace near column 36.
- Nine-pixel box.
- Fixed orbital geometry because of partial transit coverage.
- \(P=3.52474859\) days, \(i=86.71^\circ\), \(a/R_*=8.78\), \(t_0=2460140.48408\) JD, circular orbit.
- Quadratic Kurucz LD.
- Approximately 0.25 µm binning beginning near 5.06 µm.
- MCMC with 16 walkers, 6,000 steps and half discarded.

They constructed four reductions by varying two meaningful choices.

| Leaf | Groups discarded | Integrations removed | Baseline |
|---|---|---:|---|
| L1 | Last | 2,000 | Linear + exponential |
| L2 | Last | 10,000 | Linear |
| **L3** | First and last | 2,000 | Linear + exponential |
| L4 | First and last | 10,000 | Linear |

They considered the alternatives through a Gaussian mixture treatment. **L3 is the principal single-spectrum result** used for comparison with their modelling.

### Independent Eureka! reduction

Appendix A states:

> “we found the best performance when masking the first and last groups”

The analysis used Eureka! with JWST 1.11.4, context 1149, default linearity, **no dark or flat**, 4σ jump, background outside a half-width of 12 pixels, and an eight-pixel box.

They preferred removing 10,000 integrations with a linear trend. They fixed theoretical quadratic ExoTiC-LD/Stagger coefficients.

They tested nine-pixel bins with wavelength origins shifted by 0, 3 and 6 detector pixels. The Eureka! spectra agreed within the expected uncertainties, with the choices most closely corresponding to L4.

**Public spectra:** [Zenodo 20089901](https://doi.org/10.5281/zenodo.20089901). The four-leaf transmission table is available. I found no verified complete Eureka! ECF/EPF release for this observation.

The paper demonstrates that a useful partial-transit spectrum can be extracted. It also demonstrates why the current survey fit cannot simply be applied unchanged.

---

## 3.4 Additional public Eureka! precedents on the same visits

The ExoEcho III timing survey, [arXiv:2610.19328](https://arxiv.org/abs/2610.19328), §§2.2–3, has a [public control-file repository](https://github.com/bluecloud135/TTV_JWST_paper).

I inspected the copies already held in the project.

For WASP-39b and HAT-P-12b MIRI, the controls provide an unusually useful independent matched pair.

| Setting | Public timing controls |
|---|---|
| First group | Retained |
| Last group | Masked |
| RSCD | Skipped |
| Dark and flat | Skipped |
| Jump | 8σ |
| Background half-width | 11 |
| Extraction half-width | 5 |
| Median profile | Threshold 5, smoothing window 7 |
| Optimal rejection | `p7thresh 10` |
| White wavelength region | 5–10.5 µm |
| Trim | First 50 integrations, additional final ten for HAT-P-12b |
| Clipping | 4σ, 20-point window |
| Model | Linear, exponential, position and width |

The repository also contains exoTEDRF SOSS inputs and Eureka! fitting controls for several of the specified SOSS visits.

These provide public engineering precedents. Their objective was transit timing, so I would not treat them as published transmission-spectrum validations.

---

# 4. What constitutes established SOSS practice?

## 4.1 Detector processing and 1/f noise

The most defensible sequence, based on Radica (2023), Heinke (2026) and Radica (2026), is:

1. Initialize DQ and saturation flags.
2. Apply superbias and reference-pixel correction.
3. Estimate the dispersed sky background.
4. Construct a representative out-of-transit image for each group.
5. Scale the stellar template according to the transit light curve.
6. Subtract the sky and scaled template for estimating residual column offsets.
7. Mask the trace cores, bad pixels, other orders and field contaminants.
8. Subtract the measured offsets from the original group images.
9. Restore the sky if it was removed from the calibration data.
10. Complete linearity and ramp fitting.
11. Apply the appropriate spectroscopic calibration.
12. Permanently subtract the sky and, where justified, repeat the residual integration-level stripe correction.

The relevant literature is [Radica 2023, §§2.2.1–2.2.3](https://arxiv.org/abs/2305.17001), [Heinke 2026, §3.1](https://arxiv.org/abs/2604.01219), and [Radica 2026, Appendix B](https://arxiv.org/abs/2604.05049).

**My recommendation is group-level correction as the standard**, with a subsequent residual check. An integration-level-only treatment should remain a deliberately tested alternative.

A simple median over arbitrary background pixels is particularly risky in SOSS because the source is extended, the dispersion orders intersect, and the background itself has structure.

## 4.2 The background step

The SOSS background includes structured dispersed zodiacal light. The marked discontinuity around detector x≈700–750 is associated with the optical geometry of the pickoff mirror.

The published calibration uses the STScI commissioning background image. Its amplitude is measured on the individual observation.

| Observation/reduction | Examples of measured scale |
|---|---:|
| WASP-39b nirHiss | 0.881 |
| WASP-39b transitspectroscopy | 0.909 |
| WASP-39b JExoRES | Approximately 0.88 |
| WASP-96b nirHiss | 0.448 |
| WASP-96b transitspectroscopy | 0.466 |
| WASP-96b JExoRES | Approximately 0.45 |
| WASP-166b Ahsoka | 0.76582 |

The scale is observation-dependent. A common algorithm that estimates it automatically satisfies the survey's uniformity requirement.

The modern improvement is to allow separate scaling on either side of the background step. The usable background rectangle must be defined according to subarray geometry. A SUBSTRIP256 coordinate range such as y=230–249 is plainly impossible on SUBSTRIP96.

## 4.3 Target-order overlap and ATOCA

Order 1 and order 2 partially overlap on the detector. Their wavelength ranges and spatial profiles differ.

ATOCA explicitly solves for the contributions of multiple orders. APPLESOSS supplies empirical spatial profiles.

The evidence from WASP-96b, TOI-1130b and the JExoRES comparisons indicates that ordinary box extraction can give effectively equivalent transmission depths over the commonly selected ranges.

There is a physical reason. If two stellar contributions \(F_1,F_2\) have transit depths \(d_1,d_2\), the observed depth is approximately

\[
d_{\rm measured}=
\frac{F_1d_1+F_2d_2}{F_1+F_2}.
\]

When the contaminating flux is small and the two contributions undergo nearly the same transit, the depth error can be small.

A stationary field star has \(d_2=0\). Its effect can be considerably larger.

**I would accept box extraction as the common SOSS extraction**, provided there is an ATOCA comparison during validation and a separate field-star correction.

Typical scientifically retained ranges are:

| Order | Common range | Recommendation |
|---|---|---|
| 1 | Approximately 0.85–2.8 µm | 0.85–2.8 µm for reduction and validation |
| 2 | Approximately 0.60–0.85 µm | 0.60–0.85 µm for SUBSTRIP256 validation |
| 3 | Generally unused | Mask where relevant |
| 1, SUBSTRIP96 | Approximately 0.85–2.8 µm | Retain order 1 only |

The survey's existing 1.02 µm retrieval limit means that **order 2 need not enter the atmospheric retrieval**. It remains useful for detecting systematic disagreements.

## 4.4 Zeroth-order and dispersed field-star contamination

These should be handled as distinct effects.

| Contamination | Detection | Treatment |
|---|---|---|
| Zeroth order | F277W image, direct inspection, Gaia field projection | Fit and subtract a contaminant template, or mask affected detector columns before binning |
| Dispersed field spectrum | Gaia projection, simulated dispersed trace, residual image after subtracting target orders | Model stellar spectrum and dilution, or mask affected wavelength regions |
| Target's other spectral order | PASTASOSS trace model, measured trace, spatial profiles | Order masking, range restriction or ATOCA |

F277W is valuable because it suppresses most of the ordinary dispersed stellar spectrum while preserving information about field zeroth orders. It cannot provide a complete assessment of every dispersed field spectrum.

The WASP-96b example at 2.04 µm and the JExoRES results near 2.5 µm are strong arguments for doing this systematically.

For visits without F277W, I would require the same Gaia-based field projection and residual-image inspection. F277W, where available, supplies additional observational constraints.

## 4.5 Saturation, few groups and bad pixels

- Preserve the standard saturation flags and inspect peak counts as a fraction of the applicable saturation reference.
- Two-group ramps do not permit the usual within-ramp jump discrimination. The installed JWST pathway skips that processing in these cases.
- Three-group ramps have a separate short-ramp rejection treatment. Changing the general `jump_rejection_threshold` alone need not change the relevant threshold.
- Use temporal and spatial bad-pixel diagnostics in addition to the DQ array.
- Correct established bad pixels with appropriate neighbouring or scaled-template information and propagate their masks and errors.
- Avoid interpreting all central trace anomalies as cosmic rays.

A recent development is particularly relevant to bright SOSS targets.

Schmidt et al., [arXiv:2607.06708v2](https://arxiv.org/abs/2607.06708v2), §3.3 and Figure 4, demonstrate charge migration in KELT-7b, especially around 1–1.5 µm. Their modified Eureka! reduction extracted individual read pairs before ramp fitting.

This is a problem that ordinary saturation flags and standard post-ramp optimal extraction do not necessarily solve.

## 4.6 Trace and wavelength calibration

PASTASOSS is a good modern starting point. It uses the pupil-wheel position, `PWCPOS`, to predict the trace and wavelength relation. The predicted trace should be checked against the measured image for every visit.

For SUBSTRIP96, the detector-row origin must be handled explicitly. Mayo et al.'s adjustment is evidence that a blind application of the SUBSTRIP256 trace is unsafe.

I would record:

- predicted versus measured trace residuals;
- trace location and width as a function of time;
- pupil-wheel position;
- observed versus predicted stellar spectral-feature alignment;
- time-dependent shifts;
- subarray-coordinate transformations.

## 4.7 Light curves and systematics

The field has used all of the following successfully:

- fixed theoretical and fitted theoretical-prior LD;
- Stagger, ATLAS, PHOENIX and MPS-based models;
- flat, linear and quadratic baselines;
- trace-position and width decorrelation;
- Matérn GPs;
- common-mode removal and divide-white;
- fitted jitter and multiplicative error scaling.

For this survey, the existing fixed quadratic 3D Stagger approach is defensible. Carter & May's binning experiment supports it directly.

There is no broadly established fixed number of initial SOSS integrations to discard. The same visits range from none, to one, five or ten integrations, to approximately 15 minutes.

I would retain the survey's general event diagnostic, fitted step treatment and model-selection procedure. Trace-width monitoring must be added externally where Eureka! does not produce a reliable width series.

---

# 5. What constitutes established MIRI LRS practice?

## 5.1 Detector groups, reset and jump rejection

The literature does not support one universal historical group rule.

| Analysis | Ramp handling | Jump |
|---|---|---|
| Powell, Eureka! | Historical JWST defaults | 7σ |
| Powell, SPARTA | First five and last omitted | Independent processing |
| Powell, Tiberius | Standard ramp processing | Skipped |
| Chubb, ExoTiC-MIRI | Last only or both endpoints | 15σ |
| Chubb, Eureka! | First and last omitted | 4σ |
| Dyrek, Eureka! | First four omitted | 5σ |
| Grant, WASP-17b | Endpoint treatment explored | 15σ |
| ExoEcho timing controls | First kept, last omitted | 8σ |

The reset correction, first-frame masking, last-frame masking and reset-switch-charge-decay correction are separate operations.

For the current survey I would start with first and last omitted, reset applied, RSCD skipped, and inspect the actual surviving group count and ramp residuals.

This is especially important for HD 209458b. With only seven groups, aggressive initial-group rejection removes a large fraction of the available information. A rule that drops five groups and the last cannot provide a useful conventional multi-group ramp there.

The installed JWST version also has first-group handling that differs from some older papers. The recorded DQ and ramp-fit output should establish what actually occurred.

## 5.2 390 Hz and 10 Hz noise

The [STScI MIRI LRS known-issues documentation](https://jwst-docs.stsci.edu/known-issues/miri-known-issues/miri-lrs-known-issues) identifies two periodic components:

- approximately 390.625 Hz electronic interference, prominent in the original slitless subarray;
- subtler 10 Hz heater interference.

STScI states:

> “While the 10 Hz heater noise affecting all MIRI data is subtle, 390 Hz noise is prominent in most MIRI subarray data”

The standard JWST EMI correction became available in JWST 1.13. Consequently several foundational LRS publications predate it.

Eureka! 1.4 has two distinct ways of dealing with this:

- the JWST `emicorr` step, controlled by `skip_emicorr`;
- its own `remove_390hz` processing associated with ramp fitting.

I would **test the standard JWST joint EMI correction against the historical uncorrected recipe**. I would not simultaneously apply both 390 Hz removal schemes.

Inspect the actual EMI reference and fitted frequencies. Enabling `emicorr` is insufficient evidence by itself that the 10 Hz component was successfully treated for a particular exposure.

## 5.3 Initial ramp and trimming

MIRI observations often show an initially decreasing exponential trend. Some observations exhibit qualitatively different behaviour at longer wavelengths.

Published trimming choices vary enormously.

| Target and reduction | Initial integrations removed |
|---|---:|
| WASP-39b Eureka! | 10, with alternative 120 |
| WASP-39b SPARTA | 112 |
| WASP-39b Tiberius | 300 |
| WASP-17b | 65 or 100 |
| WASP-107b Eureka! | 250 |
| WASP-43b phase curve | 779 |
| HD 209458b | 2,000 or 10,000 |

The integration duration and available baseline differ substantially. A common trim expressed in elapsed time is generally more transferable than an arbitrary number of integrations.

For continuity with Powell and the survey, I would start with the first ten integrations removed and compare a linear baseline with a linear-plus-exponential fit. I would require a second common elapsed-time trim as a validation experiment.

The model should allow a signed exponential amplitude. Some channels can have an increasing initial trend.

## 5.4 Background and extraction

In the **native MIRI detector orientation**, wavelength is approximately along detector rows and the cross-dispersion direction is along columns. Thus a wavelength-dependent background is estimated across the relevant columns independently for each detector row.

Eureka! rotates the array into its internal spectroscopy orientation. Its code and some descriptions consequently refer to this as a per-column background.

The common approaches are:

- constant sigma-clipped background outside ±11 or ±12 pixels;
- independent regions on either side of the trace;
- a linear cross-dispersion background fit;
- box apertures of approximately 8–11 pixels;
- optimal extraction with a comparable width.

The absolute sky and its spatial gradients become increasingly important toward 12 µm.

## 5.5 Gain and wavelength calibration

Powell explicitly states in its Eureka! subsection:

> “we assume a constant gain of 3.1 electrons/DN”

The historical CRDS value was 5.5 e⁻/DN. This discrepancy was important for estimating photon noise and constructing extraction variances.

The gain calibration subsequently changed, including a reference update around context 1130. The current survey uses context 1535.

**I would use the actual contemporary CRDS gain map, verify its values, and record the selected reference filename.** Reproducing Powell's 3.1 e⁻/DN should be a historical comparison branch.

A uniform gain factor largely cancels from normalized flux. It still affects the variance model, optimal weights, uncertainty estimates and evaluation of photon-limited performance.

The wavelength calibration also changed after the earliest MIRI papers. The [STScI MIRI LRS calibration status](https://jwst-docs.stsci.edu/jwst-calibration-status/miri-calibration-status/miri-lrs-calibration-status) documents updates in October 2022, December 2023 for slit operations, August 2024 for slitless operation, and subsequent calibration corrections in 2026.

For the survey:

- retain the wavelength solution associated with the specified context;
- save the actual reference filenames and resulting wavelength vector;
- compare with the old published wavelength grid;
- inspect offsets around sharp spectral features and band boundaries.

The known blue wavelength fold below approximately 4.5 µm, with slitless complications extending toward 5.2 µm, is a reason to adopt a conservative common blue limit of 5 µm. The first few bins still merit inspection.

## 5.6 Odd-even effects and spectral binning

Bell et al. (2024), [DOI:10.1038/s41550-024-02230-x](https://doi.org/10.1038/s41550-024-02230-x), Methods, **Spectral binning** and **Shadowed region effect**, [accessible full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11263128/).

They found different ramp amplitudes in odd and even rows. Combining pairs did not eliminate the excess dispersion.

> “combining pairs of rows still leads to appreciable underestimation of the scatter in the transmission spectrum.”

They also identified wavelength-correlated structure potentially associated with the approximately nine-row periodicity of the 390 Hz effect. They adopted 0.5 µm bins.

Stevenson et al. (2025), [arXiv:2508.05961](https://arxiv.org/abs/2508.05961), §2.1.1, Figures 2–3, performed an unusually useful experiment shifting the wavelength origin of pixel-based MIRI channels.

> “a simple odd/even pixel row offset is overly simplistic.”

For K2-18b they found much more stable results using six or eight detector rows per channel and adopted eight. They specifically caution against transferring the exact number to another target without testing.

These findings have a major implication here.

At \(R=100\),

\[
\Delta\lambda=\lambda/100,
\]

so the requested channels range from 0.05 µm at 5 µm to 0.10 µm at 10 µm. The blue channels can contain very few independent detector samples.

**The survey's \(R=100\) product should be generated, but its MIRI reliability should be demonstrated against coarser and shifted products.** A stable spectrum at 0.25 µm does not establish reliability at \(R=100\).

---

# 6. The WASP-39b decrease beyond 10 µm

## 6.1 What Powell et al. actually concluded

Powell et al., [arXiv:2407.07965](https://arxiv.org/abs/2407.07965), main text around Figure 2, Extended Data Figure 1 and Methods.

> “There is an abrupt decrease in the transit depth at λ = 10 µm.”

They observed the feature in all three reductions.

They considered the following explanations.

- The ordinary MIRI shadowed region begins around 10.6 µm, later than the observed onset.
- They did not see the sharp change in ramp sign, amplitude or timescale that identifies the shadowed-region effect.
- Examination of the detector background did not reveal a matching abrupt discontinuity.
- They used 0.25 µm bins to average over row-to-row structure and checked finer binning.
- A steep decline in cloud opacity would be physically difficult to reconcile with the size and abruptness of the change.
- Alternative molecular explanations were considered, including implausibly high abundances of species such as SiH and BeH.

They retained the full range and discussed the difficulty of interpreting it. The paper does not establish an instrumental origin.

An additional astrophysical hypothesis was investigated by Flagg et al., [arXiv:2406.02305](https://arxiv.org/abs/2406.02305), §§4–6, involving excess emission and possible circumstellar material. It is not an established explanation for the transmission feature.

A subsequent actual retrieval precedent for cutting the data is Grübel et al., [arXiv:2607.19579](https://arxiv.org/abs/2607.19579), Materials, **Data Preparation**:

> “excluding all values above 10 μm”

Thus a 10 µm limit already has a direct WASP-39b literature precedent.

## 6.2 Independent numerical check of the three reductions

I calculated inverse-variance weighted mean depths in fixed wavelength intervals from the locally archived published tables.

The central statistic is

\[
D_{10} =
\overline{d}_{10\le\lambda<11}
-
\overline{d}_{9\le\lambda<10}.
\]

Depths are in ppm. Errors here are propagated from the individual published uncertainties using a diagonal approximation. The reductions share the same photons, and the channels may have covariance. These values are descriptive comparisons, not independent detection significances.

| WASP-39b pipeline | 10–10.5 minus 9–10 µm | 10–11 minus 9–10 µm | 10–12 minus 9–10 µm |
|---|---:|---:|---:|
| **Eureka!** | −1,192 ± 331 | −1,105 ± 280 | −1,140 ± 255 |
| **SPARTA** | −1,029 ± 295 | −1,032 ± 246 | −1,001 ± 226 |
| **Tiberius** | −1,211 ± 419 | −1,117 ± 361 | −1,248 ± 342 |

Tiberius has shorter red coverage, as noted above.

The feature is already fully apparent between **10 and 10.5 µm**. This rules against explaining it solely through the conventional 10.6–11.8 µm shadowed region.

It is also difficult to attribute the feature to one pipeline's particular background estimator, ramp model or extraction algorithm. Those differ substantially between the three reductions.

A shared detector effect, a shared observation-dependent effect and an astrophysical contribution remain possible.

## 6.3 Other MIRI transmission spectra

I performed the same calculation using the other available published numerical tables.

| Planet | Pipeline | 10–11 minus 9–10 µm | 10–12 minus 9–10 µm |
|---|---|---:|---:|
| WASP-39b | Eureka! | **−1,105 ± 280** | **−1,140 ± 255** |
| WASP-39b | SPARTA | −1,032 ± 246 | −1,001 ± 226 |
| WASP-39b | Tiberius | −1,117 ± 361 | −1,248 ± 342 |
| HAT-P-12b | CASCADe | +107 ± 158 | +58 ± 147 |
| HAT-P-12b | TEATRO | +357 ± 253 | +526 ± 228 |
| HD 209458b | ExoTiC-MIRI L3 | −97 ± 70 | −90 ± 65 |
| WASP-17b | ExoTiC-MIRI | −328 ± 231 | −420 ± 213 |
| WASP-17b | Eureka! | −342 ± 207 | −394 ± 193 |
| WASP-107b | Eureka! | −235 ± 89 | −462 ± 82 |
| WASP-107b | CASCADe | −197 ± 71 | −344 ± 68 |
| WASP-107b | TEATRO | −312 ± 85 | −554 ± 79 |

The most instructive result is that HAT-P-12b and HD 209458b do not exhibit the WASP-39b-sized decrease.

The other three HD 209458b reduction leaves give approximately −109 to −82 ppm in the first comparison. The conclusion is stable across their reduction choices.

### WASP-107b

Dyrek et al. (2024), [arXiv:2311.12515](https://arxiv.org/abs/2311.12515), Extended Data Table 1 and Supplementary §§1.2, 1.5 and 3.3.

Eureka!, CASCADe and TEATRO all recover a decline at long wavelength. It is substantially more pronounced **in the 11–12 µm region** than immediately at 10 µm.

My corresponding 11–12 minus 9–10 µm comparisons are approximately −1,167, −1,079 and −1,617 ppm respectively.

This observation has consequential silicate structure, and the authors did not find the ordinary shadowed-region signature. They retained approximately 4.6–11.8 µm, with roughly 0.15 µm channels.

Their cross-pipeline comparison reports:

> “95% of the points within 2σ”

WASP-107b shows that pronounced long-wavelength decreases occur elsewhere. Its wavelength dependence differs from the abrupt WASP-39b transition.

### WASP-17b

Grant et al. (2023), [arXiv:2310.08637](https://arxiv.org/abs/2310.08637), §§2.2–2.4 and Figure 2.

They retained 5–12 µm and tested 0.125, 0.25 and 0.5 µm channels. They investigated brighter-fatter effects, particularly at shorter wavelengths.

Their comparison longward of 8 µm is described as:

> “consistent to better than one standard deviation”

The two published reductions show an approximately 300–400 ppm decline in my interval test. They do not reproduce the sharp WASP-39b-sized change.

### WASP-43b

Bell et al., [DOI:10.1038/s41550-024-02230-x](https://doi.org/10.1038/s41550-024-02230-x), Methods, **Shadowed region effect**.

The original phase-curve data display a long, unusual upward overshoot at approximately 10.6–11.8 µm, corresponding roughly to detector rows 156–220. Illumination history was proposed as a possible explanation.

Different reductions became discrepant in the affected region. Their adopted science interval was **5–10.5 µm**.

This is strong evidence for a real MIRI systematic in that region. The discarded region cannot be used to establish whether WASP-43b would show the particular WASP-39b depth change.

### GJ 1214b

Gao et al., [arXiv:2305.05697](https://arxiv.org/abs/2305.05697), §3.2.

They excluded the longer wavelengths:

> “due to uncertainties in the background subtraction”

Their adopted transmission analysis ends at 10 µm. It supplies a precedent for the proposed cutoff but cannot establish the absence of a drop beyond that point.

### Summary of adopted red limits

| Planet/paper | Adopted or released red limit |
|---|---:|
| WASP-39b, Powell | 12 µm, shorter for Tiberius |
| WASP-39b, Grübel retrieval | 10 µm |
| WASP-107b, Dyrek | Approximately 11.8–12 µm |
| WASP-17b, Grant | 12 µm |
| WASP-43b, Bell | 10.5 µm |
| GJ 1214b, Gao | 10 µm |
| HAT-P-12b, Heinke | Approximately 12.4 µm CASCADe, 11.9 µm TEATRO |
| HD 209458b, Chubb | Approximately 12 µm |

There is no universal published red boundary.

## 6.4 My proposed uniform rule

**Use only channels whose full wavelength support lies between 5.0 and 10.0 µm for the primary MIRI retrieval, for every planet.**

Extract and fit the full 5–12 µm spectrum for comparison, diagnostics and a secondary sensitivity analysis.

The reasons are:

1. There is an existing 10 µm precedent for WASP-39b and GJ 1214b.
2. The WASP-39b decrease begins before the shadowed region.
3. The proposed interval retains the major SO₂ bands around 7.7 and 8.5 µm.
4. Long-wavelength background, ramp and correlated-noise behaviour can be evaluated separately.
5. The decision can be applied identically to every MIRI target.

This would sacrifice potentially valuable silicate and other atmospheric information. It is a conservative science-selection proposal, with that cost acknowledged.

### What evidence would support extending the range?

I would preregister the following experiment for all three observations.

| Test | Required diagnostic |
|---|---|
| Background | Compare constant, linear and separated-side background estimators. Plot the inferred sky and residuals against detector row and time. |
| Extraction | Compare ±4, ±5 and ±6 pixel optimal extractions and a comparable box extraction. |
| Ramp | Compare the common initial trim, an elapsed-time trim, and the fitted exponential alternatives. |
| Groups | Compare first-plus-last masking with last-only masking, wherever both are viable. |
| EMI | Compare standard joint EMI correction with the historical uncorrected branch. |
| Odd/even | Fit odd and even detector rows separately, including their fitted ramp amplitudes. |
| Binning | Shift the first detector row of the bins and compare \(R=100\), 0.25 µm and adequately sampled even-row channels. |
| Shadow | Plot fitted amplitude, sign and timescale against wavelength. Search explicitly for an onset between 10.6 and 11.8 µm. |
| Injection | Inject smooth and stepped transmission spectra at detector level before stripe/ramp processing, maintaining real detector noise and background. |
| Comparison | Measure the same 9–10, 10–10.5, 10–11 and 11–12 µm contrasts in each independent reduction. |

I would require recovery of the injected spectra without a manufactured step and satisfactory agreement with published spectra after a single overall depth offset. I would also require that the red channels remain stable under these analysis changes and that their residual noise is adequately described by the quoted uncertainties.

A poor atmospheric-model fit alone is insufficient justification for rejecting a wavelength region.

---

# 7. Audit of the installed Eureka! 1.4 implementation

I inspected the actual source under the supplied virtual environment and the ECF templates in `/home/imalsky/tmp/eureka_src/Eureka-1.4/demos/JWST/`.

## 7.1 SOSS implementation

The principal files are `S3_data_reduction/niriss.py`, `s3_meta.py`, `s3_reduce.py`, `background.py`, `optspex.py`, and the Stage 1 group-level routines.

| Functionality | What Eureka! 1.4 does | Consequence |
|---|---|---|
| Orders | Replicates science, error, variance and DQ arrays across the requested order dimension. | Enables separate order extraction. Replication itself performs no decontamination. |
| Trace | PASTASOSS with pupil position, subarray offset and additional x-offset handling. | Good starting point, requires measured trace validation. |
| Other-order masking | `mask_other_orders()` masks selected regions using predicted trace positions and aperture dimensions. | Incomplete substitute for joint spatial modelling. |
| Curvature | Integer-pixel column shifts using the predicted trace. | Avoids interpolating science data, leaves fractional trace-position effects. |
| Order 2 | Restricts its internally usable wavelength region to about 0.60–1.05 µm. | Apply a more conservative science selection at Stage 4. |
| Background | Polynomial fitting to pixels outside each trace's background half-width. | Provides residual background subtraction. |
| STScI sky | No dedicated two-dimensional SOSS commissioning-background scaling procedure. | Must be supplied upstream or implemented separately. |
| F277W | Source contains an outstanding zeroth-order masking TODO. | No automatic visit-specific F277W correction. |
| Dispersed contaminants | No Gaia projection or field-spectrum modelling. | External procedure required. |
| ATOCA | No joint ATOCA inversion in this path. | Box/optimal extraction with masking only. |
| 1/f | Generic Stage 1 group background option, followed by Stage 3 local background. | Does not reproduce the published SOSS scaled-template procedure. |
| Bad pixels | Shared DQ and outlier machinery, median profile cleaning. | Does not reproduce every time-domain interpolation strategy of exoTEDRF. |

### Two implementation details that need attention

**1. The trace-offset setting is defective.**

In `s3_meta.py` around line 305, the legacy `trace_offset` attribute is created unconditionally before the compatibility check. Consequently, the subsequent `hasattr` check succeeds even when the user supplied only `trace_yoffset`.

The result can overwrite a valid `trace_yoffset` with `None`.

`niriss.py` then falls back to approximately −12 pixels on SUBSTRIP96 when no offset survives.

For the pilot, set both `trace_offset` and `trace_yoffset` to the same measured correction, and check the resulting trace explicitly. A later driver repair would be preferable.

**2. `bg_method median` does not imply median background subtraction.**

The installed `background.py` uses `bg_method` in the outlier-rejection scale calculation. A zero-degree polynomial fit to the retained pixels is still a constant least-squares fit, which is a mean.

This matters when translating a published statement such as “column median” into an ECF. Selecting `bg_method median` does not implement the complete published median estimator.

There is also a small asymmetry in the way the upper boundary is constructed and then advanced during background selection. Detector-level plots should verify the actual excluded rows.

### Stage 1 SOSS group-level background

The generic NIRx template enables `grouplevel_bg` and `masktrace`. Its masking procedure is designed around a much simpler trace geometry and contains the NIRSpec-like `ignore_low 600` setting.

Its group logic does not construct the published SOSS out-of-transit stellar model, scale the two-dimensional zodiacal background, track both trace cores and field contaminants, and restore the sky in the required sequence.

**I would disable the generic NIRx group background for a pure Eureka! SOSS pilot.** That follows the successful WASP-94Ab precedent more faithfully than repurposing the NIRSpec group-background algorithm.

For a production exoTEDRF front end, the specialised group correction would already have been performed there.

## 7.2 Published SOSS examples using Eureka!

| Planet | Use of Eureka! | Published comparison |
|---|---|---|
| WASP-39b, Feinstein | Early calibration for nirHiss | Broad agreement with independent reductions |
| WASP-39b, Carter & May | Spectroscopic fitting of supreme-SPOON output | Fixed-LD binning tests at tens of ppm |
| WASP-96b, Radica 2023 | Early calibration via nirHiss alternative | Broad agreement with other pipelines |
| WASP-166b, Mayo | Stages 4–6 following Ahsoka/nirHiss | Multiple binning products |
| WASP-94Ab, Mukherjee | Modified end-to-end SOSS reduction | Spherical spectrum consistent with FIREFLy and Fu |
| WASP-17b, Louie | Eureka! fitting alongside SOSS-specific upstream processing | Generally within 1σ, local disagreements |
| K2-18b, Stevenson | Direct Eureka! 1.2 SOSS extraction and fitting | Relative spectral agreement, approximately 50 ppm overall offset |
| KELT-7b, Schmidt | Modified Eureka! read-pair extraction | Most points consistent within 1σ following offset |

Additional primary references:

- Louie et al., [arXiv:2412.03675](https://arxiv.org/abs/2412.03675), §§3.1, 3.4 and 3.7, Figure 8.
- Stevenson et al., [arXiv:2508.05961](https://arxiv.org/abs/2508.05961), §2.3 and Figure 4. They report that the relative SOSS spectrum matches the earlier analysis, with a 50 ppm absolute difference.
- Schmidt et al., [arXiv:2607.06708v2](https://arxiv.org/abs/2607.06708v2), §3.3 and Figure 4. Their [Zenodo 20419021](https://doi.org/10.5281/zenodo.20419021) release includes Eureka! controls.

These examples establish that **published-quality SOSS transmission spectra can be produced using Eureka!** They do not demonstrate that the untouched 1.4 template is sufficient for every target in this survey.

## 7.3 MIRI implementation

The installed `miri.py` reads the slitless observations and, for the normal `DISPAXIS=2` data, transforms them into Eureka!'s internal orientation. It uses the wavelength array when available and can obtain coordinates from the WCS.

Background and aperture extraction then share much of the NIRCam spectroscopy machinery.

Important consequences:

- Confirm whether the selected `xwindow` and `ywindow` refer to native or internally transformed coordinates at each step.
- Check that the retained detector region actually covers the required wavelengths.
- Record the spatial centroid and width series.
- Do not apply a second, accidental transpose to the gain or background map.

There is no equivalent SOSS-specific missing foreground model in the ordinary MIRI path. The principal MIRI issues are detector correction, time dependence, sampling and the background.

## 7.4 Do the two existing Eureka! repairs apply?

**Yes.**

| Repair | NIRISS | MIRI | Reason |
|---|---|---|---|
| Gain-reference cut in `bright2flux.dn2electrons()` | Yes | Yes | Shared DN/s-to-electron conversion, including the erroneous one-pixel offset |
| Median-frame `sigma_clip` in `optspex.get_clean()` | Yes | Yes | Shared construction of cleaned median spatial profiles |

For the gain repair, the shipped code around lines 97–100 computes the starting offsets as the difference between the science and reference subarray origins **plus one**. Python indexing requires the difference without that extra one.

MIRI subsequently transposes and reverses the gain map. The correct native-coordinate cut must occur before that transformation.

For the median repair, NIRISS calls the optimal extraction machinery for each order. MIRI reaches it through the shared spectroscopy path. With `fittype meddata` and a smoothing window above one, the defective clipping call is relevant.

Two qualifications matter.

1. A supplied scalar or separate gain treatment can bypass the map cut. The shipped scalar path also deserves testing because the code constructs a two-dimensional `DataArray` from the supplied gain.
2. The median-frame repair cleans the profile used for optimal extraction. It does not replace a complete bad-pixel correction of every science integration.

I would retain both existing driver repairs and add synthetic tests for SUBSTRIP256, SUBSTRIP96 and the rotated MIRI orientation. I have not measured the depths changed by either repair for these modes.

---

# 8. Proposed reduction recipes

## Classification and sources

The following tables specify the science-affecting ECF/EPF parameters. Ordinary paths, plotting, filenames, CPU counts and memory controls can follow the existing driver.

The classifications are deliberately strict.

- **PUBLISHED** — the cited paper explicitly states the method or value.
- **DEFAULT** — the inspected Eureka! template or installed metadata supplies the value, with no identified conflicting requirement for the selected branch.
- **NO-PRECEDENT** — the exact proposed choice is a survey decision, an implementation translation, or is documented only in control files. A closely related method may have literature support.

The source abbreviations below refer to the verified papers and sections already discussed.

| ID | Source and applicable wording |
|---|---|
| M94 | [Mukherjee, Supplementary §1, Eureka! subsection](https://arxiv.org/abs/2505.10910v2). Specifies the “background half-width of 22 pixels” and corresponding 17-pixel spectral half-width. |
| R23 | [Radica 2023, §§2.2–3 and Appendices A–C](https://arxiv.org/abs/2305.17001). Masked group-level correction, background and order comparisons. |
| R26 | [Radica 2026, §2.2 and Appendix B](https://arxiv.org/abs/2604.05049). Group-versus-integration correction experiment. |
| H12 | [Heinke, §§3.1–3.2 and 5.1](https://arxiv.org/abs/2604.01219). Two-stage correction and 35-pixel extraction. |
| M166 | [Mayo, §§III.2.1–4](https://arxiv.org/abs/2501.00609). SUBSTRIP96 and Eureka! fitting. |
| CM | [Carter & May, Methods, Spectrophotometric Light Curve Fitting](https://arxiv.org/abs/2407.13893). Fixed-geometry, fixed-LD \(R=100\) spectral analysis. |
| P39 | [Powell, Methods, Eureka! subsection](https://arxiv.org/abs/2407.07965). Detector threshold, aperture, background, 10-integration trim and exponential model. |
| C209 | [Chubb, Appendix A](https://arxiv.org/abs/2606.00177). First/last group treatment, no dark or flat, fixed Stagger LD. |
| BOWIE | [Claringbold et al., arXiv:2601.13104, §§3.1.1–3.1.2](https://arxiv.org/abs/2601.13104). “using 50 walkers and 3000 steps (of which 1000 were discarded as burn-in steps)” for the white fit. |
| GJ | [Gao, §3.2](https://arxiv.org/abs/2305.05697). MIRI background-motivated 10 µm limit. |
| G39 | [Grübel, Materials, Data Preparation](https://arxiv.org/abs/2607.19579). Direct WASP-39b 10 µm selection. |

The template defaults below refer to the installed 1.4 demos, not a current online development branch.

## 8.1 NIRISS SOSS — pure Eureka! pilot

This is the closest defensible **ECF-only starting point**, based mainly on Mukherjee. It should be compared against the recommended specialised front end in §8.2.

| Stage | Setting | Proposed value | Source | Class |
|---|---|---|---|---|
| S1 | `suffix` | `uncal` | NIRx template | DEFAULT |
| S1 | `skip_saturation`, `skip_superbias`, `skip_refpix`, `skip_linearity` | `False` | Standard detector calibration, M94, R23 | PUBLISHED |
| S1 | `skip_dark_current` | `False` | M94 standard JWST branch | PUBLISHED |
| S1 | `skip_jump` | `False`, allow automatic short-ramp handling | M94, M166 | PUBLISHED |
| S1 | `jump_rejection_threshold` | `4.0` | NIRx template | DEFAULT |
| S1 | `skip_ramp_fitting`, `skip_gain_scale` | `False` | M94, M166 | PUBLISHED |
| S1 | `skip_clean_flicker_noise` | `True` | Installed S1 metadata | DEFAULT |
| S1 | `custom_linearity`, `custom_mask`, `custom_bias` | `False` | NIRx template | DEFAULT |
| S1 | `bias_correction` | `None` | NIRx template | DEFAULT |
| S1 | `update_sat_flags`, `expand_prev_group` | `False` | NIRx template | DEFAULT |
| S1 | `grouplevel_bg` | `False` | M94 omitted this correction | PUBLISHED |
| S1 | `masktrace` | `False` | Inactive with group background disabled | NO-PRECEDENT |
| S1 | `refpix_corr` | `False` | NIRx template, retain standard JWST reference pixels | DEFAULT |
| S2 | `suffix` | `rateints` | SOSS template | DEFAULT |
| S2 | `skip_flat_field` | `False` | R23, H12 | PUBLISHED |
| S2 | `skip_photom` | `True` | M94 | PUBLISHED |
| S2 | `skip_extract_1d` | `True` | SOSS template | DEFAULT |
| S3 | `suffix`, `calibrated_spectra` | `calints`, `False` | SOSS template | DEFAULT |
| S3 | `xwindow` | `[6,2043]` | SOSS template | DEFAULT |
| S3 | `ywindow` | `[1,250]` on SUBSTRIP256 | SOSS template | DEFAULT |
| S3 | `ywindow` | `[0,96]` on SUBSTRIP96, verify actual array size | Subarray geometry | NO-PRECEDENT |
| S3 | `orders`, `all_orders` | `[1,2]`, `[1,2]` for SUBSTRIP256 | SOSS template | DEFAULT |
| S3 | `orders` | `[1]` for SUBSTRIP96 | M166, order 1 only | PUBLISHED |
| S3 | `all_orders` | Retain `[1,2]` initially, verify masked order and dimensions on SUBSTRIP96 | Installed source compatibility | NO-PRECEDENT |
| S3 | `trace_yoffset`, `trace_offset` | Both set to the same measured correction, `None` where validated | M166 motivates correction, installed legacy-key defect | NO-PRECEDENT |
| S3 | `src_ypos` | `[35,90]` for SUBSTRIP256 | SOSS template | DEFAULT |
| S3 | `src_ypos` | `[35]` for SUBSTRIP96, verify recentered aperture | Template adaptation | NO-PRECEDENT |
| S3 | `curvature` | `correct` | M94 integer-pixel straightening | PUBLISHED |
| S3 | `dqmask` | `True` | Standard DQ treatment | DEFAULT |
| S3 | `expand`, `ff_outlier` | `1`, `False` | SOSS template | DEFAULT |
| S3 | `bg_thresh` | `[4,4]` | M94 two 4σ passes | PUBLISHED |
| S3 | `bg_hw`, `bg_deg` | `22`, `0` | M94 | PUBLISHED |
| S3 | `bg_method`, `p3thresh` | `median`, `5` | SOSS template | DEFAULT |
| S3 | `spec_hw` | `17` | M94, Barat §3.1 | PUBLISHED |
| S3 | `fittype` | `meddata` | M94 median spatial profile | PUBLISHED |
| S3 | `median_thresh`, `window_len` | `10`, `7` | SOSS template | DEFAULT |
| S3 | `prof_deg`, `p5thresh` | `3`, `10` | SOSS template, profile-dependent | DEFAULT |
| S3 | `p7thresh` | `60` | Survey and BOWIE control files | NO-PRECEDENT |
| S3 | `gain`, `gainfile` | `None`, `None`, repaired CRDS map path | Installed gain retrieval path | DEFAULT |
| S3 | `indep_batches`, `save_output` | `False`, `True` | SOSS template | DEFAULT |
| S4 | `s4_order` | Separate runs with `1` and `2` where available | Stevenson §2.3, CM | PUBLISHED |
| S4 | `wave_min`, `wave_max` | Order 1, `0.85`, `2.8` | R23, Feinstein | PUBLISHED |
| S4 | `wave_min`, `wave_max` | Order 2, `0.60`, `0.85` | H12 | PUBLISHED |
| S4 | `wave_input` | Survey \(R=100\) edges or dedicated published comparison edges | CM | PUBLISHED |
| S4 | `recordDrift`, `correctDrift` | `True`, `False` where supported | Carter public controls | NO-PRECEDENT |
| S4 | `clip_unbinned`, `clip_binned` | `False`, `True` | S4 template and Carter controls | DEFAULT |
| S4 | `sigma`, `box_width` | `5`, `10` | Carter \(R=100\) ECF | NO-PRECEDENT |
| S4 | `maxiters`, `boundary`, `fill_value` | `5`, `fill`, `mask` | S4 template | DEFAULT |
| S4 | `mad_sigma`, `mad_box_width` | `15`, `20` | Existing survey implementation | NO-PRECEDENT |
| S4 | Field masks | Externally determined before wavelength binning | R23 and CM principles | NO-PRECEDENT |
| S5 | `manual_clip` | No universal initial trim, confirmed events masked | Existing survey convention | NO-PRECEDENT |
| S5–6 | Fit and reporting | Shared table in §8.4 | CM, BOWIE and survey | See below |

Two warnings about this table:

- It deliberately reproduces the uncomplicated Eureka! SOSS branch. It does not include the specialised 1/f correction that I consider preferable for production.
- The SUBSTRIP96 order-dimension and recentering choices require a real data test. They are not established by reading the source alone.

## 8.2 NIRISS SOSS — recommended production front end

I would select **exoTEDRF → Eureka! Stage 4–5** as the production architecture if the full Eureka! pilot shows the expected sensitivity to stripe processing.

Use the same front end for all six observations.

| Stage | Setting or operation | Proposed value | Source | Class |
|---|---|---|---|---|
| Detector | exoTEDRF standard initial corrections | DQ, saturation, superbias, reference pixels | R23, H12, R26 | PUBLISHED |
| Detector | Dark | Omit for this branch | R23 and Barat | PUBLISHED |
| Detector | Background | STScI SOSS commissioning image | R23, H12 | PUBLISHED |
| Detector | Background scaling | Observation-derived scale with separate sides of the discontinuity | R26 and Wang §2.2 | PUBLISHED |
| Detector | Stripe correction | Group-level scaled source template and masked residual column medians | R23, H12, R26 | PUBLISHED |
| Detector | Ramp outliers | Use time-domain outlier processing in place of ordinary jump discrimination where supported | R26 | PUBLISHED |
| Calibration | Integration corrections | Permanent sky and residual integration-level 1/f | H12 | PUBLISHED |
| Calibration | Bad pixels | Spatial-temporal detection and local/template interpolation | R23, H12 | PUBLISHED |
| Calibration | Field sources | Gaia projection, F277W where available, dispersed-contaminant residual inspection | Holmberg §§4–6, R23 | PUBLISHED |
| Extraction | Aperture | 35-pixel full-width box | H12 | PUBLISHED |
| Extraction | Target overlap | Validate against ATOCA, adopt box where consistent | R23, Barat §3.1 | PUBLISHED |
| Extraction | Trace and wavelength | Measured trace plus PASTASOSS and subarray validation | M166 | PUBLISHED |
| Interface | Eureka! Stage 4 input | Convert extracted flux, errors, masks, wavelength and timing into the expected spectral dataset | Survey integration work | NO-PRECEDENT |
| Fitting | Stages 4–5 | Same survey configuration as the pure Eureka! branch | M166, CM | PUBLISHED in principle |

There is no honest Eureka! ECF key for the exoTEDRF group/template correction. This needs an actual interface, with validation of units, timing, masks and error arrays.

An important detail is that the existing Eureka! Stage 4 generally consumes `optspec`, `opterr` and `optmask`. A box-extraction product must be mapped explicitly and consistently into the input interface. Selecting a Stage 3 aperture does not by itself make Stage 4 use the desired standard extraction.

## 8.3 MIRI LRS — proposed Eureka! recipe

This is based primarily on Powell, with the modern calibration choices and Chubb's short-ramp evidence made explicit.

| Stage | Setting | Proposed value | Source | Class |
|---|---|---|---|---|
| S1 | `suffix` | `uncal` | MIRI template | DEFAULT |
| S1 | `skip_saturation` | `False` | P39 | PUBLISHED |
| S1 | `skip_firstframe`, `skip_lastframe` | `False`, `False` | C209 preferred both groups masked | PUBLISHED |
| S1 | `skip_reset` | `False` | P39 Tiberius reset correction | PUBLISHED |
| S1 | `skip_rscd` | `True` | MIRI template | DEFAULT |
| S1 | `skip_refpix`, `skip_linearity` | `False`, `False` | P39 | PUBLISHED |
| S1 | `custom_linearity` | `False` | P39 retained ordinary linearity | PUBLISHED |
| S1 | `skip_dark_current` | `True` | C209 Eureka!, public timing controls | PUBLISHED |
| S1 | `skip_jump` | `False` | P39 Eureka! | PUBLISHED |
| S1 | `jump_rejection_threshold` | `7.0` | P39 Eureka! | PUBLISHED |
| S1 | `skip_ramp_fitting`, `skip_gain_scale` | `False`, `False` | Standard P39 processing | PUBLISHED |
| S1 | `skip_emicorr` | `True` for historical-reference pilot | MIRI template | DEFAULT |
| S1 | `remove_390hz` | `False` | MIRI template | DEFAULT |
| S1 | `skip_emicorr`, `emicorr_algorithm` | Validation branch `False`, `joint` | STScI modern calibration, installed JWST | NO-PRECEDENT |
| S1 | `grouplevel_bg` | `False` | MIRI template | DEFAULT |
| S1 | `update_sat_flags`, `expand_prev_group` | `False`, `False` | MIRI template | DEFAULT |
| S2 | `suffix` | `rateints` | MIRI template | DEFAULT |
| S2 | `skip_flat_field` | `True` | C209 Eureka!, P39 Tiberius | PUBLISHED |
| S2 | `skip_photom` | `True` | P39 Eureka! | PUBLISHED |
| S2 | `skip_extract_1d` | `True` | MIRI template | DEFAULT |
| S3 | `suffix`, `calibrated_spectra` | `calints`, `False` | MIRI template | DEFAULT |
| S3 | `xwindow` | `[11,61]` | P39 Eureka! | PUBLISHED |
| S3 | `ywindow` | `[140,393]`, verify resulting wavelengths and exclusive endpoint | P39 Eureka! | PUBLISHED |
| S3 | `src_pos_type` | `gaussian` | P39 centroid procedure | PUBLISHED |
| S3 | `record_ypos` | `True` | MIRI template | DEFAULT |
| S3 | `dqmask` | `True` | P39 DQ removal | PUBLISHED |
| S3 | `expand`, `ff_outlier` | `1`, `False` | MIRI template | DEFAULT |
| S3 | `bg_thresh` | `[5,5]` | P39 temporal rejection | PUBLISHED |
| S3 | `bg_hw`, `bg_deg` | `11`, `0` | P39 | PUBLISHED |
| S3 | `bg_method`, `p3thresh` | `mean`, `5` | P39 plus MIRI template estimator | PUBLISHED |
| S3 | `spec_hw` | `5` | P39 ±5 optimal extraction | PUBLISHED |
| S3 | `fittype` | `meddata` | P39 cleaned median profile | PUBLISHED |
| S3 | `median_thresh`, `window_len` | `5`, `7` | MIRI template | DEFAULT |
| S3 | `prof_deg`, `p5thresh` | `3`, `10` | MIRI template | DEFAULT |
| S3 | `p7thresh` | `60` | Existing survey requirement | NO-PRECEDENT |
| S3 | `gain`, `gainfile` | `None`, `None`, use repaired current CRDS map | Contemporary calibration decision | NO-PRECEDENT |
| S3 | `curvature` | `None` | Installed MIRI default | DEFAULT |
| S3 | `indep_batches`, `save_output` | `False`, `True` | MIRI template | DEFAULT |
| S4 | `s4_order` | `None` | Single-order LRS | DEFAULT |
| S4 | `wave_min`, `wave_max` | `5.0`, `12.0` for full extraction | P39 | PUBLISHED |
| S4 | `wave_input` | Explicit \(R=100\), capped at native resolving power | Survey resolution rule | NO-PRECEDENT |
| S4 | Primary science selection | Full bin edges within 5–10 µm | G39, GJ support 10 µm, exact edge rule ours | NO-PRECEDENT |
| S4 | `clip_unbinned`, `clip_binned` | `False`, `True` | Template and P39 binned treatment | DEFAULT |
| S4 | `sigma`, `box_width` | `4`, `20` | P39 | PUBLISHED |
| S4 | `maxiters`, `boundary`, `fill_value` | `5`, `fill`, `mask` | S4 template | DEFAULT |
| S4 | `mad_sigma`, `mad_box_width` | `15`, `20` | Existing survey implementation | NO-PRECEDENT |
| S4 | `recordDrift`, `correctDrift` | `False`, `False`, retain Stage 3 spatial diagnostics | S4 template | DEFAULT |
| S5 | `manual_clip` | Remove initial ten integrations, verify index convention | P39 | PUBLISHED |
| S5 | White baseline candidates | `[batman_tr,polynomial]` and `[batman_tr,polynomial,expramp]` | P39, C209 | PUBLISHED |
| S5 | Select exponential | White-light \(\Delta{\rm BIC}>10\), then common functional form for channels | Survey policy | NO-PRECEDENT |
| S5 | Position/width | Record residual correlation, test `ypos`, `ywidth` branch uniformly | P39 uses these terms | PUBLISHED for alternative model |
| S5–6 | Other fit and output settings | Shared below | Survey and BOWIE | See below |

For the primary recipe I would retain the survey's linear-versus-exponential selection. If position and width are clearly required across the MIRI pilot reductions, adopt their inclusion through one pre-established model-selection rule for the entire mode.

The historical-reference EMI branch is intentionally conservative for initial comparison. I would decide the production EMI setting from the detector and injection tests before processing the remaining visits.

## 8.4 Shared SOSS and MIRI light-curve fitting

The following settings are intended to preserve the G395 survey methodology.

| Stage | Setting | Value | Source | Class |
|---|---|---|---|---|
| S4 | `compute_white` | `True` | S4 template | DEFAULT |
| S4 | `compute_ld` | `exotic-ld` | CM, C209, BOWIE | PUBLISHED |
| S4 | `exotic_ld_grid` | `stagger` | BOWIE, C209 | PUBLISHED |
| S4 | `teff`, `logg`, `metallicity` | Survey stellar values for each host | Consistent theoretical LD calculation | PUBLISHED in principle |
| S4 | `minmu` | `0.2` | S4 template | DEFAULT |
| S4 | `wave_input` | Explicit bin boundaries, retain at least half-covered channels | Survey coverage rule | NO-PRECEDENT |
| S5 | `fit_method` | `[emcee]` | M166, BOWIE | PUBLISHED |
| S5 | `run_myfuncs` | `[batman_tr,polynomial]`, add `expramp` where selected | CM, BOWIE, P39 | PUBLISHED |
| S5 | `use_generate_ld` | `exotic-ld` | BOWIE | PUBLISHED |
| EPF | `limb_dark` | `quadratic` | CM, C209 | PUBLISHED |
| EPF | `u1`, `u2` | `fixed` to the corresponding theoretical coefficients | CM, BOWIE | PUBLISHED |
| EPF | `per` | `fixed` at adopted catalogue period | Standard transit analysis | PUBLISHED |
| EPF | `ecc`, `w` | `0 fixed`, `90 fixed` | H12, survey circular assumption | PUBLISHED |
| EPF | `t0`, `a`, `inc` | Free white, fixed to white medians for spectral curves | M166, BOWIE | PUBLISHED |
| EPF | `rp` | Free for each curve | BOWIE, CM | PUBLISHED |
| EPF | `c0`, `c1` | Free normalization and linear time coefficient | CM, BOWIE | PUBLISHED |
| EPF | `scatter_mult` | Free positive multiplicative error per curve | P39, M166 | PUBLISHED |
| S5 | `lsq_first` | `True` | S5 template | DEFAULT |
| S5 | `lsq_tol` | `1e-6` | Existing driver | NO-PRECEDENT |
| S5 | `run_nwalkers`, `run_nsteps`, `run_nburn` | `50`, `3000`, `1000` for white | BOWIE | PUBLISHED |
| S5 | Same sampler length for spectral channels | `50`, `3000`, `1000` | Existing driver transfer | NO-PRECEDENT |
| EPF | `time_offset` | Local BMJD_TDB reference used by driver | Survey convention | NO-PRECEDENT |
| EPF | `t0` prior | Uniform over observation less \(T_{14}/4\) at each end, complete visits only | Existing G395 driver | NO-PRECEDENT |
| EPF | `a` prior | Uniform 0.6–1.4 times adopted \(a/R_*\) | Existing driver | NO-PRECEDENT |
| EPF | `inc` prior | Uniform 75–90° | Existing driver | NO-PRECEDENT |
| EPF | `rp` prior | Normal, adopted radius ratio, σ=0.01 | Existing driver | NO-PRECEDENT |
| EPF | `c0`, `c1` priors | Normal \(1,0.05\) and \(0,0.01\) | Existing driver | NO-PRECEDENT |
| EPF | `scatter_mult` prior | Normal \(1.1,1\), positive | Existing driver | NO-PRECEDENT |
| EPF | `r0`, `r1` | Signed amplitude, positive inverse timescale, initial 0.01 and 14 day⁻¹ | Existing public timing-control precedent | NO-PRECEDENT |
| EPF | `r0`, `r1` priors | Normal \(0,0.1\), uniform 1–150 day⁻¹ | Control-file transfer | NO-PRECEDENT |
| EPF | `r2`, `r3` | Fixed zero for a single exponential | Single-exponential implementation | NO-PRECEDENT |
| S5 | `manual_clip`, `step`, `steptimeN`, `stepN` | Confirmed-event integrations removed, event time fixed, amplitude free ±0.1 | Survey event policy | NO-PRECEDENT |
| S5 | Chain and parameter guards | Existing 20-autocorrelation-time minimum, geometry bounds, radius-ratio checks | Survey driver | NO-PRECEDENT |
| S6 | Transmission depth | \(10^6(R_p/R_*)^2\) ppm, propagated posterior errors | Standard reported observable | PUBLISHED |

The survey should retain its existing uncertainty multiplier in the light-curve fit and avoid applying another arbitrary error multiplier during atmospheric retrieval.

### A subtle Stage 4 limb-darkening issue

The installed LD generation constructs an edge sequence from the lower boundaries and the final upper boundary.

That convention assumes contiguous bins. A wavelength grid with internal holes left by masked field contamination can silently cause the LD calculation to use inappropriate intervals.

I would calculate LD on the complete contiguous grid and then apply the accepted-channel selection, or explicitly supply `ld_file` and `ld_file_white` containing coefficients calculated for the exact passbands.

That is particularly important for SOSS field-star masking.

---

# 9. Published methodological operations without an equivalent Eureka! setting

These should be documented as external preprocessing, additional code or independent validation. They cannot be claimed by setting a superficially similar ECF parameter.

| Published operation | Where used | Eureka! 1.4 status |
|---|---|---|
| Group-specific light-curve-scaled stellar template | supreme-SPOON, exoTEDRF | No equivalent SOSS ECF operation |
| Two-sided STScI commissioning-background scaling | Recent exoTEDRF, FIREFLy | External |
| Removal and restoration of structured sky during 1/f estimation | R23, H12 | External |
| Simultaneous masks of curved trace cores and field sources during group processing | SOSS-specific pipelines | Generic `masktrace` insufficient |
| F277W zeroth-order template scaling | nirHiss, Radica | External, source TODO |
| Gaia field projection | JExoRES | External |
| PHOENIX dispersed contaminant fitting and dilution correction | JExoRES, Radica | External |
| ATOCA/APPLESOSS order inversion | supreme-SPOON | External |
| Joint fit of multiple order profiles and column background | JExoRES | External |
| Scaled-image bad-pixel interpolation | Ahsoka, exoTEDRF | External or custom processing |
| PCA removal of detector-image variations | Radica 2026, Barat | No matching ordinary SOSS ECF procedure |
| Extraction before ramp fitting to mitigate charge migration | Schmidt | Modified pipeline |
| Independent optimally weighted read-difference ramp | SPARTA | Separate detector implementation |
| Detector-specific brighter-fatter model | Some MIRI reductions | Requires appropriate calibration or external correction |
| Full odd/even and shifted-bin robustness experiment | Bell, Stevenson, Chubb | Multiple controlled reductions and external comparison |
| Arbitrary field-dependent common-mode division | Tiberius, Barat | Requires explicit common-mode construction and validation |
| Four-leaf reduction mixture | Chubb | External statistical treatment |
| White-light orbital solution jointly constrained by several instruments and RV | Carter & May | Separate joint fit or customised model |
| Data-driven global BIC and event-screen decision procedure | Survey | Driver logic |
| Uniform native-resolution cap and half-coverage test | Survey | External wavelength-grid construction |

Eureka! has a GP capability and position/width decorrelation models. Those are expressible, although an exact reproduction of the published `juliet` or independent GP priors may require more work.

---

# 10. Which published spectra should each reduction be compared against?

I checked the local manifest, archived table labels, and available author-release products. The NASA table suffixes below identify the locally held [NASA Exoplanet Archive transmission spectra](https://exoplanetarchive.ipac.caltech.edu/) rather than permanent article identifiers.

| Observation | Primary numerical comparison | Secondary comparison | Reason |
|---|---|---|---|
| WASP-39b SOSS | Carter & May, fixed-LD \(R=100\), **`5502_2`, `5502_3`**, 108 and 27 points | Feinstein `5078_1`, JExoRES | Closest match to proposed fitting and binning |
| WASP-96b SOSS | Radica 2026 [Zenodo 17065171](https://doi.org/10.5281/zenodo.17065171), exoTEDRF prior-LD slope \(R=100\) | Wang `5995_1`, 278 points, Radica 2023 | Modern comparison specifically testing the 1/f issue |
| HAT-P-12b SOSS | Heinke standard exoTEDRF `6155_3`, [Zenodo 19356398](https://doi.org/10.5281/zenodo.19356398) | Heinke alternative reduction products | Controlled methodology experiment |
| WASP-166b SOSS | Mayo \(R=100\) `5951_1`, 119 points | Constant-width and native products | Same two-group SUBSTRIP96 observation |
| WASP-94Ab SOSS | Mukherjee spherical FIREFLy `6047_1` | Eureka! and Fu spherical solutions where available | Ordinary transmission spectrum appropriate to survey |
| TOI-1130b SOSS | Barat `6013_1`, `6013_2`, 40 and two points | Their alternate event treatment | Same visit and correct planet |
| WASP-39b MIRI | Powell Eureka! **`5352_3`** | SPARTA `5352_1`, Tiberius `5352_2` | Same instrument, closest extraction precedent |
| HAT-P-12b MIRI | Heinke CASCADe **`6155_1`**, 39 points | TEATRO `6155_2`, 36 points | Adopted and independent released spectra |
| HD 209458b MIRI | Chubb [Zenodo 20089901](https://doi.org/10.5281/zenodo.20089901), **L3** | L1, L2, L4 and Appendix A Eureka! | Adopted leaf, with explicit reduction uncertainty |

Two specific author files are particularly useful.

**WASP-96b**

`Transmission_Spectra/WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R100.csv`

I verified the archive member and its wavelength half-width and ppm conventions.

**HD 209458b**

`hd209_ExoTiC_tree_four_leaf_spectra.txt`

The wavelength and L3 depth/error are columns 1, 6 and 7 in the released table, counting from one. The depths are fractional and require multiplication by \(10^6\) to obtain ppm.

For NASA tables, `PL_TRANDEP` is in percent, requiring multiplication by \(10^4\) to obtain ppm.

### Important problem with comparison edges

The HAT-P-12b MIRI tables do not provide an adequately verified explicit bandwidth column for both products. A set of bin centres alone is insufficient to reconstruct every true author integration interval.

For CASCADe, the regular approximately 0.2 µm spacing is fairly clear. TEATRO requires more care. I would label midpoint-inferred edges as inferred until the author files supply exact bounds.

The same caution applies generally to `BANDWIDTH`, which is not always used consistently as a full width versus half-width in archived spectra.

---

# 11. What agreement should count as “the same”?

## 11.1 Published expectations

The field does not have a universal numerical pass threshold.

| Comparison | Reported result |
|---|---|
| Feinstein, WASP-39b SOSS | Broad agreement among six reductions |
| Holmberg, JExoRES | No significant transmission-depth difference between alternative extraction methods |
| Carter & May, SOSS | Fixed-LD binning differences compatible with zero at tens of ppm |
| Radica 2026, WASP-96b | Significant wavelength-dependent differences beyond approximately 1.7 µm from 1/f timing |
| Heinke, HAT-P-12b | Individual reduction choices can shift depths by 100–400 ppm |
| Stevenson, K2-18b SOSS | Relative agreement with approximately 50 ppm absolute offset |
| Schmidt, KELT-7b SOSS | Most channels within 1σ following offset |
| Dyrek, WASP-107b MIRI | Approximately 95% within 2σ |
| Grant, WASP-17b MIRI | Better than 1σ agreement longward of 8 µm |
| Chubb, HD 209458b | Alternative reductions and wavelength origins compatible within quoted uncertainties |

The survey's current agreement threshold is relatively demanding.

After one weighted offset,

\[
z_i=\frac{d_{{\rm ours},i}-d_{{\rm pub},i}-C}
{\sqrt{\sigma_{{\rm ours},i}^2+\sigma_{{\rm pub},i}^2}},
\]

the existing conditions are:

- median \(|z_i|<0.5\);
- fewer than 5% of channels with \(|z_i|>2\);
- median uncertainty ratio between 0.7 and 1.4;
- residual wavelength slope reported.

The median absolute value of a standard normal variate is approximately 0.674. Therefore the 0.5 rule is stronger than an independent-Gaussian expectation. Shared photons make smaller normalized differences quite plausible for pipeline comparisons.

## 11.2 Direct experiment on Powell's three spectra

I applied the survey-style statistic to the published common wavelength grids.

| Comparison | Fitted offset, Eureka! minus other | Median absolute normalized residual | Median error ratio | Fraction beyond 2σ |
|---|---:|---:|---:|---:|
| Eureka! versus SPARTA | +69.6 ppm | **0.447** | 1.089 | 0% |
| Eureka! versus Tiberius | +85.1 ppm | **0.566** | 0.853 | 0% |

Restricting the comparison to 5–10 µm and independently determining the offset there gives median normalized differences of approximately 0.461 and 0.592 respectively.

For the long-wavelength region separately, the values are approximately 0.300 and 0.421.

This is an important calibration of expectations.

**The current survey criterion would fail the comparison between Powell's Eureka! and Tiberius spectra**, despite excellent agreement by several other measures, including the unusual red decrease.

I would preserve the existing threshold as an automatic review trigger, with documented scientific adjudication of failures. I would not quietly relax it for MIRI or SOSS.

## 11.3 Recommended comparison procedure

1. Refit the new light curves using the published wavelength edges.
2. Match the published observable and units.
3. Use a single weighted depth offset for the complete physical comparison group.
4. Report the existing three agreement statistics.
5. Report residual slope and wavelength-correlated residuals.
6. For SOSS, examine the order overlap, contaminant regions and the 1.7–2.8 µm behaviour independently.
7. For MIRI, report 5–10 and 10–12 µm diagnostics using the same overall offset, and additionally report the intrinsic interval contrast.
8. Keep every discrepant bin in the diagnostic record.
9. Run the \(R=100\) survey product independently of the comparison-grid product.
10. Stop and investigate failures before accepting a spectrum for retrieval.

The comparison offset must not be used to conceal a wavelength-dependent step, colour term or ramp-related bias.

---

# 12. Separate inventory of NO-PRECEDENT choices

This is the consolidated list of settings or procedures for which I do not have a named paper establishing the exact proposed survey implementation.

Some have excellent control-file or technical precedents. Under the requested three-class system those still do not qualify as PUBLISHED.

| No. | Choice | Why proposed | Alternative |
|---:|---|---|---|
| 1 | Uniform JWST 2.0.1, CRDS 1535 application across these historical visits | Survey calibration consistency | Reproduce each historical calibration separately |
| 2 | SOSS `masktrace False` with generic group background disabled | Avoid unsuitable NIRSpec-like masking | Leave inactive default or implement a specialised group mask |
| 3 | SUBSTRIP96 `[0,96]` working window and `[35]` recentering | Adapt 1.4 template to actual detector dimensions | Derive a validated smaller region directly from measured trace |
| 4 | SUBSTRIP96 `all_orders` handling | Accommodate installed order-dimension implementation | Repair or verify single-order indexing explicitly |
| 5 | Setting both `trace_offset` and `trace_yoffset` | Work around installed compatibility defect | Repair metadata initialization |
| 6 | Exact automated trace residual and wavelength validation procedure | Prevent silent geometric errors | Manual per-visit inspection |
| 7 | Survey-wide field-source detection and masking workflow | Consistent handling with or without F277W | Full simultaneous contaminant modelling |
| 8 | exoTEDRF-to-Eureka! spectral-data conversion | Preserve common downstream fitting | Use exoUPRF throughout SOSS analysis |
| 9 | SOSS `recordDrift True`, `correctDrift False` | Available Carter controls | Neither, or apply a validated correction |
| 10 | SOSS 5σ ten-point clipping as a universal choice | Carter control-file precedent | G395 5σ/25 or native template |
| 11 | `p7thresh 60` for both modes | Explicit survey requirement and BOWIE files | SOSS default 7 or MIRI default 10 |
| 12 | `mad_sigma 15`, `mad_box_width 20` | Homogeneity with G395 driver | Template 7 and 21, or separately validated settings |
| 13 | No universal SOSS initial trim | Avoid removing unequal fractions without evidence | Common elapsed-time trim |
| 14 | MIRI current CRDS gain map in place of historical 3.1 | Updated calibration and shared gain repair | Historical 3.1 comparison |
| 15 | Mandatory standard EMI-on versus EMI-off validation | Modern detector correction postdates key papers | Retain historical processing throughout |
| 16 | Exact MIRI \(R=100\)/native bin construction | Survey resolving-power rule | 0.25 µm or adequately sampled even-row products |
| 17 | Full-bin-support 5–10 µm science criterion | Conservative common implementation of published cutoff precedents | 5–10.5 µm or validated full range |
| 18 | Uniform shifted-bin and even-row validation matrix | Quantify sampling dependence | Paper-specific coarse binning |
| 19 | White \(\Delta{\rm BIC}>10\) ramp-selection threshold | Existing survey decision | Always fit one exponential or use model averaging |
| 20 | Exact common position/width model-selection policy | Avoid unplanned target-specific detrending | Include those terms in every MIRI fit |
| 21 | Half-coverage acceptance threshold | Existing survey rule | Full-coverage or different minimum fraction |
| 22 | `lsq_tol 1e-6` | Existing driver | Eureka! default `1e-7` |
| 23 | White sampler length transferred unchanged to all spectral fits | Existing driver uniformity | Longer chains determined by convergence |
| 24 | Exact \(t_0,a/R_*,i,r_p,c_0,c_1,\mathrm{scatter\_mult}\) priors in §8.4 | Existing survey consistency | Adopt each publication's individual priors |
| 25 | Exact exponential initialization and prior bounds | Public timing controls and practical survey choice | Broad log-timescale prior with data-dependent bounds |
| 26 | Exact event-screen thresholds and ±0.1 step prior | Existing survey driver | Direct image-based event identification or fitted event timing |
| 27 | Twenty-autocorrelation-time floor and radius/geometry guards | Existing driver quality control | More conservative convergence diagnostics |
| 28 | Exact incomplete-transit eligibility rule | Present free-geometry method cannot handle HD 209458b | External geometry for every MIRI visit |
| 29 | LD calculation on complete grid before filtering gaps | Avoid installed interval-construction issue | Explicit externally computed LD files |
| 30 | Current three-part numerical pass bar applied to the new modes | Survey homogeneity | Mode-specific thresholds derived from blinded comparisons |
| 31 | Exact red-region injection and robustness acceptance procedure | Resolve the long-wavelength reliability question | Retain the conservative cutoff indefinitely |

Items 1, 11, 12, 16, 19, 21–27 and 30 are principally inherited survey decisions. I am identifying their evidentiary status for these modes, not suggesting the project has to reopen all of them.

---

# 13. Recommended order of work

I would implement the programme in this sequence.

### First — WASP-39b MIRI

Reproduce Powell's aperture, background, clipping, historical trim and comparison grid. Test the contemporary gain and EMI corrections. Compare independently with all three released spectra.

The first numerical milestone is recovering the approximately 1,100 ppm decrease before deciding anything about its atmospheric interpretation.

### Second — HAT-P-12b MIRI

Apply the same detector and fitting method. Compare with both CASCADe and TEATRO. This is the best available control for whether the proposed pipeline manufactures the WASP-39b feature.

### Third — HD 209458b MIRI

Use the same detector recipe, then apply the general incomplete-coverage procedure. Reproduce the published externally constrained geometry and compare with all four ExoTiC-MIRI leaves.

Do not submit this visit to the ordinary existing free-geometry acceptance procedure.

### Fourth — WASP-39b SOSS pilot

Run the pure Eureka! route and the specialised exoTEDRF route on matched wavelengths and identical downstream fits.

Compare with Carter's \(R=100\) products, the original Feinstein release and the field-contamination evidence from JExoRES.

### Fifth — WASP-96b and HAT-P-12b SOSS

These are the decisive tests. The published controlled experiments already establish that the order in which stripe correction is performed can matter. Passing WASP-39b alone would not settle that issue.

### Sixth — remaining SOSS targets

Once the upstream method is selected, use it uniformly on the remaining visits, accounting only for actual detector geometry, measured contamination and objective event diagnostics.

---

# 14. What I could not establish

The following limitations remain material.

- I did not find the detailed Bouwman HAT-P-12b MIRI reduction paper referred to by Heinke. The exact CASCADe and TEATRO detector, aperture and light-curve settings remain incompletely documented.
- I did not verify complete visit-specific Eureka! ECF/EPF sets for the Feinstein, Mukherjee or Chubb analyses.
- I verified the release statements for Powell and Mayo, but did not inspect every file in those archives.
- I could not establish the exact F277W availability for WASP-94Ab from the material inspected.
- I have not independently inspected the nine raw exposure headers, group DQ arrays, saturation maps or actual CRDS 1535 reference selections.
- I have not established that `emicorr` with context 1535 removes both relevant frequencies satisfactorily on these particular observations.
- The proposed SUBSTRIP96 ECF adaptations and the exoTEDRF/Eureka! interface require execution tests.
- The published interval comparisons above use reported per-bin errors and omit the unavailable inter-channel covariance.
- I have not demonstrated an instrumental or astrophysical explanation for the WASP-39b step. The published spectra strongly establish its presence.
- Several of the newest checked references are arXiv manuscripts. I have not assumed that every one has completed journal peer review.
- The proposed configurations have not been executed, and no project files have been modified.

**My overall recommendation is to proceed with Eureka! for MIRI, adopt exoTEDRF as the preferred SOSS front end, retain the existing survey fitting methodology wherever the transit coverage permits, and provisionally restrict all primary MIRI retrievals to 5–10 µm.** The strongest reasons are the demonstrated SOSS detector-treatment sensitivity, the MIRI binning literature, and the independent numerical evidence that the WASP-39b decrease is shared across reductions but is absent at comparable amplitude in the other two survey targets.

## The brief this review answered

You are an independent expert on JWST transit data reduction. Read-only: change no file. You may search the web and
read papers; cite only papers you have checked exist (arXiv id or DOI, and the section). Quote the key sentences.
Check independently: do not assume the project's notes are right.

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey of 15 planets reduces public JWST transits
in-house with Eureka! 1.4 (jwst 2.0.1, CRDS context jwst_1535.pmap) at R = 100 for atmospheric retrievals of sulfur.
Rules of the survey are in methods.md ("Data"); the detail is in records/methods_detail.md. NIRSpec G395H/G395M has
a working driver (code/reduction_pipeline/, settings with sources in code/reduction_pipeline/RECIPE_USED.md). Two
earlier audits cover G395, PRISM and NIRCam (records/reduction_recipe_notes/reviews/field_audit_*.md). There is no
audit and no recipe yet for NIRISS SOSS or MIRI LRS. The maintainer's rules: one method for every planet (no
per-planet special case); follow the published papers and the field's common practice as closely as possible; a
setting with no precedent must be named as such; a difficult wavelength range may be dropped only by one rule applied
to every planet.

The installed Eureka! source is at
/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages/eureka (see S1_detector_processing/,
S3_data_reduction/niriss.py, miri.py, optspex.py, background.py); its template control files are at
/home/imalsky/tmp/eureka_src/Eureka-1.4/demos/JWST/. The driver repairs two defects of Eureka! 1.4 that it found on
NIRSpec (records/methods_detail.md "Two repairs of Eureka! 1.4"): the gain-map cut in bright2flux.dn2electrons and the
sigma_clip call in optspex.get_clean. Both are shared code.

The visits to reduce (all public; each is believed to be a transit of the named planet):
- NIRISS SOSS (GR700XD, CLEAR): WASP-39b 1366/1; WASP-96b 2734/2; HAT-P-12b 1281/3; WASP-166b 2062/4;
  WASP-94Ab 5924/4; TOI-1130b 3385/4
- MIRI LRS slitless (P750L): WASP-39b 2783/1; HAT-P-12b 1281/1; HD 209458b 2667/51
Saved paper texts that may help: records/planet_papers/pdf/*.txt (powell.txt, heinke.txt, chubb.txt, radica23.txt,
radica26.txt, mukherjee.txt, wasp96pan.txt, dyrek.txt and others). The published spectra in hand and their sources
are listed in data/published_spectra/manifest.csv.

Task 1. For each of the nine data sets, find the published reduction(s): which pipeline(s) (Eureka!, exoTEDRF /
supreme-SPOON, nirHiss, transitspectroscopy, NAMELESS, FIREFLy, Tiberius, SPARTA, CASCADe, JExoRES, ...), and exactly
what each did at every stage (detector level, calibration, extraction, light-curve fitting). Say which used Eureka!
and whether their control files are public. For HD 209458b 2667/51: our MAST table could not confirm that this
observation contains a transit; say what the observation is (transit, eclipse, phase curve) and what was published.

Task 2. Establish field practice for the two modes, with citations:
- SOSS: 1/f noise (group level or integration level, and how the trace is masked), the background step and the
  scaling of the STScI background model, order 1 / order 2 overlap and whether decontamination (ATOCA) matters for
  transit depths, the wavelength range used from each order, zeroth-order and dispersed field-star contaminants and
  how they are found and masked (F277W exposure), the jump step with few groups, saturation, extraction (box width,
  optimal or box), bad-pixel interpolation, trace position and wavelength solution (PASTASOSS, pupil-wheel angle),
  SUBSTRIP256 against SUBSTRIP96, binning, limb darkening (fixed or fitted; which grids), the systematics model
  (linear, with or without decorrelation or a GP), tilt events, trimming, and known problems.
- MIRI LRS: the first-group and last-group steps, the reset-switch-charge-decay and the 390 Hz and 10 Hz noise
  corrections, the jump threshold, the ramp at the start of a visit (how many integrations are trimmed, exponential
  terms), the "shadowed region" effect at 10.6-11.8 um, the background subtraction (rows or columns, region),
  extraction aperture, the wavelength solution and the known wavelength-calibration updates, the gain value used,
  the usable wavelength range (what blue and red limits papers adopt and why), binning, limb darkening, the
  systematics model, detector odd-even row effects, and known problems.
- For MIRI, look hard at the abrupt drop past 10 um in the WASP-39b spectrum (Powell et al. 2024): what the paper
  says, what its three reductions show, whether other MIRI LRS transmission spectra (WASP-107b, WASP-43b, WASP-17b,
  HAT-P-12b, HD 209458b, GJ 1214b, others) show or exclude the same feature, and what red limit papers adopt. Give
  one rule for the red limit that could be applied to all three planets here, with its justification, and say what
  data-driven test would support it.

Task 3. Say whether Eureka! 1.4 can produce a published-quality SOSS spectrum. Read its niriss.py and template: what
does it do about order overlap, the background step, zeroth-order contaminants and 1/f noise, and what is missing
against exoTEDRF and the other SOSS pipelines? Which published SOSS transmission spectra were made with Eureka!, and
how did they compare with other pipelines? If Eureka! is not adequate, name the pipeline you would use and why.
Also say whether the two repairs above (gain-map cut, median-frame sigma clip) apply to the NIRISS and MIRI paths.

Task 4. Propose a complete Eureka! 1.4 recipe for each mode as a table: stage | setting (the Eureka! ECF/EPF key) |
value | source (paper, section, quote) | class, where class is PUBLISHED (a named paper states it), DEFAULT (the
Eureka! template default, no paper contradicts it), or NO-PRECEDENT (our choice; say why and what the alternatives
are). Keep the choices as close as possible to the published reductions of the same data sets, and second to the
G395H recipe already in use, so the survey stays homogeneous. List every NO-PRECEDENT item separately at the end.
List also every methodological choice of the published reductions that no Eureka! key expresses.

Task 5. Name the published spectrum each new reduction should be compared with (paper, table or data archive, which
pipeline's version), and what agreement the field reports between pipelines for that mode, so we know what counts as
"the same".

Say plainly what you could not check or find.
