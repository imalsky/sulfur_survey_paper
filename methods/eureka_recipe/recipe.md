# BOWIE-ALIGN Eureka! recipe (NIRSpec G395H)

Sources are cited by paper. All quotes are verbatim from the arXiv HTML text, read in this session
(saved in `downloads/`). "Verified" = read in the primary source. "Inferred" = my reading.
Paper keys:

- WASP-15b = Kirk et al. 2025 (arXiv 2410.08116), section 3.2 and Appendix B.
- TrES-4b = Meech et al. 2025 (2503.24280), section 3.2.
- WASP-94Ab = Ahrer et al. 2025 (2505.11224), section 3.2.
- KELT-7b = Ahrer et al. 2025 (2509.12479), section 3.1.
- HAT-P-30b = Claringbold et al. 2026 (2601.13104), section 3.1 (not on the task list; found via arXiv API;
  Ahrer 2026 and Kirk 2026 cite it as a BOWIE-ALIGN Eureka! reduction).
- WASP-17b = Kirk et al. 2026 (2612.07154), Appendix A.2 (the newest and most compact statement).
- Ahrer 2026 = arXiv 2612.07155 (summary retrieval paper).
- NGTS-2b = Fairman et al. 2026 (2603.18332). No Eureka! reduction in this paper (see gaps).

Eureka! parameter names below are from the Eureka! `main` branch demo ECFs and `docs/source/ecf.rst`
(downloaded to `downloads/eureka_docs/`). The papers used v0.11.dev245 or v1.1, so names may differ in
old versions (inferred).

## 0. What Ahrer 2026 and Kirk 2026 say about the reductions

- Ahrer 2026: "All seven hot Jupiter data sets were consistently analysed using two independent reduction
  pipelines, Eureka! (Bell et al., 2022) and Tiberius ..., and at two binning resolutions, R=100 and
  R=400. We adopt these reductions from the individual paper publications for all targets except WASP-17b,
  which we reanalyse with Tiberius and Eureka! as described in our companion paper (Kirk et al., 2026)."
  Neither paper gives a table of per-target Eureka! settings. The details are in the individual papers.
- Kirk 2026, A.2: "We performed a Eureka! (Bell et al., 2022) reduction with a setup similar to the ones
  used previously with the BOWIE-ALIGN. However, in contrast to Tiberius, we opted not to use completely
  identical extraction parameters but instead allowed for small changes that improved the precision of the
  light curves (e.g., a larger area background subtraction for HAT-P-30b) or adapted the outlier rejection
  to provide better masking."
  So the Eureka! reductions are a common recipe with per-target tuning, not one fixed ECF.
- WASP-15b section 8.1.1: "the BOWIE-ALIGN approach is to have at least two independent reductions and
  retrievals per planet and one uniform reduction setup threading through all planets' analyses." The
  uniform setup is Tiberius (Kirk 2026: "here we adopt the uniform Tiberius reduction"). Eureka! is the
  independent check, not the uniform one.

## 1. Versions, starting product, Stage 1

### Versions

- WASP-15b: "Eureka! (Bell et al., 2022, v0.11.dev245+ge8ea1d1c.d20240701;)" and "jwst pipeline (v1.12.2)".
- KELT-7b: footnote "We used version v0.11.dev245+ge8ea1d1c.d20240701"; "jwst pipeline (v1.12.2, context
  map 1242)".
- TrES-4b: "Eureka! ... (Bell et al., 2022, v.1.1;)"; Stage 1/2 "default jwst pipeline (v1.12.2)".
- HAT-P-30b: "jwst pipeline (version 1.12.2, CRDS context pmap: 1253)". Eureka! version not stated.
- WASP-94Ab, WASP-17b: Eureka! and jwst versions not stated for the Eureka! reduction (verified absent).

### Starting product

- Every Eureka! reduction starts from `uncal.fits`.
  - WASP-15b: "We started our analysis with the raw images (uncal.fits files) and ran Stages 1 and 2 of
    Eureka!, which are wrapped around the default jwst pipeline (v1.12.2) steps."
  - WASP-17b: "we started with uncal.fits files and ran Stage 1&2 within Eureka! which are wrappers for the
    jwst pipeline."
- Exception, WASP-15b Appendix B (second Eureka! reduction "r2"): started from Tiberius Stage 1 output
  (Stage 2 onwards in Eureka!). Not the main recipe.

### Stage 1 settings

- Jump step kept, threshold raised to 10 sigma (Eureka! `jump_rejection_threshold`, default 4.0):
  - WASP-15b: "including the jump step with a threshold of 10 sigma which is larger than the jwst pipeline
    default value."
  - TrES-4b: "We opted to increase the jump detection step at Stage 1 to avoid false positives, as the
    default is often too low (set to 10.0 instead of 4.0)".
  - WASP-94Ab, KELT-7b, HAT-P-30b: 10 sigma. WASP-17b (Kirk 2026): "increasing the jump step detection
    threshold from the default of 4 sigma to 10 sigma".
  - The Tiberius reduction instead skips the jump step ("we did not perform the jump step as it has been
    found to increase the noise", WASP-15b section 3.1.1). Do not copy that into the Eureka! recipe.
- Group-level 1/f (Eureka! `grouplevel_bg True`), before the ramp fit, using the Stage 3 column-by-column
  background code:
  - WASP-15b: "We used the additional 1/f background subtraction at the group-level using the routine in
    Eureka! before the ramp fit".
  - TrES-4b: "we applied a custom 1/f correction at the group level which uses the Stage 3
    column-by-column background subtraction setup. We subtracted a zero-order polynomial that was fitted
    to the background area (having masked the trace) and rejected outliers > 3 x the median absolute
    deviation."
  - WASP-94Ab: "subtracting a zero-order polynomial after masking the trace and outliers >5 times the
    median."
  - WASP-17b: "group-level column-by-column background subtraction (using the weighted average, after
    masking outliers >5 x median)".
  - HAT-P-30b: "a group-level column-by-column background subtraction (with an outlier rejection threshold
    of 3 x median) ... we mask the trace using 10 pixels around the central trace."
  - Eureka! names: `bg_deg 0`, `bg_method` (median or mean), `p3thresh` (3 or 5 in the papers),
    `masktrace True`, `expand_mask` (10 in HAT-P-30b; template default 8).
- Bias (superbias scale factor), NIRSpec G395H (Eureka! `bias_correction smooth`, `bias_group 1`,
  `bias_smooth_length`):
  - WASP-15b: "we opted to use a custom scale factor (using a smoothing filter calculated from the first
    group) for the bias correction. We performed this step because it has been found to minimise transit
    depth offsets between the NRS1 and NRS2 detectors in other datasets (Moran et al., 2023)."
  - KELT-7b: same wording. HAT-P-30b: "a correction factor to the jwst superbias (group 1, smooth, window
    length of 30 pixels)". WASP-94Ab: "A custom bias scale factor was also used by computing a smoothing
    filter (95, see also)." The "95" is probably the smoothing window (inferred; the citation text is
    garbled in the HTML).
  - TrES-4b and WASP-17b: no bias correction mentioned (verified absent).
- Ramp fitting: default `ramp_fit` and `gain_scale` (no change stated). No other step skipped in Stage 1.

## 2. Stage 2

- Default jwst steps. `photom_step` skipped:
  - TrES-4b: "we skipped the photom_step at Stage 2."
  - WASP-94Ab: "with the exception of the jump step where we used a threshold of 10 sigma (instead of the
    default 4 sigma) and we skipped the photom_step."
  - HAT-P-30b: "and we skip the photom_step".
  - Eureka! `skip_photom True`. The current NIRSpec template comment reads "Recommended to skip to get
    better uncertainties out of Stage 3."
- Flat field: not mentioned as skipped in any paper. The Eureka! NIRSpec template has `skip_flat_field True`
  by default ("Set this to False if you want to compute calibrated stellar spectra"). Whether the papers
  used that default is unstated. The NIRCam WFSS template has `skip_flat_field False`.
- WASP-15b: "We followed the default steps similar to the Tiberius". No other skipped step.

## 3. Stage 3 (spectral extraction)

All reductions use optimal extraction (Horne 1986) and trace curvature correction (`curvature correct`).
Widths in the papers are full widths; Eureka! takes half-widths (`spec_hw`, `bg_hw`, in pixels from the
source position). Full width = 2 x half-width + 1 (the WASP-15b "full width of 17" for ">8 pixels" confirms
this; inferred for the aperture).

| Target | Aperture (as quoted) | Background (as quoted) | Outlier thresholds (as quoted) |
|---|---|---|---|
| WASP-15b r1 | "full width of 9 pixels for the optimal spectral extraction" | "median-subtraction of the background for each frame using the area >8 pixels away from the central pixel of the spectral trace (i.e., masking the trace with a full width of 17 pixels)" | "rejected outliers >3 times the median absolute deviation in the spatial direction and performed double-iterative masking of >5 sigma outliers along the time axis. We also masked bad pixels flagged by the jwst pipeline's data quality (dq_init) step." |
| WASP-15b r2 | "full width of 8 pixels" | ">10 pixels away from central pixel" | ">10 sigma threshold" along time |
| TrES-4b | "optimal spectral extraction (Horne, 1986) over a total aperture size of 9 pixels" | "column-by-column background subtraction: using the pixels more than 6 pixels away from the centre of the trace" | "5 x the median in the spatial direction and a 7 sigma along the time axis following two iterations." Plus manual masking of bad columns: ">20x the uncertainty from the rolling mean of 25 pixels". |
| WASP-94Ab | "an aperture size of 9 pixels" | "zero-order polynomial fitted to each column, excluding the area within 10 pixels of the centre of the trace" | "outliers with thresholds of 5 sigma along the time and the spatial axis". One bad column masked by hand per detector. |
| KELT-7b | "optimal spectral extraction (Horne, 1986) using a full width of 9 pixels" | "fitting a constant for each frame to the area that is >6 pixels away from the central pixel of the spectral trace" | "outliers greater than 5 times the median in the spatial direction and used double-iterative masking with >5 sigma along the time axis" |
| HAT-P-30b | "aperture half-width of 4 pixels" | "excluding the 8/10 pixel area on both sides from the central trace pixel for NRS1/NRS2" | "5-sigma threshold for outlier rejection along both the time and spatial axes"; "manually mask columns where the count is >15 sigma from a rolling mean of 20 pixels" |
| WASP-17b | "aperture half width of 4 pixels" | "another round of column-by-column background subtraction using the area that is 8 pixels from the trace centre" | "after masking 7 sigma outliers in both the spatial and time axes" |

- Curvature: TrES-4b: "we corrected for the curvature of the trace by identifying the central trace pixel
  in each column and moving the spectra such that the central trace pixel aligns." WASP-15b, WASP-94Ab,
  KELT-7b: "a trace curvature correction" or "correction for the curvature of the spectral trace".
- Detector columns (dispersion pixels): stated only for TrES-4b Eureka!: "to extract the time-series
  spectra over pixels [600, 2040] and [5, 2040] for detectors NRS1 and NRS2". The Tiberius ranges are
  stated for WASP-15b (rows 608 to 2044 for NRS1, 3 to 2043 for NRS2). Not stated for other Eureka!
  reductions. Rows (cross-dispersion) are set by the trace position, with `src_pos_type` unstated.
- The WASP-15b second Eureka! reduction shows the aperture is a tuned choice (9 vs 8 pixels), not fixed.
- Eureka! names: `spec_hw`, `bg_hw`, `bg_deg 0`, `bg_thresh` (time-axis clip, double iteration),
  `p3thresh` (background outliers, spatial), `fittype`, `curvature correct`, `xwindow`, `ywindow`.
  `bg_thresh`, `p3thresh`, `fittype`, `window_len`, `median_thresh`, `p5thresh`, `p7thresh`: values for
  the papers are not given (the quoted "5 x median in the spatial direction" is `p3thresh`, inferred).

## 4. Stage 4 (light-curve generation)

- Binning grid: the same as the Tiberius grid, defined in pixels. Tiberius (WASP-15b section 3.1.1): "R=100
  (~61 pixels wide), R=400 (~15 pixels wide) and 1 pixel resolution." TrES-4b: "R~100 (30/31, ~60
  pixel-wide wavelength bins for NRS1/2) and R~400 (120/121, ~15 pixel-wide bins)". Eureka! papers say
  "equal to the binning scheme used in the Tiberius reduction and in previous BOWIE-ALIGN analyses"
  (TrES-4b), "following the common BOWIE-ALIGN grid, at R=100 and R=400" (HAT-P-30b). No paper gives bin
  edges or the rule (equal-pixel bins vs equal log-wavelength). Inferred: Eureka! was given the Tiberius
  edges via `wave_input` (a text file of lower and upper edges), since `nspecchan` only makes bins even in
  wavelength.
- White-light bands:
  - KELT-7b Eureka!: "NRS1 (2.87 - 3.72 um) and NRS2 (3.82 - 5.16 um)".
  - WASP-94Ab Eureka!: "full NRS1 (2.8 - 3.7 micron) and NRS2 (3.8 - 5.2 micron) wavelength ranges".
  - Tiberius (WASP-15b): 2.75-3.72 and 3.82-5.18 um; TrES-4b 2.75-3.72 and 3.82-5.17 um.
  - Other Eureka! reductions: unstated. Eureka! name: `compute_white True`, `wave_min`, `wave_max`.
- Outlier rejection in time (Stage 4 sigma clip on binned light curves; Eureka! `clip_binned True`, `sigma`,
  `box_width`, `maxiters`):
  - WASP-15b: "we clipped >5 sigma outliers from both NRS1 and NRS2 based on a rolling median of 5 pixels".
  - TrES-4b: "We utilise a 5 sigma-clipping from a rolling median of 25 pixels to mask outliers in the light
    curves (0-1 outliers per light curve in both unbinned and binned cases)."
  - WASP-94Ab: "5 sigma-clipping with a 20-pixel-rolling-median". KELT-7b: ">5 sigma based on a box car
    filter width of 20 pixels used to calculate a rolling median". HAT-P-30b: ">5 sigma on the rolling
    median (25 pixels)".
  - WASP-17b: "clipping points at >5 sigma over a running box-car filter using 25 integrations (0-1 outliers
    per binned light curve are masked this way)."
  - The box width is in the dispersion or time axis as the papers word it ("pixels", "integrations");
    the Eureka! `box_width` is "in units of number of data points" along time (docs, current template).
    The papers' "pixels" is likely a loose word for the same parameter (inferred).
- Limb darkening is generated in Stage 4 (`compute_ld exotic-ld`, `exotic_ld_grid stagger`) for each bin
  (HAT-P-30b: "computed for each bin in Eureka!'s Stage 4 using ExoTiC-LD ... and the 3D Stagger grid").
  Metallicity, Teff, logg from the published stellar parameters in each paper's Table 1 (e.g. WASP-15b:
  logg=4.17, [Fe/H]=-0.17, Teff=6372 K; Bonomo et al. 2017 and Gaia). `minmu` unstated.

## 5. Stage 5 (light-curve fits)

- Code: "batman (Kreidberg, 2015) for the transit model and emcee (Foreman-Mackey et al., 2013)" (all
  papers; WASP-17b wording quoted). `run_myfuncs [batman_tr, polynomial]` (inferred from "batman transit
  light curve model and a linear-in-time polynomial", WASP-15b). KELT-7b adds a step function (`step`) for
  a mirror-tilt event.
- Systematics: linear polynomial in time (2 coefficients). No exponential ramp, no x/y detrending in any
  Eureka! reduction (verified; x/y detrending appears only in ExoTiC-JEDI). WASP-17b spectroscopic fits:
  "two coefficients of a linear slope in time". HAT-P-30b: "a baseline offset and a linear slope".
- Integrations trimmed at start: NOT stated in any paper (verified: no `manual_clip`, no "trimmed", no
  "first N integrations" in the Eureka! sections). The 4 sigma time clip is only in Tiberius (TrES-4b).
- Sampler:
  - TrES-4b: "We used 50 walkers per free parameter, 20,000 steps for the white light curve fit (with
    10,000 steps of that discarded as burn-in) and 1,000 steps for the spectroscopic light curves (with 500
    steps of that discarded as burn-in)."
  - KELT-7b: "300 walkers, 1000 steps and an additional 600 burn-in steps, where the starting parameter
    values are set as the resulting values from an initial least-squares fit."
  - HAT-P-30b: "50 walkers and 3000 steps (of which 1000 were discarded as burn-in steps)". This is for the
    white-light fit; spectroscopic fit sampler settings are unstated.
  - WASP-15b: "emcee ... where the starting parameter values were set to the results of an initial
    least-squares fit". Walkers and steps unstated. WASP-94Ab and WASP-17b: unstated.
  - Eureka! names: `fit_method [emcee]`, `lsq_first True`, `run_nwalkers`, `run_nsteps`, `run_nburn`.
    Template defaults are 200 walkers, 1000 steps, 500 burn-in (not what the papers used except in part).
- Free parameters in the white-light fit (NRS1 and NRS2 separately), all papers: T0, a/R*, i, Rp/Rs plus
  the baseline and slope. Period and eccentricity fixed (e=0, omega=90 deg; period from TESS or
  ephemeris papers, e.g. WASP-15b "3.7520998 days (Patel & Espinoza, 2022)"). WASP-94Ab quote: "freely
  fitting for the orbital parameters time of mid-transit (T0), scaled semi-major axis (a/R*), inclination
  (i), transit depth (Rp/R*) as well as two parameters to fit a linear trend and one limb-darkening
  parameter (u2)".
- Fixed from white light in the spectroscopic fits: a/R*, i, T0, taken separately for NRS1 and NRS2 (not
  the weighted mean). WASP-94Ab: "we fixed the parameters i, a/R* and T0 to the retrieved values from the
  white light curve fits". WASP-17b: "which were then fixed for the spectroscopic light curve fitting."
  KELT-7b also fixes the step time. Eureka! mechanism: epf flag `white_fixed` (docs: "first fit using
  free on the white-light light curve to update the prior for the parameter, and then treated as fixed").
  Contrast: WASP-15b Tiberius uses the weighted mean of NRS1 and NRS2; TrES-4b Eureka! fixed i, a/R*, tmid
  to the Tiberius values (for a direct comparison only).
- NRS1 and NRS2 are fitted separately, always (verified in all Eureka! papers).
- Limb darkening: quadratic law, with a different treatment per paper (this is a tuned, not uniform, choice):

  | Paper | u1 | u2 | Quote |
  |---|---|---|---|
  | WASP-15b | fixed (ExoTiC-LD, Stagger 3D) | free | "with the first coefficient, u1, fixed to the values obtained by ExoTiC-LD ... However, unlike the Tiberius reduction, we fitted the second coefficient, u2, as a free parameter in all light curve fits." |
  | WASP-15b r2 | fixed | fixed | "we fixed both the quadratic limb-darkening parameters u1 and u2 to the ExoTiC-LD values." |
  | WASP-94Ab | fixed | free (white and spectroscopic) | "fixed the second parameter, u1, to the value calculated using the ExoTIC-LD tool ... and a 3D stellar atmosphere grid (Magic et al., 2015)". (The text names u2 as fitted and "second parameter, u1" as fixed; this is internally inconsistent in the paper. Read as: one coefficient fixed, one free.) |
  | TrES-4b | free | free | "left both u1 and u2 as free parameters, using a wide uniform prior." Six free parameters per spectroscopic bin: Rp/R*, u1, u2, two linear coefficients, error inflation. |
  | KELT-7b | free | free | "use both limb-darkening parameters (u1, u2) as free fitting parameters in all light curve fits, with a broad uniform prior." |
  | HAT-P-30b | fixed | fixed | "fix the limb-darkening using the quadratic limb-darkening law and parameters u1, u2 ... computed for each bin in Eureka!'s Stage 4 using ExoTiC-LD and the 3D Stagger grid". Three free parameters per bin: Rp/R*, baseline, slope. |
  | WASP-17b | free | fixed | "each spectroscopic light curve we then fitted for five parameters: the transit depth Rp/R*, limb-darkening parameter u1, two coefficients of a linear slope in time, and an error inflation parameter. We assumed a quadratic limb-darkening law and fix the second limb-darkening parameter u2 to the value calculated by ExoTiC-LD (Grant and Wakeford, 2024)". |

  Grid for all fixed values: ExoTiC-LD with the Stagger 3D grid (Magic et al. 2015). The WASP-17b and
  WASP-94Ab versions differ by which coefficient is free. A reduction that must be reproduced needs the
  per-target row. Eureka! names: `limb_dark quadratic`, `use_generate_ld exotic-ld`, `recenter_ld_prior`,
  and `'free'` or `'fixed'` per coefficient in the epf (docs: "limb-darkening coefficients are not
  automatically fixed").
- Error inflation: a free error-inflation parameter in WASP-17b ("an error inflation parameter") and TrES-4b
  ("an error inflation term"). Eureka! name `scatter_mult`. Unstated for WASP-15b, WASP-94Ab, KELT-7b,
  HAT-P-30b. HAT-P-30b lists three free parameters, none of them an error term.
- The Eureka! vs Tiberius median depth offsets are documented, not corrected: WASP-15b section 3.3: "a
  median transit depth offset between the two pipelines' spectra of 38 ppm". TrES-4b: 6 and 28 ppm
  (NRS1, NRS2).

## 6. Occulted starspot crossings

- No Eureka! reduction models spot crossings (verified by grep of spot, occult, faculae in all Eureka!
  papers).
- TrES-4b (Tiberius white-light fit, not Eureka!): "we attempted to add a spot component to our transit
  model, with 4 additional free parameters: the (x,y) co-ordinates of the spot centre, the spot radius and
  the spot contrast. We found no evidence for a spot-occultation in the white light curve."
- The other papers do not discuss spot crossings. Eureka! 1.x has `fleck_tr` and spot-contrast files
  (`spotcon_file`) in the Stage 5 ECF template (not used in BOWIE-ALIGN).

## 7. Published control files (ECF/EPF)

Zenodo returned `403 Forbidden` ("Access to this resource has been restricted due to unusual traffic from
your network") for `zenodo.org/api/records/<id>` and `zenodo.org/records/<id>` for all six records, twice.
I did not try to get around this. So file names and sizes could not be listed. The record descriptions
were read from the DataCite API (`api.datacite.org/dois/10.5281/zenodo.<id>`, public metadata; file sizes
are not in it). Verified from those descriptions:

| Record | Paper | ECF/EPF? |
|---|---|---|
| 14779026 | WASP-15b | Yes: folder `extraction_input_files`: "The extraction input / config files for Tiberius, Eureka r1, Eureka r2". Also `stage1_calibrated_image_files` (rateints / gainscalestep after Stage 1), `light_curves_and_models`, `stellar_spectra`. Each as `.tar.gz`. |
| 15097695 | TrES-4b | Yes: `extraction_input_files`, "The extraction input / config files for Tiberius, Eureka". Also stage 1 files, light curves, stellar spectra, transmission spectra. `.tar.gz`. |
| 18682265 | HAT-P-30b | Yes, with a caveat: lists `extraction_input_files` ("for Tiberius, Eureka"), but "Some of these outputs have not yet been uploaded ... Currently available are transmission_spectra (all), retrievals (petitRADTRANS only), and light_curves (Eureka only)." So the config files may not be uploaded (v1.0). `.zip`. |
| 15430203 | WASP-94Ab | No config files listed: retrievals, light curves, stellar spectra, transmission spectra. |
| 17092001 | KELT-7b | No config files listed: retrievals, light curves, stellar spectra, transmission spectra (Eureka!, ExoTiC-JEDI, Tiberius). |
| 18864528 | NGTS-2b | No config files listed; ExoTiC-JEDI and Tiberius products only (no Eureka!). |
| 23244472 | Ahrer 2026 / Kirk 2026 | No config files: posteriors and Eureka!/Tiberius R=100 and R=400 transmission spectra. |

- No ECF or EPF could be downloaded. `downloads/` holds only the arXiv text, the DataCite JSON, and the
  Eureka! `main` demo templates (below).
- Eureka! demo templates downloaded from GitHub (`kevin218/Eureka`, `main`, latest release v1.4 at fetch):
  `S1_nirx_template.ecf`, `S2_nirspec_fs_template.ecf`, `S2_nircam_wfss_template.ecf`,
  `S3_nirspec_fs_template.ecf`, `S3_nircam_wfss_template.ecf`, `S4_template.ecf`, `S5_template.ecf`,
  `S5_fit_par_template.epf`, `ecf.rst`. These are demo defaults, not the BOWIE-ALIGN values.
- Action for the user: download the three `extraction_input_files` archives from a machine that Zenodo
  does not block (WASP-15b, TrES-4b first). Those are the only primary ECF/EPF source.

## 8. Per-target ECF values in the papers

- No table of per-target aperture widths or ECF values in any paper (verified for Ahrer 2026, Kirk 2026,
  and the five individual papers). The values are scattered in the text and listed in section 3 above.
- Table 2 of each paper (Kirk 2026 WASP-17b, Meech, Ahrer, Claringbold) lists fitted white-light system
  parameters (T0, Rp/Rs, a/R*, i) per detector, not ECF settings.

## 9. Gaps the papers leave unstated

1. The Zenodo control files could not be read (access blocked). Everything below may be answered there.
2. Eureka! version for WASP-94Ab, HAT-P-30b, WASP-17b.
3. Bin edges and the rule that defines R=100 and R=400 in Eureka! (pixel counts are given only for
   Tiberius). Which Eureka! settings (`wave_input` or `nspecchan`) were used.
4. Integrations trimmed at the start of the observation (none stated; no `manual_clip`).
5. Whether the flat field was skipped in Stage 2.
6. Dispersion-pixel ranges for Eureka! (only TrES-4b), `src_pos_type`, `fittype`, `window_len`,
   `median_thresh`, `p5thresh`, `p7thresh`, Stage 3 `ff_outlier`.
7. Walkers and steps for WASP-15b, WASP-94Ab, WASP-17b; spectroscopic-fit sampler settings for HAT-P-30b;
   priors on Rp/Rs and the error term; convergence tests.
8. Error inflation for WASP-15b, WASP-94Ab, KELT-7b, HAT-P-30b.
9. White-light bands for Eureka! in WASP-15b, TrES-4b, HAT-P-30b, WASP-17b.
10. The limb-darkening treatment differs per target (fixed, u2 free, u1 free, both free). The papers give
    no reason except WASP-15b's note that it may cause ppm-level depth differences.
11. NGTS-2b: Ahrer 2026 and Kirk 2026 refer to "Eureka!" reductions for all seven targets (Ahrer 2026
    Figure 12 caption lists "NGTS-2b (Tiberius and Eureka!)"; Ahrer 2026 never mentions ExoTiC-JEDI). The
    NGTS-2b paper (Fairman 2026) uses ExoTiC-JEDI and Tiberius only, and its Zenodo record has no Eureka!
    products. Which spectrum is the "Eureka!" NGTS-2b spectrum is unresolved (inferred: ExoTiC-JEDI,
    relabelled; unverified).
12. Stage 1 `bias_smooth_length` for WASP-15b, KELT-7b (only "a smoothing filter"). WASP-94Ab "95" is
    ambiguous.
13. WASP-94Ab internal inconsistency: "fixed the second parameter, u1" next to "one limb-darkening
    parameter (u2)" free.
14. Treatment of NRS1/NRS2 depth offsets at the reduction level: not corrected in the spectra; handled as
    a retrieval offset parameter (Ahrer 2026).

## 10. Second question: homogeneous in-house reduction combined with published spectra

Short answer: the closest published precedent is Carter, May et al. 2024. It did NOT combine independent
reductions. It took published extracted spectral time series, refit white-light curves jointly, then
refit all spectroscopic light curves with Eureka! Stage 5 with common settings. Dubey et al. 2026 did the
opposite (no re-reduction, offsets in the retrieval).

Note: the task listed arXiv 2407.13994 for Carter & May. That ID is an unrelated machine-learning paper
(verified: its abstract is about interatomic potentials). The WASP-39b paper is arXiv 2407.13893
("A Benchmark JWST Near-Infrared Spectrum for the Exoplanet WASP-39b", title verified through the arXiv
API; only the PDF was read, as HTML is not available).

### Carter, May et al. 2024 (arXiv 2407.13893; read from PDF text)

- Starting point: published reductions, one per mode: "We begin our data analysis with the extracted
  spectral time series as reported in the initial data release publications ... we choose the
  supreme-SPOON reduction for NIRISS SOSS, the Eureka! reduction for NIRCam F210M+F322W2, the ExoTIC-JEDI
  [V2] reduction for NIRSpec G395H, and the FIREFLy reduction for NIRSpec PRISM."
- Why: "We note that while a single reduction pipeline may be desirable, fundamentally different reduction
  procedures are required between instrumental modes, and a 'jack of all trades' pipeline will not
  necessarily produce the most consistent results."
- Common system parameters: a joint fit of seven white-light curves (plus TESS, NGTS, radial velocities)
  with juliet. "To constrain the parameters for WASP-39b and its host star we perform a joint fit using
  juliet to the seven JWST white light curves". Spectroscopic fits then use "orbital parameters fixed to
  the best-fit values from the white light curve fitting."
- Common spectroscopic fit: "we fit the spectrophotometric light curves using the Eureka! package ... The
  systematic model consists of a first-order polynomial in time ... Limb-darkening is incorporated using a
  quadratic law, and limb-darkening parameters are fixed in each of the light curve fits with initial
  values taken from the ExoTIC-LD package using stellar parameters of [M/H]=0.0, Teff=5512, and
  log(g)=4.7 ... using 200 walkers, 1100 steps, and discarding the first 100 steps as a burn-in."
- Result: "the NIRSpec G395H and NIRISS SOSS spectra have a mean offset in their overlapping region of
  343 +- 16 ppm when using the initial spectra, and 138 +- 16 ppm when using the synthesized spectra."
- Caution: "Caution should be exercised when combining JWST spectra from different instruments without a
  uniform light curve analysis, particularly if those datasets have been analyzed by independent teams."
- Fixing limb darkening: "fixing limb-darkening parameters to models rather than fitting for these
  parameters at high resolution is necessary to improve consistency between spectra of the same dataset at
  different resolutions." (Verified.)
- Offsets remain: "Despite these synthesizing efforts, offsets are still present between the different
  modes", and "the application of uniform offsets during model fitting and interpretation may be
  necessary." They fit a uniform offset to the PRISM data (-177 ppm) in the retrieval.
- Offsets are unique to the data: "these offsets are unique to the spectra presented in this paper, and
  should not be interpreted as inherent offsets between JWST's instrumental modes." (Extended Data
  Table 2 note.)
- Consistency checks used: (1) common orbital parameters from a joint white-light fit; (2) same Eureka!
  Stage 5 settings; (3) mean offsets between overlapping spectra; (4) a retrieval offset term.

### Dubey et al. 2026 (arXiv 2611.26548)

- No re-reduction: "We did not uniformly re-reduce the raw time-series data. Instead, we homogenize the
  atmospheric retrieval step by applying a common retrieval framework to the published spectra ... The
  input spectra may therefore retain differences in light-curve extraction, systematics correction,
  stellar-contamination treatment, wavelength binning, and inter-mode offset assumptions."
- Offsets: "When multiple instruments or observing modes were combined, relative offset parameters were
  included where required to account for constant baseline differences between datasets. These offsets
  cannot remove all wavelength-dependent reduction-level systematics". (Supplementary prior table lists a
  "Dataset offset" with prior U(-500, 500); the unit is not in the extracted text, ppm inferred.)
- Dropping tensioned data: for WASP-39b they use "NIRISS SOSS, NIRSpec G395H, and MIRI" and exclude
  NIRCam F322W2 and PRISM; for WASP-107b they "omit the MIRI measurements from the final population-level
  retrieval" because chi2 rose from 1.60 to 2.59. They note "NIRCam/F322W2 and NIRSpec/G395H show a known
  mode-to-mode offset in their overlap (Carter et al., 2024)".
- No system-parameter harmonisation or white-light-depth comparison is described (verified by reading the
  sample-selection and likelihood sections; the likelihood has no error-inflation or jitter term).

### Within BOWIE-ALIGN (relevant to NRS1/NRS2 and across reductions)

- Ahrer 2026: a NRS1/NRS2 offset is a free retrieval parameter, kept for all planets for consistency:
  "Our results are based on the retrievals which include an offset between NRS1 and NRS2 for all planets,
  to be consistent across the sample." Offsets > 50 ppm are favoured (Delta lnZ > 2) for several targets.
- WASP-15b, section 8.1.1: swapping Stage 1 outputs between pipelines and fixing the system parameters to
  the other pipeline were both tried. Neither removed the NRS2 slope. This is the only in-survey test of
  "fix system parameters to common values", and it was inconclusive.
- Kirk 2026 uses Eureka! and Tiberius to show that colour-colour conclusions do not depend on the
  reduction (Appendix D).
