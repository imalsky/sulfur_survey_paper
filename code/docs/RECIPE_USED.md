# Settings of the in-house reductions (Eureka! 1.4, jwst 2.0.1, CRDS pmap 1535)

The tables below are the HAT-P-30b known-answer reduction; the survey targets (`queue.sh`) use the same
settings for G395H with the changes in "Survey reductions" at the end, which also holds the G395M table.

Paths in this file: a bare file name is in this folder; other paths start at the paper folder's root.

Source key: R = `docs/records/recipe_notes.md` (BOWIE-ALIGN HAT-P-30b paper, section 3.1),
D = Eureka! demo template default
(the template in `templates/` is the Eureka! demo file with only the listed keys changed),
C = my choice where docs/records/recipe_notes.md and the demo give no value, P = per-target table (`targets.toml`).
U = a fix that Eureka! made after release 1.4, applied here to 1.4 by `reduce.py`,
F = a value on which every published BOWIE-ALIGN control file agrees (HAT-P-30b, WASP-15b, TrES-4b),
B = the control files of the baseline reduction (WASP-15b, Zenodo record 14779026); where its NRS1 and NRS2 files
differ, the NRS1 value, used for both detectors,
T = our value, kept where a test shows the baseline's value defective; the test is named.
The tests are in `docs/records/reduction_check_results.md` ("Setting steps on WASP-15b" unless another entry is named).
`records/reduction_checks/baseline_w15/resolved_settings.log` lists the Stage 1-4 settings that still differ from
the baseline after Eureka!'s defaults. It does not compare the stellar parameters, the wavelength limits or the
column list (`stellar_step.log` beside it measures the first: a constant 7 ppm on WASP-15b).

## Stage 1 (per detector, start from uncal)

| Setting | Value | Source |
|---|---|---|
| jump_rejection_threshold | 6.0 | T. The baseline's NRS1 file has 15 and its NRS2 file 10; its images lack cosmic-ray flags in the last 165 integrations ("WASP-15b baseline", `docs/errors_found.md`) |
| bias_correction / bias_group / bias_smooth_length | smooth / 1 / 30 | R "group 1, smooth, window length of 30 pixels" (Eureka! applies it across integrations) |
| grouplevel_bg, bg_deg | True, 0 | R "group-level column-by-column background subtraction"; zero-order from sibling BOWIE-ALIGN papers |
| p3thresh, bg_method | 3, median | B (the NRS2 file has 5: 21 ppm rms on NRS2 bins) |
| masktrace, expand_mask | True, 8 | B. 10 moves NRS2 bins by 26 ppm rms and raises the scatter by 1 % |
| bg_y1, bg_y2 | 16, 16 | B. Eureka! ignores both when the trace is masked |
| window_len | 11 | D |
| ignore_low | 600 (NRS1), none (NRS2) | B for NRS1; T for NRS2: 600 holds the trace mask at its column-600 position over columns that hold light there ("The four settings adopted from the published control files", arm `ignlow`) |
| maximum_cores | `ncpu` of `targets.toml` (18 in the current run, 32 before) | machine limit; it can change cosmic-ray flags, see `errors_found.md` "Not explained yet" |
| everything else (saturation, refpix, linearity, dark, ramp fit OLS_C, gain scale) | | D |
| jwst and CRDS | jwst 2.0.1, context pmap 1535 (current at run time) | installed environment; the paper used jwst 1.12.2, pmap 1253 |

## Stage 2

| Setting | Value | Source |
|---|---|---|
| skip_photom | True | R "we skip the photom_step" |
| skip_flat_field, skip_extract_1d | True | D (docs/records/recipe_notes.md: flat field unstated) |
| skip_wavecorr | False | F. It changes no bit of the HAT-P-30b spectrum |
| slit_y_low, slit_y_high | None, None | B. The cut-out is the whole 32-row subarray |

## Stage 3

| Setting | Value | Source |
|---|---|---|
| Extraction | optimal (Horne), curvature correct | R, D |
| spec_hw | 4 | R "aperture half-width of 4 pixels" |
| bg_hw | 8 | B (the HAT-P-30b NRS2 file has 10) |
| bg_deg | 0 | B (the NRS2 file has -1, which returns NaN in Eureka! 1.4; 0 lowers the NRS2 scatter by 3 %) |
| bg_thresh, p3thresh | [5,5], 5 | R "5-sigma threshold ... along both the time and spatial axes" |
| bg_method | median | C (R says "5-sigma"; demo is mean; sibling papers say "x median") |
| xwindow | [600, 2040] NRS1, [5, 2040] NRS2 | B for NRS2 and the end column. NRS1 starts at 600, as in the HAT-P-30b file: the baseline's [5, 2040] adds columns with no light |
| ywindow | [1, 30] | B |
| src_pos_type, fittype, median_thresh, window_len, p5thresh, p7thresh, ff_outlier | gaussian, meddata, 5, 20, 10, 60, False | B. Eureka! does not use `p5thresh` with `meddata` |
| Gain map | cut at `SUBSTRT_science - SUBSTRT_gain`: `reduce.py` repairs Eureka! 1.4's cut when Stage 3 starts (`repair_gain_map_cut`) | U. Eureka! 1.4 adds 1 to both starts, so the map lands one row and one column off and a good pixel gets its neighbour's gain. Eureka! removed the `+ 1` after 1.4 (its issue 901), and jwst's `reffile_utils.get_subarray_model` uses the plain difference. Evidence: `docs/records/reduction_check_results.md` "Bad pixels in the extraction" |
| Median-frame outlier test (`median_thresh` 5, `window_len` 20, five passes) | runs on every row: `reduce.py` repairs Eureka!'s clip call when Stage 3 starts (`repair_median_frame_clip`) | C. As shipped (Eureka! 0.10 to 1.4 and its main branch) the call clips each row with `np.ma.median` and `np.ma.std`; astropy hands them NaN at masked pixels, every NIRSpec row holds a masked pixel, so the test changes no pixel and an unflagged hot pixel stays in the extraction profile. Eureka!'s issue 903 reports the same and proposes this change; its developers keep the shipped statistics as their default. Crouzet et al. 2025 find bad pixels the same way (a running median along rows). Evidence: the same record |

## Stage 4

| Setting | Value | Source |
|---|---|---|
| Bins | the 30 (NRS1) and 31 (NRS2) published R=100 bin edges, via `wave_input`; the last NRS2 bin (5.154-5.205 um) is under half covered and is dropped, which leaves 30 | task; docs/records/recipe_notes.md gap 3 |
| White-light band | 2.763-3.724 um (NRS1), 3.824-5.154 um (NRS2) = extreme edges of the kept bins | C (docs/records/recipe_notes.md gap 9) |
| clip_binned, sigma, box_width | True, 5, 5 | sigma: T (the baseline's products show 3 sigma, which patches its missing cosmic-ray flags); box: B, as in its products |
| maxiters, boundary, fill_value | 10, fill, mask | B |
| mad_sigma, mad_box_width | 7, 21 | T, the column rule: Eureka! 1.4's defaults. The baseline's Eureka! has no column test ("Bad detector columns") |
| mask_columns | each column with a pixel flagged DO_NOT_USE in every integration within one row of the trace, and the column on each side; `reduce.py` lists them from the Stage 2 files when Stage 3 ends (`static_dq_columns`) and saves the list in the Stage 3 record. The trace row of a column is its brightest row, smoothed by a running median over 21 columns (mirrored at the window edges) | T, the column rule. No column is masked by hand |
| Limb darkening | ExoTiC-LD, Stagger 3D grid, quadratic | R |
| Teff, logg, [Fe/H] | 6304 K, 4.36, 0.13 | P (pscomppars; equals paper Table 1) |
| minmu | 0.1 | B (its files leave the key out; the code default). With 0.1 the HAT-P-30b spectrum sits +1 and +6 ppm from the published one |
| ExoTiC-LD grid point | nearest grid point (Teff 6500, logg 4.5, [M/H] 0.0) | ExoTiC-LD default `nearest` |

## Stage 5

| Setting | Value | Source |
|---|---|---|
| Fit | emcee, `lsq_first True`, batman_tr + polynomial | R |
| Systematics | c0 (offset) + c1 (slope in time), Normal priors N(1, 0.05) and N(0, 0.01) | R for form; F for the priors |
| lsq_tol | 1e-6 | F |
| White-light free | rp, t0, a/R*, inc, c0, c1 | R |
| Fixed | period 2.8106 d, e = 0, omega = 90 deg | R |
| Spectroscopic | a/R*, inc, t0 fixed to that detector's white-light median (`white_fixed`); rp, c0, c1 free | R |
| Limb darkening | both u1, u2 fixed to the Stage 4 values per bin | R |
| Error term | none (no scatter_mult) in the HAT-P-30b run | R "three free parameters"; the survey adds one (see "Survey reductions") |
| Prior on Rp/R*, white and spectroscopic fits | Normal, N(catalogue Rp/R*, 0.01) | F for the form and width; C for the centre (the files hold a rounded catalogue value) |
| Priors on the orbit in the white-light fit | uniform; bounds in "Survey reductions" | C |
| Starting values | pscomppars: P, T0, a/R*, inc, Rp/Rs | P |
| Walkers, steps, burn-in | 50, 3000, 1000, for white and spectroscopic fits | R for white; C for spectroscopic (docs/records/recipe_notes.md gap 7) |
| ncpu (emcee) | 1 | C (a 32-process pool ran at the same speed, about 30 steps/s) |

## Wall time and disk

Two detectors, CPUs 24-55. Stage 1 and 2 are the jwst pipeline with 32 worker processes. Stage 5 of the two
detectors ran at the same time (one process each). Disk is the size of the target folder, sampled every 20 s
(the stage-end value is in `HAT-P-30b/stage_log.jsonl`); it includes the 5.9 GB of uncal files. Not in it: CRDS cache
168 MB (/scratch), ExoTiC-LD data 17 MB.

| Stage | NRS1 wall | NRS2 wall | Peak disk (target folder) |
|---|---|---|---|
| Download (6.3 GB, MAST) | about 12 min (13:58-14:06) | | 6.3 GB |
| 1 | 9.7 min | 8.7 min | 10.0 GB (NRS2) |
| 2 | 0.3 min | 0.3 min | 11.2 GB |
| 3 | 0.7 min | 0.9 min | 11.3 GB |
| 4 | 0.6 min | 0.5 min | 11.5 GB |
| 5 (white + 30 or 31 bins) | 66 min | 67 min | 11.8 GB (overall peak) |

One NRS1 Stage 5 start with a 32-process pool was stopped after 6 channels (about 17 min) and restarted with one
process. Its log is `HAT-P-30b/run_nrs1_s5_pool32_aborted.log`.

## Survey reductions (queue.sh, phase 1)

Sources as above, plus M = maintainer decision. Changes from the HAT-P-30b run, for G395H and G395M alike:

| Setting | Value | Source |
|---|---|---|
| Visits | one transit each: WASP-39b 1366/3, HAT-P-26b 1312/3, TOI-1130b 3385/2, WASP-96b 4082/1, HAT-P-30b 3838/5, WASP-15b 3838/4, WASP-94Ab 3154/1, NGTS-2b 3838/3 (G395H); HAT-P-12b 1281/2, WASP-166b 2062/3 (G395M, NRS1 only). WASP-127b 2437/1 is still a target but is not in the sample or the queue | M; `manifest.csv` holds the phase check and the visits refused |
| System and stellar parameters | pscomppars (P, T0, a/R*, i, Rp/R*, Teff, log g, [Fe/H]); T14 from the archive pl_trandur | P |
| CRDS context | pinned to jwst_1535.pmap | C (same as HAT-P-30b) |
| Error term | `scatter_mult` free per light curve, Normal N(1.1, 1), start 1.1 (F), in the white and every spectroscopic fit | M; as records/reduction_checks/HAT-P-30b_checks/test1_error_multiplier (0.25/0.32 sigma from the published spectrum). The published WASP-15b and TrES-4b fit files also have it free (`records/reduction_recipe_notes/public_control_files/bowie_align_settings.log`) |
| Orbit | each detector fitted alone, as BOWIE-ALIGN: Eureka!'s own white-light fit (`white_fixed` on t0, a/R*, i) on the Stage 4 science light curve, run by `white_fit.py` with every channel skipped; Rp/R*, c0, c1, scatter_mult free; LD fixed to the Stage 4 white values; `lsq_first`, then emcee 50 walkers, 3000 steps, 1000 burn-in | M (per detector, per visit); R (fit and chain) |
| Tilt events | listed per visit in `targets.toml` (`tilt_events`: the first affected integration, the number of integrations removed, and the source). So far WASP-39b 1366/3: Alderson et al. 2023 report the event and their Eureka! fit removes "the three integrations during the tilt event"; they give no integration number, and 270 is where this reduction's white light curve drops, so integrations 270-272 are removed (`manual_clip`). Each event is a flux step from its first integration on (`step`, free, uniform +-0.1). `steptime` is fixed there: with the event's integrations removed, any step time inside them gives the same model, so fitting it (as the KELT-7b paper does, without a clip) would change nothing. Before the fit, the Stage 3 trace width (`centroid_sy`) of each detector is screened: with M_k the median of the k-th block of 15 integrations from a candidate (M_-1 ends there), step = 1.5 (M_0 - M_-1) - 0.5 (M_1 - M_-2), significance = abs(step) / (sigma_pt sqrt(5/15)). A step above 8 that is not listed stops the target (WASP-39b NRS1: 12.1; largest on the seven visits with no reported event: 6.2). The width does not see every event: the listed WASP-39b event scores 3.3 on NRS2. So after the fit the same statistic is run on the white-light residuals (data less model), and a step above 10 stops the target (WASP-39b with its step fitted: 3.4 and 3.9; with the step left out of the model: 36.8 and 22.7)  The screens only stop a visit and do not show that it has no event: they do not see the first and last 30 integrations, a step under about 800 ppm, or a listed integration that is a few integrations off (`docs/reviews/reduction_reviews.md`). Eureka!'s white-light figures of every visit are looked at as well | M (follow the paper); C (the two screens, their limits, the +-0.1 step prior) |
| Tilt events in spectroscopic fits | `run_myfuncs [batman_tr,polynomial,step]`, `steptimeN` fixed at the first listed integration, `stepN` free per channel, uniform +-0.1, the same integrations removed | M |
| Spectroscopic fits | a/R*, i, t0 `fixed` to that detector's white-light medians (`orbit.json`); rp, c0, c1, scatter_mult free; LD fixed | R |
| Orbit priors | a/R* uniform 0.6-1.4 x catalogue; i uniform 75-90 deg; t0 uniform over the data span less T14/4 at each end (about +-2.5 h or more around the visit centre: wide enough for TOI-1130b's TTVs) | C |
| t0 start | catalogue ephemeris; TOI-1130b from its MAST x1dints (2460543.0656 BJD_TDB; `ephem_check/`), because the catalogue ephemeris misses this visit by 44 h | C |
| Guards on the white-light fit | Rp/R* within 30 % of the catalogue, a/R* and t0 off their prior bounds, kept chain at least 20 integrated autocorrelation times long by emcee's estimate, else the target fails (the estimate saturates: a chain that does not mix at all still scores 9.5, so the floor is twice that; measured: about 30 for white-light fits, 37-45 for channels). `compare.py` applies the chain floor to every channel | C |
| Bins, G395H | the HAT-P-30b published R100 edges (30 NRS1, 31 NRS2) for every planet; the last NRS2 bin is dropped by the coverage rule | M |
| Bins, G395M | constant R = 100 (edge ratio 201/199) from 2.88 um: 58 bins to 5.144 um | M (R = 100), C (range) |
| Pass-bar grid | Stage 4-5 run a second time on the published spectrum's own bin edges; bins less than half covered are dropped | C (exact bin match) |
| Pass bar | per detector after one weighted constant depth offset: median abs(diff)/sigma < 0.5, under 5 % of bins beyond 2 sigma, median error ratio (ours/published) in [0.7, 1.4]; sigma = quadrature sum of both errors; the residual's slope against wavelength is reported. A failed group makes compare.py exit non-zero, so the target is marked failed, not done | M |
| Stage 5 parallel | channels dealt round-robin to 32 single-CPU processes (CPUs 24-55), each a Eureka! run with `skip_channels`, numpy seed 1000 + process | C |
| Clean-up | uncal, Stage 1 and Stage 2 output deleted once Stage 3 of every detector succeeded | M |
| Resume at Stage 4 | only when the newest Stage 3 run of every detector holds the `STAGE3_COMPLETE` file reduce.py writes when Stage 3 finishes; Stage 4 also refuses a newest Stage 3 run without it. Earlier Stage 4-5, orbit and compare products move to `superseded_<time>/`; a failed move fails the target. Stage 5 refuses to run over an existing Stage 5 folder, and compare.py refuses Stage 5 files older than orbit.json | C |

### G395M (NRS1 only)

Detector columns from the jwst 2.0.1 WCS of 1281 obs 2: the S1600A1 box starts at column 750 (2.85 um);
2.88 um falls on column 766 and 5.17 um on column 2040.

| Setting | Value | Source |
|---|---|---|
| Stage 1: jump threshold, bias (smooth, group 1, 30), group-level background (deg 0, median, 3 sigma), trace mask 8 px | as G395H | B, T |
| Stage 1: ignore_low | 766 (first column with light) | C |
| Stage 1: window_len, ramp fit and other steps | as G395H | D |
| Stage 2: skip_photom | True | R |
| Stage 2: skip_flat_field True, skip_wavecorr False | as G395H | D; F |
| Stage 3: optimal extraction, curvature correct, spec_hw 4, bg_deg 0, bg_thresh [5,5], p3thresh 5 | as G395H | R |
| Stage 3: bg_hw | 8 (the G395H NRS1 value) | C |
| Stage 3: xwindow | [766, 2040] | C (start); the G395H end column |
| Stage 3: ywindow | [1, 30] | B (as G395H) |
| Stage 3: bg_method median; src_pos_type, fittype, median_thresh, window_len, p5thresh, p7thresh | as G395H | C; D |
| Stage 4: bins | constant R = 100, 2.88-5.144 um, 58 bins | M, C (range) |
| Stage 4: white-light band | 2.88-5.144 um (the grid's outer edges) | C |
| Stage 4: clip_binned 5 sigma, box 5; mad_sigma 7, box 21; mask_columns | as G395H | B, T |
| Stage 4: LD | ExoTiC-LD Stagger quadratic, minmu 0.1, mode JWST_NIRSpec_G395M | R; B (minmu) |
| Stage 5 | as G395H (above) | R, M, C |

C choices for G395M: ignore_low 766, bg_hw 8, the window start at column 766, bg_method median, the
2.88-5.144 um range of the R = 100 grid, the white-light band.
