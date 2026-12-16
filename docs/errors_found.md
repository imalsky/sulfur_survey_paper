# Errors found

Errors met while building the survey's reductions: in published reductions, in Eureka!, and in our own work.
Each entry says what is wrong, how big it is, and whether it changes a result. Numbers are tagged [M] measured,
[E] estimated or [I] inferred. The evidence is in `docs/records/reduction_check_results.md` under the heading named.

| # | Where | Error | Size | Changes a result? |
| --- | --- | --- | --- | --- |
| 1 | Published WASP-15b spectrum (Eureka!) | Cosmic rays not flagged in the last third of the visit | NRS2 about 70 ppm too deep, with a false slope; NRS1 at least 27 ppm | Theirs: details, not the headline. Ours: no |
| 2 | Published WASP-15b spectrum (Eureka!) | Two hot pixels not removed | Two bins about 70 ppm low | Theirs: two bins. Ours: no |
| 3 | Published WASP-15b files | The control files are not the ones that made the products | 21 to 27 ppm, only through error 1 | No |
| 4 | Published TOI-1130b table | Errors carry no inflation | Errors 1.38 times too small | Theirs: no (their fit inflates them). A reader of the table: yes |
| 5 | Eureka! 1.4 and earlier | Gain map cut one pixel off | Up to 450 ppm in one bin | Ours: yes, before the repair |
| 6 | Eureka! 1.4 | Outlier test on the median frame does nothing | Up to 630 ppm in one bin | Ours: yes, before the repair |
| 7 | Eureka! 1.4 | Whole-frame background option returns NaN | The run cannot be used | No: the survey does not use the option |
| 8 | The jwst cosmic-ray step at a high threshold | How many hits it flags depends on the length of each archive file; at threshold 15 it flags few or none | Cause of error 1; in ours being measured | Theirs: yes (error 1). Ours: open, one rule to choose |
| 9 | Our first six reductions | Two outlier bins, from errors 5 and 6 | 3.8 and 5.8 sigma | Yes: all six are reduced again |
| 10 | Our retrieval check | The cold spot-check used too few rows | Its noise was 0.22 sigma against a 0.1 limit | It failed one run for no reason. Larger now, but a review finds it still too noisy on WASP-39b: open |

## 1. Published WASP-15b spectrum: cosmic rays left in the baseline after the transit

- **Who:** Kirk et al. 2025 (arXiv:2410.08116), the Eureka! reduction, Zenodo 14779026.
- **What:** their detector images have no cosmic-ray flags in the last 165 of 685 integrations, on both
  detectors. Earlier integrations have 0.3 % of pixels flagged [M]. Those 165 integrations are the whole baseline
  after the transit.
- **Proof:** over those integrations their images hold 1574 ppm more flux in the aperture than ours, and
  1565 ppm of it sits in the 0.39 % of pixels that our cosmic-ray step flags [M]. With our cosmic-ray step
  switched off for the same data, our light curves match theirs after the transit to 8 +- 8 ppm [M].
- **Cause (found):** the pipeline's cosmic-ray step clips each pixel across the integrations of one file, using
  a scatter that holds the hit itself. So a hit can never stand more than about the square root of the number of
  integrations above it. With their threshold of 15 and a last file of 165 integrations, no hit can be flagged
  at all [M, `sigclip_limit.log`: the limit is 40 times the noise at 260 integrations, and infinite at 165].
  Their files say threshold 10 for NRS2, which would still flag hits; its images have none, so NRS2 was
  probably run at 15 too [I].
- **How big:**
  - The extraction removes most of the extra flux. What is left makes their baseline after the transit too
    bright by 148 +- 15 ppm on NRS2 and 53 +- 4 ppm on NRS1 [M].
  - Their NRS2 depths are 72 ppm too deep in the mean, about 1 of their error bars per bin and 0.8 % of the
    depth [M, full Eureka! fit]. The excess grows to the red: a false slope of about 70 ppm per um across NRS2
    [M, least-squares fit].
  - Their NRS1 depths are at least 27 ppm too deep [M, least-squares fit]. This is a lower bound: our NRS1
    reference carried part of the same defect (error 8) and is being redone.
  - So NRS2 sits up to about 45 ppm too high against NRS1.
- **Does it change their results?** The paper already saw the symptom and could not explain it: a 38 ppm offset
  and a slope on NRS2 between its Eureka! and Tiberius spectra, and a detector offset of 52 +22/-21 ppm preferred
  at more than 3 sigma in its retrieval on the Eureka! spectrum. With that offset fitted, its C/O on the Eureka!
  spectrum moves from 0.57 to 0.38 and its metallicity from 41 to 32 times solar; the paper calls neither change
  significant, and states that its conclusion (metallicity above solar, C/O solar or below) holds on both
  reductions. So the headline stands; the offset, the slope and the C/O shift on the Eureka! spectrum are what
  the error explains [I].
- **Does it change ours?** No. We reduce from the raw data with one processing for the whole visit. Against
  their spectrum ours then has an offset of -61 ppm on NRS2, and passes the pass bar (median 0.31 sigma after
  the offset, limit 0.5) [M].
- **Is it in other published spectra?** Not in the two we could test. TrES-4b's published images, from the same
  team, are flagged evenly in all files [M]. HAT-P-30b's published light curves mask 1 point of 56,425, and our
  reduction from raw data matches that spectrum to 13 and 11 ppm [M].
- Evidence: "WASP-15b baseline, first rung" and "second rung"; `records/reduction_checks/baseline_w15/`.

## 2. Published WASP-15b spectrum: two hot pixels left in

- **What:** two detector columns on NRS1 hold a hot pixel that no flag marks. Their own depths are 6398 and
  6659 ppm, against 8754 +- 413 ppm for the columns around them [M].
- **How big:** the bins 3.578-3.614 um and 2.846-2.875 um are about 70 ppm low, 1.6 and 1.0 of the published
  error [M].
- **Changes a result?** Two bins of their spectrum. Ours: no; our repair of error 6 removes both.

## 3. Published WASP-15b files: the control files did not make the products

- **What:** the record's files and the paper say a 5 sigma clip of the light curves. The published light
  curves were clipped at 3 sigma with a box of 5: this reproduces 289 of their 304 masked points on NRS1 and 378
  of 409 on NRS2 [M]. The NRS2 file also switches on a second clip that the products do not show. The paper says
  the second limb-darkening coefficient is free in all fits; on NRS2 it is fixed [M].
- **How big:** the 3 sigma clip against 5 sigma moves the mean depth by 21 to 27 ppm, but only because of
  error 1. With cosmic rays flagged, the two clips agree to 3 ppm [M].
- **Changes a result?** No. It cost us time: the spectrum could not be reproduced from the files as written.

## 4. Published TOI-1130b table: errors with no inflation

- **Who:** Barat et al. 2026 (arXiv:2605.02036).
- **What:** the tabulated errors are the fitted ones. Their own retrieval has a reduced chi-square of 1.9 on
  them and 1.01 once it fits an inflation, so the errors are about 1.38 times too small [M].
- **Changes a result?** Theirs: no. Anyone who fits the table as it stands: yes, the fit is over-confident. Our
  own errors carry the multiplier (1.38 and 1.45) [M].

## 5. Eureka! 1.4: the gain map is cut one pixel off

- **What:** Eureka! cuts the gain map one row and one column away from the science frame. A good pixel then
  gets its neighbour's gain. The same code is in v0.10 and in the version the WASP-15b and KELT-7b papers used
  [M]. The developers removed it after release 1.4 (their issue 901).
- **How big:** it matters where the neighbour is a bad pixel. On WASP-166b two pixels on the trace peak read
  563 and 591 electrons against about 37,000 around them, in a bin that was 447 ppm too deep (5.8 sigma) [M].
- **Changes a result?** Ours: yes, in the first reductions. The driver now hands Eureka! the map cut correctly.

## 6. Eureka! 1.4: the outlier test on the median frame does nothing

- **What:** the test that should remove hot pixels from the extraction profile changes no pixel, because a
  masked pixel turns its row's statistics into NaN [M]. The developers know it (their issue 903).
- **How big:** an unflagged hot pixel stays in the extraction. On HAT-P-12b one column read 14,729 ppm against
  about 19,500 ppm around it, and its bin was 628 ppm too shallow (3.8 sigma) [M]. Error 2 is the same effect.
- **Changes a result?** Ours: yes, in the first reductions. The driver repairs it. The repair is only safe with
  error 5 repaired too: alone, it made three columns 23 to 39 % noisier [M].

## 7. Eureka! 1.4: the whole-frame background option returns NaN

- **What:** with `bg_deg` below 0 the background is the median of the masked pixels, which is NaN [M]. The
  WASP-15b record's NRS2 file uses this option, so it cannot run in 1.4 as written.
- **Changes a result?** No. The survey uses `bg_deg 0`.

## 8. The cosmic-ray step depends on how the archive cuts the visit into files

- **What:** the cause of error 1. For a file of 100 integrations or more, the jwst cosmic-ray step clips each
  pixel across the integrations of that file, with a scatter that holds the hit itself. The smallest hit it can
  flag is then set by the threshold and by the file length [M, `sigclip_limit.log`, checked against the
  library call]:
  - threshold 15: 40 times the noise at 260 integrations, 93 at 230, 225 at 225, and nothing at 223 or fewer;
  - threshold 10: 13 to 16 times the noise at 165 to 260 integrations, 24 at 120, 100 at 100;
  - threshold 6 or lower: close to the threshold.
- **Seen in our own run:** rung 1 used the WASP-15b record's threshold of 15 on NRS1, on today's archive files
  of 230, 230 and 225 integrations. It flags 0.0023, 0.0023 and 0.0014 of pixels, with the step at the file
  boundary. With the step's other method (each ramp tested alone; 44 groups a ramp) it flags 0.0051 in the first
  file and 0.0051 in the last, as often on the trace as off it [M, `jump_method.log`]. At threshold 10 (NRS2)
  the three files agree at 0.0039 [M].
- **How big:** on WASP-15b the other method on every file moves the mean NRS1 depth by 6 ppm (threshold 15:
  -26.6 against -32.8 ppm from the published spectrum) and the mean NRS2 depth by 0.3 ppm (threshold 10: -75.8
  against -76.1), with one fit recipe on both [M, `rung1_depths.log`, `rung1_twopoint_depths.log`]. So at
  threshold 10 and files of 225 integrations or more the two methods agree; the defect at 15 is worth 6 ppm.
- **Who else:** of the 60 published Stage 1 control files on disk, three set 15 (WASP-15b NRS1, and two for
  WASP-17b MIRI); the rest set 4 to 10 or skip the step [M]. TrES-4b and HAT-P-30b, from the same team, set 10
  and are flagged evenly, as the limit predicts [M]. The same call is in jwst 1.12.2 and 2.0.1 [M, code read].
- **Changes a result?** Theirs: it is the cause of error 1. Ours: no survey reduction is final. Our template
  sets 10, where the defect is small for files of 165 integrations or more and grows below that. The survey
  needs one rule that does not depend on the file length.
- **The survey's files:** they hold from 76 to 5827 integrations each [M, the archive's keywords,
  `records/reduction_checks/nints_per_file/nints_per_file.csv`]. Four visits have files under 100, where the
  step uses its other method: WASP-39b F322W2 (92), HAT-P-12b SOSS (84-86), WASP-96b G395H (76) and WASP-96b
  SOSS (92-96). Three more are under 150: WASP-39b SOSS (134), HAT-P-12b MIRI (116) and WASP-80b F444W (106).
  So with the pipeline's defaults the survey would mix two methods, and at threshold 10 the smallest hit
  flagged would differ by visit.
- **Settled:** WASP-15b was reduced with its 685 integrations cut into files four ways (230/230/225, 343/342,
  five of 137, nine of 76), under sigma clipping at 6 and 10 and the two-point method at 10
  [M, `records/reduction_checks/baseline_w15/recut_compare.log`, `recut_flags.log`, `recut_repair_arm.log`].
  - With Eureka! as shipped, two NRS1 bins moved with the cut: 2.861 um by +59 ppm (1.1 sigma; sigma clipping
    at 6, nine files) and 2.977 um by -122 ppm (2.6 sigma; two-point, two files). Both sit on unflagged hot
    pixels. With the survey's two repairs (errors 5 and 6) they move by -2 and -2 ppm, and no bin moves by more
    than 0.06 sigma. So the cut dependence was error 6, not the cosmic-ray rule.
  - Every other bin of every rule and cut agrees with the archive's cut within 0.16 sigma. The mean depth
    agrees within 1.6 ppm, but for the case that holds the 2.977 um bin (-4.5 ppm). The three rules give the
    same mean depth within 1 ppm.
  - **The rule taken:** the jwst step as it is released (sigma clipping across integrations for a file of 100
    integrations or more, the two-point method below that), at threshold 6 for NIRSpec. At 6 the smallest hit
    flagged is 6.0 to 7.5 times the noise for every file length; at 10 it is 19 at 137 integrations and 100
    at 100. The outside review recommended the same rule (`docs/reviews/jump_rule_review.md`).
  - The other modes take their threshold with their own baseline.

## 9. Our first six reductions: two outlier bins

- **What:** HAT-P-12b at 4.160-4.180 um (-3.8 sigma against Crouzet et al. 2025) and WASP-166b at
  3.465-3.483 um (+5.8 sigma against Mayo et al. 2025), from errors 5 and 6 and from bad columns that Mayo et
  al. masked by hand [M].
- **Changes a result?** Yes. All six reductions made before the repairs are stale and are reduced again. With
  the repairs and the automatic column rule the two bins read 18,684 +- 104 ppm (published 18,811 +- 133) and
  2861 +- 49 ppm (published 2857 +- 56) [M].

## 10. Our retrieval: the cold spot-check used too few rows

- **What:** the end-of-run check solved 200 posterior rows from a cold start. On WASP-39b one row with two
  valid chemistry states moved the S/O bound by 0.5 sigma and failed the run; without it the shift was 0.00.
  The check's own noise was 0.22 sigma against its 0.1 limit [M, vulcan-retrieval notes "Survey: wasp39b_all"].
- **Changes a result?** No reported number. The check now solves a full batch, about 1484 rows.
- **Not closed:** a simulation on the WASP-39b posterior with no real bias gives a worst shift of 0.13 sigma
  (median) and a pass chance of 0.22 at the 0.1 limit [E,
  `records/retrieval_method_checks/pre_final_review/spot_sim_dups.out`]. It rests on one row in 152 that fits
  much better cold. So a final run of a hard planet may stop on the check's own noise. A full-batch check of
  the saved posterior would measure this.

## Not explained yet (not known to be errors)

- **WASP-39b MIRI past 10 um** (Powell et al. 2024): the published Eureka! spectrum drops there. The paper's own
  model fits its Tiberius spectrum at chi-square 14.7 for 28 bins and the Eureka! one at 45.4. The survey fits
  MIRI from 5.0 to 10.0 um only.
- **WASP-96b:** our depths are 48 ppm (NRS1) and 124 ppm (NRS2) above the published exoTEDRF table. The paper's
  own two reductions differ by more than our pass bar allows (error ratios 1.45 and 1.60).
- **WASP-166b:** +38 ppm against Mayo et al. 2025, a constant. About 26 ppm is explained: we hold the orbit of
  our own white-light fit, and they hold a literature orbit (+18.5 ppm); our Stage 1 (+4.8 ppm); their recipe
  run here (+2.4 ppm). About 12 ppm is left, in the limb-darkening and decorrelation choices. It changes no
  result: each fit has a free offset per group.
- **Steps at file boundaries:** cutting one visit into files another way changes the summed light curve by
  steps of 6 to 27 ppm at the file boundaries, 3 to 8 times the steps away from them, under every cosmic-ray
  rule (WASP-15b, Eureka! as shipped) [M, `recut_compare.log`]. The mean depth moves by under 2 ppm. The stage
  that makes them is not found.
- **Eureka! limb-darkening bands:** on a bin grid with gaps, Eureka! 1.4 takes the band of each bin from its
  lower edge to the next bin's lower edge (read in `generate_LD.py`), so the bin before a gap gets coefficients
  for the bin and the gap. The driver refuses a science grid with a gap, so no science spectrum is touched. The
  comparison pass on published bins can have gaps (WASP-96b: 75 of 86 bins). An outside review measured it on
  TOI-1130b: one NRS2 bin's band is 7.8 % too wide, and the depth moves by at most 0.02 ppm (NRS1) and 0.43 ppm
  (NRS2) [`docs/reviews/fix_commits_review.md`]. It changes no result.
- **Cosmic-ray flags can depend on the CPU count:** the jwst jump step cuts the detector into one row slice per
  core, and two rules act within a slice only (read in stcal 1.22.0 by an outside review, which made a synthetic
  ramp flag 0 or 384 pixels at 32 or 18 slices). On real data it has made no difference so far: all 14 arrays of
  WASP-15b NRS1's Stage 3 spectra are identical at 32 and 18 cores [M]. The core count of each run is in its
  saved control files. Until the count is fixed in the driver, each visit's count is stated with its result.
