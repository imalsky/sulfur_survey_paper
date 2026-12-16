# Reduction results

The numbers behind methods.md "Results so far". Paths are from the paper folder's top. A short path in brackets, such as
`baseline_w15/steps.log`, is under `records/reduction_checks/`.

- Six visits were reduced with one orbit shared by the two detectors. All six are rerun with the detectors
  fitted alone before any is final.

- Four pass the comparison: HAT-P-26b and WASP-39b (G395H), HAT-P-12b and WASP-166b (G395M)
  [M, `data/inhouse_reductions/<Planet>/compare.json`].
- TOI-1130b and WASP-96b (G395H) failed against their first references. The cause was found for each, and both
  planets use our spectrum.

- The driver with separate detector fits was checked on two visits and reviewed independently
  [M, `records/reduction_recipe_notes/driver_check/result.json`, `docs/reviews/reduction_reviews.md`].
- **HAT-P-12b** has one detector, and the new white-light fit returns the earlier one.
  - The mid-transit time, a/R*, inclination and Rp/R* agree to 0.04 sigma.
  - No bin moves by more than 0.08 sigma.
  - It passes as before (0.45 sigma, error ratio 0.85).
- **WASP-39b** has two detectors and one tilt event.
  - The detectors give mid-transit times 8 s apart, which is 3.0 sigma.
  - The tilt step is -2954 ppm on NRS1 and -2610 ppm on NRS2.
  - Both detectors pass (0.27 and 0.16 sigma, error ratios 0.98 and 1.01).
  - Against the shared-orbit reduction the spectrum moves by a median of 0.36 sigma on NRS1 and 0.08 on NRS2,
    with 0.19 and 0.20 sigma of scatter between bins and 0.72 sigma at most.
  - With one integration removed the scatter was 0.10 and 0.11 [M, the same file at commit `fa7ffcc`], so the
    two further integrations add about 0.15 sigma in quadrature [I].
- **TOI-1130b** is compared with the published errors times the paper's own inflation
  [M, `records/reduction_checks/TOI-1130b_checks/`].
  - The tabulated errors of Barat et al. 2026 (arXiv:2605.02036) carry no inflation. Without our multiplier, our
    errors are 1.02 times theirs on both detectors.
  - Their retrieval has a reduced chi-square of 1.9 on the tabulated errors and 1.01 with fitted inflation, so
    their multiplier is near sqrt(1.9) = 1.38. Ours are 1.38 (NRS1) and 1.45 (NRS2).
  - With their errors times 1.38 the differences are 0.46 and 0.44 sigma, and the error ratios 1.01 and 1.08.
  - Two of their choices are ruled out as the cause: the common-mode method (error ratios 1.04 and 1.01) and
    fitting at native resolution before binning (1.04 and 1.02).
  - Their 4 sigma jump threshold and 8-pixel aperture were not tested.
- **WASP-96b** is compared with the paper's own Eureka! reduction
  [M, `records/reduction_checks/WASP-96b_checks/`].
  - The paper (arXiv:2604.05049) used exoTEDRF and Eureka!. The first reference was the exoTEDRF table (Zenodo
    17065171).
  - The Eureka! spectrum is public only as a vector figure, which we read. The same reading reproduces the
    exoTEDRF table to 0.0 ppm.
  - Against their Eureka! spectrum the differences are 0.08 and 0.39 sigma, and the error ratios 1.03 and 1.01.
    The NRS2 figure is approximate, because the bins sit a quarter of a bin apart.
  - Their own two reductions fail our comparison against each other (error ratios 1.45 and 1.60, and 0.55 sigma
    on NRS2).
  - One difference is unexplained: our depths are 48 ppm (NRS1) and 124 ppm (NRS2) above the exoTEDRF table. The
    orbit accounts for -27 ppm and limb darkening for +14 ppm. The free offset per group absorbs the rest.
- **HAT-P-30b 3838/5, the known-answer run of the survey driver** (from raw data, driver at `298d5ff`, each
  detector fitted alone) [M, `records/reduction_checks/HAT-P-30b_checks/survey_driver/compare.json`]. The reference
  is the published Eureka! R = 100 spectrum of Claringbold et al. 2026.
  - It passes. The median bin difference is 0.10 sigma (NRS1) and 0.17 sigma (NRS2), and no bin is beyond 2 sigma.
  - Our errors are 1.00 times the published ones on both detectors.
  - The constant offset is 13 ppm (NRS1) and 11 ppm (NRS2). The slope of the difference is 6 +/- 55 and -23 +/- 53
    ppm per um.
  - The median error multiplier is 1.29 and 1.33. The white-light fits give 1.59 and 1.45.
  - The shortest channel chain is 43 autocorrelation times long.
  - The two detectors agree on the orbit: mid-transit times 2 s apart, a/R* 6.800 and 6.788, inclination 82.71
    and 82.70 degrees.
  - The reddest published NRS2 bin (5.154-5.205 um) is not compared: it lies outside our bins.
- **Bad pixels in the extraction: two defects of Eureka! 1.4, both repaired by the driver**
  [M, `records/reduction_checks/outlier_bins/`; every run below starts from one kept Stage 2 per visit].
  - The symptom was two bins on the published grids, in the reductions made before the repairs.
    - HAT-P-12b, 4.160-4.180 um: ours 18183 +- 101 ppm, Crouzet et al. 2025 18811 +- 133 ppm, -3.8 sigma after the
      offset. Detector column 1488 (4.1782 um) holds a hot pixel on the trace: 27663 e- in the median frame
      against about 5200 in its neighbours. Its column had a depth of 14729 ppm against about 19500 ppm around it.
    - WASP-166b, 3.465-3.483 um: ours 3304 +- 41 ppm, Mayo et al. 2025 2857 +- 56 ppm, +5.8 sigma. Detector columns
      1094 and 1095 held 563 and 591 e- on the trace peak against about 37000 around them.
  - Defect 1: the gain map is cut one row and one column off (`gain_offset_test.log`). Gain-map pixels more than
    20 % from the map's median are bad pixels, and the jwst pipeline flags most bad pixels in the science frame.
    The two sets coincide at zero offset, not at Eureka!'s:

    | Detector | Bad-gain pixels on a flagged pixel, zero offset | Same, Eureka! 1.4's offset (+1, +1) |
    | --- | --- | --- |
    | HAT-P-12b NRS1 (G395M) | 433 of 518 | 227 of 488 |
    | HAT-P-30b NRS1 (G395H) | 437 of 522 | 232 of 490 |
    | HAT-P-30b NRS2 (G395H) | 393 of 594 | 249 of 548 |

    - A good pixel then gets its neighbour's gain. Where the neighbour is a bad-gain pixel (0.02 or about 3
      e-/ADU), a trace pixel is scaled wrongly: this is the "dead" pair in WASP-166b's bin.
    - Eureka! removed the `+ 1` after release 1.4 (its issue 901), and jwst's `reffile_utils.get_subarray_model`
      uses the plain difference of the two `SUBSTRT` keywords. The repair hands Eureka! 1.4 the map cut that way.
  - Defect 2: the outlier test on the median frame (`median_thresh`) changes no pixel (`median_clean_test`: 0
    pixels at thresholds 5 and 3, in a frame where all 32 rows hold a masked pixel). astropy gives the row
    statistics NaN at a masked pixel. The one-setting run with `median_thresh` 3 was bit-for-bit equal to its base
    for the same reason. Eureka!'s issue 903 reports it; its developers keep the shipped statistics as default.
    So an unflagged hot pixel stays in the extraction profile, and the extraction cannot reject it.
  - The two repairs were measured apart and together (`repair_grid.log`; A = Eureka! 1.4 as shipped; shifts are
    measured against A):

    | Variant | HAT-P-12b hot-pixel column: depth, scatter | Columns noisier by > 5 %: H12 NRS1, H30 NRS1, H30 NRS2 |
    | --- | --- | --- |
    | A, as shipped | 14729 ppm, 4030 ppm | reference |
    | Clip repair alone, five passes | 18791 ppm, 4454 ppm | 7, 6, 2 |
    | Gain cut alone | 14498 ppm, 4081 ppm | 5, 8, 10 (and 16, 11, 25 quieter) |
    | Both, one clip pass | 14498 ppm, 4081 ppm | 5, 7, 11 |
    | Both, five clip passes (the driver) | 18729 ppm, 4511 ppm | 6, 8, 10 |

    - The clip repair alone does harm: a misplaced gain looks like a bad pixel, the profile loses it, and the
      extraction then masks a good peak pixel in every integration. HAT-P-12b columns 184, 452 and 624 became 23
      to 39 % noisier, and column 92 lost 650 ppm of depth. With the gain cut right these columns are as before
      or quieter (452: 4062 to 3444 ppm; 328: 4879 to 3445 ppm).
    - With the gain cut right, the clip changes 434, 499 and 1492 pixels of the three median frames
      (`clean_changes.log`). The optimal-to-box flux ratio moves by more than 1 % in 6, 1 and 10 columns. The
      change is the same in every integration, so it cancels in a depth: the only column whose depth moves by
      more than one of its errors is the hot-pixel column, and no column flips between flux states [M, also the
      independent review's count].
    - One pass misses the hot pixel, because larger outliers in its row set the first pass's limits. Five passes
      are what the shipped call asks for.
    - This safety rests on `p7thresh` 60: issue 903 shows flux flips at 10 to 20.
  - The final driver (both repairs, the four adopted settings), Stage 3 to the comparison, from Stage 2 files
    made before the wavelength correction was turned on (`bins_before_after.log`, `one_published_bin.log`):
    - HAT-P-12b passes. The 4.160-4.180 um bin is 18684 +- 104 ppm. Median difference 0.42 sigma (was 0.45), no
      bin beyond 2 sigma (was 1 of 115), error ratio 0.84, offset +20 ppm. In the R = 100 science spectrum the bin
      4.170-4.211 um moved from 18585 to 18881 +- 77 ppm (+3.8 sigma); no other of the 58 bins moved by more than
      0.6 sigma.
    - HAT-P-30b passes: 0.094 and 0.174 sigma (base 0.103 and 0.175), error ratios 0.99 and 1.00, offsets +13 and
      +12 ppm. Its science bins move by 3 and 5 ppm (median), 0.3 sigma at most.
    - The committed driver (`0afe0f1`) then ran HAT-P-12b Stages 2 to 4 from the kept Stage 1. Its Stage 3 fluxes
      equal the run above bit for bit, and the wavelength correction moves a wavelength by 0.03 nm at most. Stage
      4 accepted the Stage 3 record.
  - WASP-166b is not settled (`w166.log`, from the Stage 3 made before the repairs; its Stage 2 is gone).
    - The two pixels at 563 and 591 e- are good pixels on the trace peak (row 15, detector columns 1094 and 1095)
      that got the gain 0.02 of two dead pixels one row up and one column over (row 16, columns 1095 and 1096).
      The gain repair restores them [I].
    - But the depth excess is in the next two columns, and it is there in the box extraction too: detector column
      1096 has 5106 ppm (optimal) and 4279 ppm (box), column 1097 has 3802 and 3830 ppm, against about 2950 ppm
      around them, with a column error near 160 ppm. Column 1096 holds one of the dead pixels, one row from the
      peak; column 1097 is its neighbour and carries no flag.
    - So neither repair is expected to remove this bin [I]. The same two columns are normal in HAT-P-12b, a
      fainter star. This is open until WASP-166b is reduced again from raw data.
  - Every reduction made before the repairs is stale. The driver refuses kept Stage 3 output of an older recipe
    (`STAGE3_REVISION` in `reduce.py`), so each visit is reduced again from raw data.
- **The four settings adopted from the published control files**, each alone on HAT-P-30b 3838/5 against the
  base run (driver `298d5ff`, before the repairs) [M, runs in `scratch/`, numbers here]. Every run passes against
  the published spectrum.

  | Change | Median, largest bin change (ppm), NRS1; NRS2 | Largest in bin errors | Median difference from published, NRS1, NRS2 (sigma) |
  | --- | --- | --- | --- |
  | Base | | | 0.103, 0.175 |
  | Least-squares tolerance 1e-6 | 1.6, 3.9; 1.5, 7.4 | 0.10 | 0.103, 0.165 |
  | Window end at column 2040 | 1.5, 9.8; unchanged | 0.16 | 0.095, 0.175 |
  | Normal priors | 0.8, 4.8; 1.6, 6.6 | 0.09 | 0.101, 0.166 |
  | Wavelength correction on | 0 (bit for bit) | 0 | 0.103, 0.175 |
  | All four | 1.6, 7.7 (both) | 0.13 | 0.100, 0.169 |
  | Other chain seeds (the noise floor) | 1.3, 2.9; 1.7, 4.3 | 0.06 | 0.108, 0.172 |
  | Clipping of the unbinned light curves (not adopted) | 3.8, 31.5; 11.2, 26.1 | 0.39 | 0.120, 0.142 |

  - Clipping the unbinned light curves shifts NRS2 by -12 ppm on average and raises the white-light error
    multipliers from 1.59 and 1.45 to 1.69 and 1.72.
- **Reruns from raw data on the driver with both repairs and the four adopted settings** (commit 4d06b6b)
  [M, `records/reduction_checks/rerun_4d06b6b/`].
  - HAT-P-30b passes: median 0.09 sigma (NRS1) and 0.17 sigma (NRS2), no bin beyond 2 sigma, error ratio 0.99
    and 1.00, offsets 13 and 12 ppm.
  - WASP-166b passes on 128 bins: median 0.25 sigma, 1 bin beyond 2 sigma, error ratio 0.93, offset 42 ppm.
  - **WASP-166b's outlier bin is not fixed.** On the published grid, 3.465-3.483 um reads 3346 +- 40 ppm against
    2857 +- 56 ppm (Mayo et al. 2025). The science bin at 3.465 um is about 270 ppm above its neighbours.
    - Detector columns 1096 and 1097 give depths of 5116 and 3930 ppm, against 3059 +- 275 ppm for the 80 columns
      around them. The gain repair restored the flux of 1094 and 1095 only (`outlier_bins/w166_rerun_columns.log`).
    - Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace
      peak (`outlier_bins/static_dq_columns.py`). Column 1097 has no flag.
    - Mayo et al. 2025 (App. A.4) masked 10 columns by hand. Eureka!'s column test masks 3 columns at 15 sigma
      and none of these; at its default of 7 sigma it masks 18, with 1095 and 1096.
    - With the 10 columns of Mayo et al. masked and nothing else changed, the bin reads 2874 +- 52 ppm
      (`outlier_bins/column_rule.log`). With the 7 sigma test and the columns beside a flagged pixel masked, it
      reads 2861 +- 49 ppm.
  - **Correlated noise in the white light curves** (`red_noise/white_beta.log`): the scatter of binned residuals
    over the white-noise value has a median of 1.67 on WASP-166b (99th percentile of shuffled residuals 1.21),
    and 1.19 and 1.12 on HAT-P-30b (1.23).
- **HAT-P-30b** also has an earlier known-answer reduction [M, `records/reduction_checks/HAT-P-30b_checks/`].
  - Its bins agree with the published ones to 0.25 sigma (NRS1) and 0.32 sigma (NRS2).
  - An injected spectrum was recovered without bias.
  - The error multipliers are 1.29 and 1.33.
  - A common shift of +12 ppm comes from the white-light orbit, at 1 sigma of its errors. The free radius
    absorbs it.
  - Two bins shifted under a newer pipeline, from one hot pixel per detector. The current reference files flag
    those pixels (CRDS pmap 1535).
- **WASP-15b baseline, first rung** [M, `records/reduction_checks/baseline_w15/`]: the published Stage 1 images
  of the BOWIE-ALIGN Eureka! reduction (Kirk et al. 2025, Zenodo 14779026), run through the record's Stage 2-5
  control files in Eureka! 1.4, reproduce the published R = 100 spectrum.
  - With one fit recipe on both sets of light curves (`lsq_depths_rung0_R100.log`), ours minus published is
    +3.7 ppm in the mean with 10.4 ppm scatter on NRS1 (median 0.12 sigma, largest 0.53), and +0.3 ppm with
    9.6 ppm on NRS2 (0.11, 0.26). The same recipe on the published light curves returns the published depths to
    2.3 +- 4.3 and 1.1 +- 1.9 ppm.
  - Per integration the light curves differ by 74 ppm (NRS1) and 71 ppm (NRS2), 0.13 and 0.08 of the published
    error (`compare_lc_rung0_R100.log`).
  - **This needs two Stage 4 settings that differ from the record's files.** The published light curves mask the
    points that a binned clip at 3 sigma with a box of 5 masks: 289 of 304 points on NRS1 and 378 of 409 on NRS2
    (`mask_rule.log`). The record's files and the paper say 5 sigma, which masks 73 and 104. The record's NRS2
    file also switches on the unbinned clip (box of 20); the published NRS2 light curves do not show it.
    - With the record's settings the depths are +24.8 ppm (NRS1) and -48.2 ppm (NRS2) off. The unbinned clip
      removes 1054 points in the last segment and lowers the level after the transit by 98 +- 11 ppm
      (`phase_levels.log`). Without it NRS2 is +26.8 ppm off, as NRS1.
    - On the points that both keep, the two sets of light curves agree before, during and after the transit to
      3 ppm. The offsets come only from which points are masked.
    - The 3 sigma clip is particular to this visit: the published HAT-P-30b light curves of the same
      collaboration mask 1 point of 56,425, as a 5 sigma clip does (`published_mask_counts.log`).
    - The depths above come from a least-squares fit of every bin with the published orbit, not from Eureka!'s
      Stage 5. The white-light fit of Stage 5 on NRS2 agrees with the published one: radius ratio 0.093788 +-
      0.000078 against 0.093759, a/R* 7.5455 against 7.5453, inclination 86.220 against 86.217 deg.
  - **The published Stage 1 has no cosmic-ray flags in the last segment** (`jump_flags.log`): no pixel is flagged
    JUMP_DET in its 165 integrations on either detector, against 0.3 % of pixels in the first two segments. The
    last segment is the whole baseline after the transit (integrations 535-684). So its light curves hold
    positive outliers, and the depth depends on the clip: 3 sigma against 5 sigma moves the mean depth by
    21 to 27 ppm. Cause of the missing flags: not known.
  - The fits behind the published spectrum (`published_fit_values.log`, from the stored transit models): each
    detector holds its own white-light orbit (a/R* 7.5263 and 7.5453, inclination 86.1373 and 86.2172 deg);
    u2 is free on NRS1 and fixed to the ExoTiC-LD value on NRS2, although the paper says it is free in all fits.
  - Eureka! as shipped is the closest arm. With the gain-map repair the scatter of the depth differences is 13.2
    and 15.6 ppm; with both repairs 17.3 and 17.5 ppm.
  - **The largest step under the median-frame repair is a real hot pixel in the published reduction**
    (`repair_bins_nrs1.log`). Two NRS1 bins move by more than 0.6 of the published error: 3.578-3.614 um by
    +1.6 and 2.846-2.875 um by +1.0.
    - Subarray column 1861 has a depth of 6398 ppm without the repair, against 8754 +- 413 ppm for the columns
      around it, in the box spectrum too. The repair removes one third of its flux and the depth becomes 8587 ppm.
    - Column 770 goes from 6659 to 8416 ppm in the same way.
    - So the published spectrum is about 70 ppm low in those two bins, and the repair is right there.
  - Eureka! 1.4 has a third defect, met here: `background.fitbg` with `bg_deg` below 0 takes the median of the
    masked pixels, so the background is NaN. The record's NRS2 file uses `bg_deg -1`. The baseline driver restores
    the intended call. The survey driver uses `bg_deg 0` and is not affected.
- **WASP-15b baseline, second rung: our Stage 1 from the raw files, NRS2** [M, `records/reduction_checks/baseline_w15/`;
  jwst 2.0.1, `jwst_1535.pmap`, the record's Stage 1 file, then its Stage 2-5 files as in the first rung].
  NRS1 is not in yet.
  - Our jump step flags the whole visit evenly: 0.0039 of pixels in integrations 0-519 and 0.0039 in 520-684
    (`rung1_nrs2.log`). The published Stage 1 has none in 520-684.
  - **From raw data our NRS2 depths are 72 to 76 ppm below the published table** (scatter 44 to 46 ppm; median
    0.9 to 1.0 of the published error, largest 2.0 to 2.3). So the 10 ppm agreement of the first rung holds only
    on the published Stage 1 images.
  - The 3 and 5 sigma clips now agree: -75.8 against -72.4 ppm. With cosmic rays flagged, the 5 sigma clip masks
    1 point after the transit and 8 before it; the published light curves mask 331 and 78.
  - The whole difference sits after the transit. Against the level before the transit, ours over published is
    -3 +- 5 ppm in transit and -148 +- 15 ppm after it, growing to the red (-92, -124, -235 ppm by thirds of the
    detector).
  - **Cause: cosmic rays that the published Stage 1 did not flag** (`jump_flux.log`). Over integrations 535-684
    the published images hold 1574 ppm more flux in the aperture than ours, and 1565 ppm of it is in the 0.39 %
    of pixels that our jump step flags. The other pixels differ by 9 ppm. The extraction removes most of it and
    148 ppm stays in the light curves.
  - Confirmed by a test (`rung1_nojump3.log`, `rung1_nojump3.sh`): with the jump step skipped for our third
    file (integrations 460-684), the level after the transit is +8 +- 8 ppm against published, and the depths
    are -11.5 ppm in the mean (scatter 32.6 ppm, median 0.35 of the published error, largest 1.24). The level in
    transit is then +27 ppm, as expected: 60 of the 329 integrations in transit lose their flags in ours and not
    in the published images.
  - So the published NRS2 spectrum is too deep by about 70 ppm: its baseline after the transit is 148 ppm too
    bright, and the fitted baseline carries part of that into the transit.
  - **It still passes the bar** (`rung1_depths.log`). The bar removes one constant offset per detector and
    divides by both errors in quadrature. The full Eureka! fit of our NRS2 light curves gives an offset of
    -60.9 ppm, a median residual of 0.31 (limit 0.5), no bin beyond 2 sigma and an error ratio of 0.96. Before
    the offset is removed the mean is -72.0 ppm and the median is 0.97 of the published error.
  - NRS1 from raw data, least-squares depths: -26.6 ppm in the mean (scatter 26.4 ppm, median 0.60 of the
    published error, largest 1.21); in the bar's form 0.20, with a slope of +10.6 ppm/um. Its level after the
    transit is -52.7 +- 4.4 ppm against published. Its full fit is not in yet.
  - **Our NRS1 flags drop at the last file's first integration (460):** 0.0023 of pixels in the first two
    files, 0.0014 in the third, even across rows. NRS2 is even (0.0037 to 0.0042). The published images show no
    drop before their own last file.
  - **Cause** (`sigclip_limit.py`, `sigclip_limit.log`, `jump_method.log`): for a file of 100 integrations or
    more the jump step clips each pixel across that file's integrations, about the median, with the standard
    deviation of the same values. A hit of size A on noise s is flagged only if A/s exceeds
    T / sqrt(1 - T^2 (N - 1) / N^2), for threshold T and N integrations. At T = 15 that is 40 (N = 260), 93
    (230), 225 (225) and never (N of 223 or fewer). At T = 10 it is 13 to 16 for N of 165 to 260. This gives the
    step at our file boundary (230 to 225 integrations) and the empty last published file (165 integrations).
  - With the two-point-difference method (`minimum_sigclip_groups` above N; 44 groups a ramp) NRS1 has 0.0051
    of pixels flagged in the first file and 0.0051 in the last, 0.0044 on the seven brightest rows and 0.0052
    away from the trace. The rung with that method on every file is `rung1_twopoint.sh` (running).
  - The published NRS2 file sets T = 10, which would flag hits above 16 times the noise in a file of 165
    integrations; its images have none, and its first two files have the same flag rate as NRS1 (0.0029 against
    0.0030). So NRS2 was probably run at 15 [I].
  - The first rung is now confirmed by the full Eureka! fit, not only least squares: from the published
    images with the 3 sigma clip, NRS1 is +0.1 ppm in the mean (median 0.10 of the published error, largest
    0.51, error ratio 0.99) and NRS2 is -2.7 ppm (0.12, 0.25, 1.00).
  - The defect is not general: the published Stage 1 of TrES-4b (Meech et al. 2025, Zenodo 15097695) has
    0.0062 to 0.0064 of pixels flagged in all six files (`jump_flags_tres4b.log`).
- **Cosmic-ray rule, re-cut test (WASP-15b).** Four cuts of the visit (A 230/230/225, B 343/342, C five of 137,
  D nine of 76) under sigma clipping at 6 and 10 and the two-point method at 10; depths by one least-squares
  recipe; each cut against cut A [M, `baseline_w15/recut_compare.log`, `recut_depths.log`, `recut_flags.log`].
  - Pixels flagged: 0.0043 to 0.0050 (clipping at 6; 0.0059 to 0.0069 on cut D, where the step switches to
    two-point), 0.0036 to 0.0040 (clipping at 10), 0.0057 to 0.0059 (two-point at 10, the same for every cut).
  - Eureka! as shipped, 5 sigma binned clip: mean depth within 1.6 ppm of cut A (0.17 sigma of the mean) for
    every rule and cut but one (two-point, cut B, NRS1: -4.5 ppm). Largest bin change 0.16 sigma, but for
    2.861 um (+59 ppm, clipping at 6, cut D) and 2.977 um (-122 ppm, two-point, cut B). SO2 band contrast
    within 2.4 ppm (0.07 sigma).
  - With both repairs on, those two bins move by -2.2 and -1.5 ppm, and the largest bin change is 0.06 sigma
    [M, `baseline_w15/recut_repair_arm.log`; NRS1, the two cases only].
  - Against the published table the three rules agree: NRS1 -31.1, -30.9, -30.5 ppm; NRS2 -71.4, -72.4, -71.6.
  - File boundaries leave steps of 6 to 27 ppm in the summed light curve, under every rule (`docs/errors_found.md`).
  - Taken: the released step at threshold 6.
  - The two-point run of cut D, finished later: 0.0057 and 0.0059 of pixels flagged, mean depth within 1.5 ppm
    of cut A, largest bin 1.19 sigma on NRS1 and 0.05 sigma on NRS2 (Eureka! as shipped, 5 sigma clip). It
    changes nothing above.
- **Setting steps on WASP-15b: each template setting that differs from the baseline, one at a time** [M,
  `baseline_w15/setting_steps_compare.log`, `setting_steps_scatter.log`; scripts `setting_steps.sh`,
  `run_setting_step.py`]. Base: the published control files with the three decided departures (cosmic rays at
  threshold 6, both Eureka! repairs, a 5 sigma binned clip), from raw data. Depths by one least-squares recipe;
  changes in the published bin errors; scatter is point to point, per binned light curve.
  - The base against the published table: NRS1 -27.0 ppm, median 0.18 sigma after the offset, no bin beyond
    2 sigma; NRS2 -71.1 ppm, 0.27 sigma, none beyond 2 (`docs/errors_found.md` item 1 for the offset).
  - No change at all (identical light curves): Stage 1 `bg_y1`, `bg_y2` 6, 26 against 16, 16 (Eureka! ignores
    both when the trace is masked, as its log says); Stage 3 `p3thresh` 5 against 3 on NRS2 (unused with
    `bg_deg -1`); Stage 4 `box_width` 25 against 5 and `maxiters` 5 against 10 (the 5 sigma clip masks the same
    3 and 8 points).
  - Stage 3 `window_len` 13 against 20: at most 0.02 sigma in a bin, scatter unchanged.
  - Stage 1 `expand_mask` 10 against 8: NRS1 4 ppm rms (0.20 sigma at most), NRS2 26 ppm rms (0.76 sigma at
    most, 4.551 um); scatter 0.4 % and 1.2 % higher with 10.
  - Stage 1 `p3thresh` 3 against 5 (NRS2; the NRS1 file has 3): 21 ppm rms (0.67 sigma at most); scatter 1.3 %
    lower with 3.
  - Stage 3 `bg_deg` 0 against -1 (NRS2; the NRS1 file has 0): 19 ppm rms (0.50 sigma at most); scatter 2.9 %
    lower with 0, and lower in 25 of 31 bins.
  - Taken: the baseline's `expand_mask` 8, `window_len` 20, `box_width` 5, `maxiters` 10 and `bg_y` 16, 16;
    and one value for both detectors where the record's two files differ, the NRS1 file's, which is also the
    less noisy: Stage 1 `p3thresh` 3, Stage 3 `bg_deg` 0 and `p3thresh` 5.
- **WASP-166b replicas: the recipe of Mayo et al. 2025 run here** (their Stage 2-5 control files of the
  constant-width reduction, with a least-squares fit; 132 bins) [M, `baseline_w166/replica_compare.log`,
  `orbit_step.log`].
  - From the archive's rate files, Eureka! 1.4 as released: +6.9 ppm against the published table, scatter
    16.7 ppm after the offset, median 0.14 of the published error, no bin beyond 2 sigma.
  - Least squares reads 2 to 9 ppm above the published nested sampling on the six channels fitted both ways
    (mean +4.5 ppm), so the recipe is reproduced to about +2.4 ppm.
  - From the survey's Stage 1 the offset is +11.7 ppm (scatter 17.3 ppm): our Stage 1 adds 4.8 ppm.
  - With both Eureka! repairs the offsets are the same (+7.1 and +11.7 ppm) and the scatter is 19.2 and
    21.3 ppm.
  - The outlier bin (3.474 um; published 2857 +- 56 ppm) reads 2866 to 2883 ppm in the four replicas: with
    the published column mask it is not an outlier in any of them.
  - The orbit held in the channel fits moves every depth: with the survey's white-light orbit (a/R* 11.366,
    88.105 deg, b 0.376) in place of the published one (11.57, 88.40 deg, b 0.323), the same light curves
    read +18.5 ppm higher (scatter 3.9 ppm over the channels).
  - So of the +38 ppm between our reduction and the published table, about 26 ppm is explained (orbit 18.5,
    Stage 1 4.8, replica 2.4). The other 12 ppm is not broken down: we hold limb darkening to the model
    where they fit both coefficients, and they decorrelate against trace position and width.
- **WASP-15b through the driver from raw data (Stage 1-3 revision 3)** [M, `data/inhouse_reductions/WASP-15b/
  compare.json`; `baseline_w15/driver_vs_base.log`, `stellar_step.log`, `driver_offset.log`].
  - Pass on both detectors: median 0.28 and 0.28 sigma, no bin beyond 2 sigma of 30 and 30, error ratio 0.93 and
    0.94, offset -59 and -56 ppm, slope +5 +- 48 and -53 +- 46 ppm/um. Error multipliers 1.26 and 1.32 (white
    light 1.68 and 1.60); the shortest chain is 44 autocorrelation times. The run took 41 minutes on 32 CPUs.
  - Against the setting-steps base, Stage 3: NRS1 is the same spectrum on columns 600-2039 (median difference
    0); 218 columns differ by a constant flux factor (4 % at most, column 1007) with depths equal to 3 ppm, so
    the window start at column 600 changes no depth. The white light curves differ by 7 ppm in the mean and
    0.6 ppm in scatter. NRS2 differs as its three settings predict (white light curve scatter 34 ppm).
  - The column rule masks 42 of 1440 columns (NRS1) and 47 of 2035 (NRS2).
  - The offset, by one least-squares recipe on our light curves: -55 (NRS1) and -66 ppm (NRS2) under the
    published orbit, -63 and -65 ppm under our own.
  - The NRS1 offset split, same least-squares recipe and published orbit [M, `baseline_w15/offset_close.log`]:
    the setting-steps base is -27.0 ppm with u2 free (the baseline's NRS1 rule; the cosmic rays the published
    Stage 1 left in, `docs/errors_found.md` item 1). The driver's light curves read -29.1 ppm by that rule, so
    the column rule and the window start add 2.1 ppm. Holding u2 at the model, the survey's rule, moves the
    driver's light curves to -54.8 ppm (-25.7 ppm; -20.4 ppm on the base's light curves). Our stellar
    parameters are inside that: -7 ppm with u2 fixed (6300 K and log g 4.35 against the files' 6371 K and
    4.18), 0.0 ppm with u2 free. Nothing is left unassigned.
  - An outside review of the change found two bugs, both fixed before any other visit ran
    (`docs/reviews/reduction_reviews.md`): the trace filter repeated an edge
    column, so a flagged trace pixel there could be missed (the lists of this visit are the same with the fix),
    and `compare.json` could record the new revision for fits of an older Stage 3 run. The revision is now 4.
- **WASP-15b through the driver again, at Stage 1-3 revision 4 and 18 cores (the first visit of the queue)** [M,
  `data/inhouse_reductions/WASP-15b/compare.json`].
  - Pass on both detectors: median 0.30 and 0.29 sigma, no bin beyond 2 sigma of 30 and 30, error ratio 0.93 and
    0.94, offset -59 and -55 ppm. The shortest chain is 42 autocorrelation times. The run took 52 minutes.
  - Stages 1 to 4 repeat exactly. All 14 arrays of the NRS1 Stage 3 spectra are identical to the revision 3 run
    at 32 cores. The light curves of both detectors and both bin sets are identical, flux, error and mask; only
    the 11 joined upper edges of the science bins moved, by 1e-6 um. So the edge join changed no column, and the
    core count changed no flag on this visit (`docs/errors_found.md` "Not explained yet").
  - The bin files equal the edges inside the light-curve files.
  - **Stage 5 does not repeat exactly, with the same seed.** The white-light orbits differ in the fifth digit
    (a/R* 7.54851 against 7.54825 on NRS1), and the science depths by at most 4.2 ppm (NRS1) and 5.6 ppm (NRS2),
    0.08 of a bin error at most; the mean moves by 0.1 and 0.6 ppm. The control files are the same. The seed
    sets only the walkers' start positions [I: emcee draws its moves from its own generator, which the driver
    does not seed]. This is the run-to-run repeat of this visit; a seed that covers the moves is in `todo.md`.
- **Limb darkening, second coefficient free or fixed (WASP-15b)**
  [M, `records/reduction_checks/baseline_w15/limb_step.py`, `limb_step.log`; least squares on the R = 100 light
  curves of the setting-steps base, fixed minus free, in the published bin errors].
  - The survey holds both quadratic coefficients at the model. The baseline's NRS1 file holds u1 and leaves u2
    free; its NRS2 products hold both.
  - NRS1: mean -18.0 ppm, scatter 20.3 ppm, largest bin -57.6 ppm (1.30 sigma, 3.561 um); the fitted u2 is
    0.030 below the model (median; range -0.128 to +0.021).
  - NRS2: mean +0.2 ppm, scatter 27.1 ppm, largest bin -50.4 ppm (0.71 sigma, 4.643 um); fitted u2 +0.008
    (range -0.085 to +0.193).
  - What a free offset per detector cannot absorb is small: the slope of the change is -2.3 +- 34.9 ppm/um
    (NRS1) and -7.0 +- 33.3 ppm/um (NRS2), and the SO2 band (3.95-4.15 um) moves by -1.9 ppm (0.06 sigma)
    against the bins beside it.
  - A free u2 raises the depth error by 6 % (median, both detectors).
  - Limits: unweighted least squares with the orbit held, not the full fit; one visit, one star (6400 K).
  - An outside review found both rules in published work (fixed both: HAT-P-30b, HAT-P-12b, Carter & May et al.
    2024 across four modes; u1 fixed and u2 free: WASP-15b in Eureka!, HD 189733b; both fitted: WASP-166b) and
    recommended u1 fixed and u2 free, with moderate confidence, because the baseline does it
    [`docs/reviews/reduction_reviews.md`]. The rule in force is unchanged (both
    fixed) until the maintainer decides.
- **SOSS pilot with Eureka! 1.4 as shipped (WASP-39b 1366/1, WASP-96b 2734/2)**
  [M, `records/reduction_checks/soss_pilot/result.json`, scripts and settings beside it]. Both visits were reduced
  from raw data in orders 1 and 2, with fixed ExoTiC-LD limb darkening and the survey's priors.
  - Pass bar (median |z| below 0.5, under 5 % beyond 2 sigma, error ratio 0.7-1.4), after one constant offset:

    | Visit, reference | Order | Bins | Offset (ppm) | Median abs z | Error ratio | Pass |
    |---|---|---|---|---|---|---|
    | WASP-39b, Carter et al. 2024 R100 | 1 | 108 | +21 | 0.459 | 1.16 | yes |
    | WASP-39b, Carter et al. 2024 R100 | 2 | 27 | +15 | 0.539 | 1.12 | no |
    | WASP-39b, Feinstein et al. 2023 | 1 | 266 | -42 | 0.535 | 1.35 | no |
    | WASP-39b, Feinstein et al. 2023 | 2 | 65 | +8 | 0.510 | 1.41 | no |
    | WASP-96b, Radica et al. 2026 R300 | 1 | 359 | +82 | 0.490 | 1.21 | yes |
    | WASP-96b, Radica et al. 2026 R300 | 2 | 91 | +252 | 0.377 | 1.24 | yes |
    | WASP-96b, the survey's R300 file (order 1 from 1.02 um) | 1 | 305 | +94 | 0.513 | 1.21 | no |

  - Chain noise alone moves the median by 0.03 (0.539 against 0.510 for the same bins at two chain lengths), so
    five of the seven verdicts are within the noise of the line. Only WASP-39b order 1 against Carter et al. and
    WASP-96b order 2 are clear of it. The WASP-96b chains are under the survey's floor (17.6 and 19.5
    autocorrelation times against 20).
  - WASP-96b order 1 has structure the bar does not see: a slope of +212 +- 34 ppm/um, and +163 +- 32 ppm at
    1.7-2.8 um after the offset. Refitting with the published orbit leaves it (+235 to +230 ppm before the
    offset), so the orbit is not the cause. WASP-39b shows no such excess. The cause is not found.
  - The WASP-96b order 2 offset is our orbit: with the published mid-time, a/R* and inclination the depth
    difference falls from +206 to +15 ppm (0.6-0.75 um) and from +268 to +92 ppm (0.75-0.9 um). The order 2
    white-light fit constrains the orbit weakly (a/R* 8.742 against 8.989).
  - Our errors are 1.1 to 1.4 times the published ones.
  - What the published SOSS reductions do and Eureka! 1.4 cannot [I, from its source]: a group-level 1/f
    correction with a scaled trace, scaling of the SOSS background model, masking of zeroth-order contaminants,
    and the decontamination of the two orders.
  - The gain-map defect (`docs/errors_found.md` item 5) acts on this subarray too; its effect on depth was not measured.
  - Verdict: not a pass. By the rule in `methods.md`, the SOSS visits go through exoTEDRF for Stages 1-3, with
    our own light-curve fits.
- **SOSS: the one-choice tests published with the HAT-P-12b reduction** (Zenodo 19356398, Heinke et al. 2026,
  1281/3, exoTEDRF 2.0.0, jwst 1.12.5, 195 bins at R = 125) [M, `records/reduction_checks/baseline_soss/
  record_19356398/`: `tweaks.py` reads the record's own spectra; nothing of the record was rerun]. Each test
  changes one choice of the record's standard reduction; the numbers are test minus standard over all 195 bins:
  mean (ppm), rms (ppm), median and largest |difference| in units of the standard's error.
  - Limb darkening fitted in every bin: +214, 230, 2.44, 4.65. Limb darkening fixed in the white light curve as
    well (the survey's rule; the standard fits it there and fixes it per bin): -127, 132, 1.56, 2.66. Both are
    mostly a constant offset.
  - 1/f correction at group level skipped: -115, 152, 1.24, 2.98 (order 2 alone: -208 ppm). At integration
    level skipped: -6, 46, 0.22, 1.32.
  - Two occulted spots in the fit: -182, 188, 2.03, 3.54. One spot: +30, 39, 0.27, 1.10.
  - Baseline: parabola -8, 106, 0.62, 3.04; slope +6, 26, 0.17, 0.91; PCA terms -9, 27, 0.20, 0.79.
  - 1/f method (three variants): rms 63 to 74, median 0.26 to 0.29, largest 2.7 to 2.9 (at 1.91 um).
  - Background (three variants): rms 10 to 33, median 0.06 to 0.07. Aperture width optimised (36 against 35
    pixels): rms 12, median 0.07.
  - ATOCA extraction and the contaminant interpolation are on a slightly different wavelength grid, so they
    have no exact-bin comparison; matched by index, ATOCA differs by up to 8.5 errors in a few order-1 bins
    from 2.4 to 2.8 um and by a median of 0.16 elsewhere.
  - What this settles [I]: the group-level 1/f step and the limb-darkening treatment move a SOSS spectrum by more
    than its errors; the 1/f variant, the background method, the aperture width and a linear baseline do not.
  - Not on disk: the fit posteriors and the notebooks' outputs, so no fitted value can be read; no repeat of a
    fit, so sampling noise is not separated from the smallest differences (7 to 12 ppm rms).
  - The record's settings are tabled in `settings_standard.csv` (147 rows) and `bins_standard.csv`; the draft
    exoTEDRF configuration is compared with the record's key by key in `draft_vs_record.csv`.
- **PRISM replica, first rung: the record's own Stage 4 and Stage 5 files on its own Stage 3 spectra**
  (Zenodo 17295045, Schleich et al. 2025, WASP-39b 1366/4; 293 detector columns from 2.2 to 5.3 um, 21,500
  integrations) [M, `records/reduction_checks/baseline_prism/`].
  - Stage 4 under Eureka! 1.4: all 293 spectroscopic light curves are identical to the published ones (6,297,069
    finite points; errors agree to 1.5e-16) (`compare_lc_rung0.log`). Changes to the control file, all printed:
    two renamed limb-darkening keys, `filter PRISM` and `mad_sigma None` added, ExoTiC-LD's own throughput file
    in place of the authors' copy.
  - The white light curve differs: -1.27 % in flux, and 906 points are masked only in the published file. The
    record's Eureka! is modified: it drops five hand-picked columns from the white light curve
    (`whitelc_mask`) and clips it at 3 sigma (`clip_white`, `sigma_whitelc`); Eureka! 1.4 has neither key.
  - Stage 5, least squares, every channel, with the orbit held at the record's white-light values: our depth
    minus the record's has mean +0.3 ppm, rms 23 ppm, median 0.05 and largest 0.91 of the record's emcee error
    (median error 180 ppm) (`compare_fit_rung0_lsq.log`).
  - Cause of the 23 ppm scatter: where the Powell minimiser stops, not the inputs. The limb-darkening tables of
    the two Stage 4 files agree to 1.5e-4 (median 6e-7), and the depth difference follows the difference of the
    baseline terms (correlation +0.93 with c0, +0.86 with c1, -0.82 with c2)
    (`fit_difference_cause_rung0.log`) [M for the numbers, I for the cause].
  - Owed: the emcee comparison on 12 channels (running), then Stage 3 from the record's Stage 2 files, then raw
    data. The record covers only 2.2 to 5.3 um; the blue half of the band has no replica yet.
- **NIRCam replicas, Stage 4 only** [M, `records/reduction_checks/baseline_nircam/`]: the record's own Stage 4
  control file under Eureka! 1.4, on the record's Stage 3 spectra, one core.
  - F322W2, WASP-39b (Zenodo 10161743, 49 channels at R = 100, 366 integrations): flux identical on all 17,912
    kept points; errors agree to 4e-16; the same 22 points are masked; the limb-darkening tables agree to 3e-6
    (`compare_lc_f322w2.log`, `compare_extra_f322w2.log`). The bin edges were written from the published file, so
    their agreement is not a test. The record has no white light curve.
  - F444W, GJ 341b visit 1 (Zenodo 10572758, 55 channels, 4352 integrations): the published normalised light
    curves equal ours divided by their mean, to 3e-16 in flux and in error (`compare_f444w_lc.log`).
  - Control-file changes, all printed by `run_baseline.py`: renamed keys, the paths, `mad_sigma None` (a column
    test the records' Eureka! did not have), and `inst` set on the meta object because a control-file `inst`
    line crashes the 1.4 reader.
  - What no record allows [I, from the files on disk]: no NIRCam record holds Stage 2 products, so Stage 3 cannot
    be rerun from a published input; the F322W2 record has no Stage 3 or Stage 5 control file that made its
    files (the ERS control file has `xwindow [4, 1704]`, the file spans columns 4 to 1723); the WASP-80b record
    (Zenodo 25105532) holds control files and spectra only. So the NIRCam recipe is tested from raw data against
    published spectra, not stage by stage.
  - Not run: any Stage 5 fit. Not explained: the summary "Stage 4 MAD" line differs (4093 ppm ours, 3636 ppm
    published) although the 49 per-channel values agree exactly.
- **MIRI: fits of the published light curves** (WASP-39b, 2783/1, Zenodo 10055845, Powell et al. 2024)
  [M, `records/reduction_checks/baseline_miri/`: `run_fit.py`, `compare_spectrum.py`, `bic_white.py`, `steps.log`,
  `compare_spectrum_lsq.log`; least squares only, no sampling]. The record holds its Eureka! light curves as
  figure products (28 channels of 0.25 um, 1770 integrations) and no Stage 3 or Stage 4 output, so only the fit
  can be matched. Depths are ours minus the record's published Eureka! spectrum.
  - What the inputs already carry: the first 9 integrations removed, a 4 sigma clip applied (masked points are
    NaN), and errors already scaled to the scatter (the fitted error multiplier is 0.997 to 1.008).
  - What could not be reproduced: the record's sampler (NUTS with starry; replaced by batman), and its
    decorrelation against trace position and width (no such series is published).
  - `record` (the record's control files as far as Eureka! 1.4 runs them), 20 bins of 5-10 um: mean -24.6 ppm,
    rms 168 ppm, median 0.42 and largest 2.12 of the published error. The 8 bins past 10 um: mean +565 ppm.
  - One change at a time from `record`, mean shift over 5-10 um: limb darkening fixed (quadratic, Stagger)
    -52 ppm; orbit from our own white-light fit +47 ppm; white band of 5-10 um +8 ppm; **no ramp +466 ppm**.
  - The survey's rule adds the ramp on this visit: BIC(line) - BIC(line + ramp) = 1423 for the white light
    curve (limit 10; n = 1754).
  - The survey's settings with the ramp (`ours_ramp`), 5-10 um, against the three published reductions: Eureka!
    mean -78 ppm, median 0.40, largest 3.07 (the 8.875 um bin); SPARTA -29 ppm, 0.61, 2.06; Tiberius -13 ppm,
    0.47, 1.81. With one constant removed against Eureka!: offset -60.5 ppm, median 0.57, 1 bin of 20 beyond
    2 sigma. Without the ramp (`ours`) the spectrum is +377 ppm high, median 2.32.
  - The single steps do not add up to `ours_ramp`: 56 ppm is left over. Not separated: the period, the priors
    and start values, and one clipped white-light point.
  - Past 10 um every setup with a ramp is 520 to 650 ppm above the published Eureka! spectrum on its own light
    curves (0.6 to 0.9 of its error per bin), and `ours_ramp` is +332 ppm above SPARTA and +767 ppm above
    Tiberius. The cause is not known. These bins enter no fit.
  - The 5 sigma clip masks no channel point beyond the record's own 4 sigma masks.
  - Not done: sampling (the errors of our fit are untested), and every stage before the light curves.
- **HAT-P-12b (G395M, 1281/2) at the current driver, from raw data: pass** [M,
  `data/inhouse_reductions/HAT-P-12b/compare.json`, Stage 3 revision 4] against Crouzet et al. 2025 (CASCADe),
  114 bins of 0.02 um: offset -1.2 ppm, median 0.38 sigma, no bin beyond 2 sigma, error ratio 0.86, slope
  -8 +- 26 ppm/um, shortest chain 43 autocorrelation times, median error multiplier 1.26. Three published bins
  are not compared (2.84-2.88 and 5.16-5.18 um). The former outlier bin (4.16-4.18 um) reads 18640 +- 108 ppm
  against the published 18811 +- 133 (-1.3 sigma after the offset); before the bad-column rule and the repairs
  it read 18183 +- 101 (-3.8 sigma). The science spectrum has 58 bins.
- **The visits of the other modes are all public** [M, `records/planet_selection/new_mode_visits/`: `query.py`,
  `visits.csv`, `query.log`; MAST, 20 visits: 7 NIRCam, 3 PRISM, 4 MIRI, 6 SOSS]. 19 hold a full transit.
  **HD 209458b MIRI 2667/51 is partial**: the exposure runs from BJD 2460140.15757 to 2460140.45492, with first
  contact at .41853, mid-transit at .48253 and last contact at .54653, so it holds the ingress and the first
  0.87 h of a 3.07 h transit, with no egress and no baseline after it. TOI-1130b SOSS 3385/4 holds a full
  transit only with the measured mid-time. Raw sizes are 2.8 to 13.3 GB a visit (144.6 GB in all; the NIRCam
  short-wave and NRS2 companion files add 138.6 GB). Four SOSS visits have a short second science exposure.
- The driver handles G395H and G395M so far. It has no ramp term yet: the rule in `methods.md` is not coded.
- No published reduction was found for the PRISM visits of HATS-72b and WASP-6b
  [I, `docs/reviews/field_audit_prism_nircam.md`], or for the G395H visits of WASP-69b,
  WASP-131b and WASP-63b. HAT-P-1b's exists only as a figure [I].
