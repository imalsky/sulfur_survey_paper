# Reduction results

The numbers behind methods.md "Results so far". Paths are from the paper folder's top.

- Six visits were reduced with one orbit shared by the two detectors. All six are rerun with the detectors
  fitted alone before any is final.

- Four pass the comparison: HAT-P-26b and WASP-39b (G395H), HAT-P-12b and WASP-166b (G395M)
  [M, `data/inhouse_reductions/<Planet>/compare.json`].
- TOI-1130b and WASP-96b (G395H) failed against their first references. The cause was found for each, and both
  planets use our spectrum.

- The driver with separate detector fits was checked on two visits and reviewed independently
  [M, `records/reduction_recipe_notes/driver_check/result.json`, `reviews/driver_review.md`].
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
- **Two outlier bins, HAT-P-12b and WASP-166b (G395M)**, come from bad detector columns that the extraction keeps
  [M, `records/reduction_checks/outlier_bins/`, the reductions before the rerun].
  - HAT-P-12b, published bin 4.160-4.180 um: ours 18183 +- 101 ppm, Crouzet et al. 2025 18811 +- 133 ppm, -3.8 sigma
    after the offset. Column 722 (4.1782 um) has 39 % more flux than its neighbours (93594 against a median 67150)
    and a rough depth of 14757 ppm against 19507 +- 476 ppm for 88 neighbours. Constant extra flux dilutes the
    transit; one such column in a 12-column bin lowers the bin by about 3 %, which is the size seen.
  - WASP-166b, published bin 3.465-3.483 um: ours 3304 +- 41 ppm, Mayo et al. 2025 2857 +- 56 ppm, +5.8 sigma.
    Columns 328 and 329 hold half the flux of their neighbours with 1.3 and 2.1 times their scatter; columns 330
    and 331 have rough depths of 5096 and 3979 ppm against 2977 +- 216 ppm for 80 neighbours. The R100 science bin
    3.448-3.483 um is 213 ppm above its neighbours for the same reason.
  - No pipeline flag marks these columns (no masked integrations). The four settings adopted from the published
    control files do not act on them, so the rerun is expected to keep both bins [I].
- **HAT-P-30b** also has an earlier known-answer reduction [M, `records/reduction_checks/HAT-P-30b_checks/`].
  - Its bins agree with the published ones to 0.25 sigma (NRS1) and 0.32 sigma (NRS2).
  - An injected spectrum was recovered without bias.
  - The error multipliers are 1.29 and 1.33.
  - A common shift of +12 ppm comes from the white-light orbit, at 1 sigma of its errors. The free radius
    absorbs it.
  - Two bins shifted under a newer pipeline, from one hot pixel per detector. The current reference files flag
    those pixels (CRDS pmap 1535).
- The driver handles G395H and G395M so far.
- No published reduction was found for the PRISM visits of HATS-72b and WASP-6b
  [I, `records/reduction_recipe_notes/reviews/field_audit_prism_nircam.md`], or for the G395H visits of WASP-69b,
  WASP-131b and WASP-63b. HAT-P-1b's exists only as a figure [I].
