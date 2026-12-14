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
- **HAT-P-30b** is the earlier known-answer reduction [M, `records/reduction_checks/HAT-P-30b_checks/`].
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
