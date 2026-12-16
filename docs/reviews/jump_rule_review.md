# Outside review: the cosmic-ray (jump) step and one rule for the survey

The brief is `jump_rule_review_brief.md`. The answer below is as returned, unedited. Nothing in the method was changed on it.

## 1. Is the sigma-clipping analysis correct?

**Yes, with two important corrections.** The high-threshold failure is real, but forcing two-point detection does not guarantee segmentation independence in jwst 2.0.1.

I checked both installations directly.

- **jwst 2.0.1, stcal 1.22.0** — `stcal/jump/twopoint_difference.py:169–218,445–465,492–503`. With uniform group averaging, `only_use_ints=True` and ≥100 integrations, clipping operates independently on each pixel and group difference across integrations.
- **jwst 1.12.2, stcal 1.4.4** — same file at `:155–209`. Same statistical test. The separate `sigma_clipped_stats` calculation does not supply an independent noise estimate.
- Eureka! processes files individually (`S1_detector_processing/s1_process.py:91–116,176–179`). Multiprocessing divides detector rows, preserving all integrations (`stcal/jump/jump.py:256–283`, old version `:292–325`).
- Astropy defaults to median, population standard deviation and five iterations (`stats/sigma_clipping.py:679–681`, old `:687–689`). Iteration cannot rescue an isolated hit that survives the first pass. Saturation and DNU reduce effective sample size. Neighbor propagation changes final flag counts.

Your formula is an excellent approximation to the detection transition, rather than an exact finite-sample bound, because the sample median, variance and hit noise fluctuate. I independently injected Gaussian-noise steps through both installed `find_crs` implementations. Both reproduced your results.

| N | T=15 approximate transition | T=10 |
|---:|---:|---:|
| 165 | Impossible | 15.9σ |
| 225 | 225σ | 13.4σ |
| 230 | 93σ | 13.3σ |
| 260 | 40.4σ | 12.7σ |

**WASP-15b has 44 groups**, confirmed in all six uncal headers and [Kirk et al. 2025](https://arxiv.org/abs/2410.08116).

I reproduced your reported flag fractions, aperture-flux decomposition, baseline offsets and depth differences. However, **the published NRS2 zero is unexplained by T=10**. On the final 165 raw integrations, rows 10–13, columns 500–755, both installed implementations returned 148 primary flags at 10σ and zero at 15σ, before full calibration. The [published ECFs](https://zenodo.org/records/14779026) specify 15/10, while the paper describes 10σ. The actual historical runtime settings are **not verified**.

## 2. Is this known?

There are closely related reports.

- [Eureka! #846](https://github.com/kevin218/Eureka/issues/846) reports MIRI/LRS final-segment flux discontinuities. Setting `minimum_sigclip_groups=10` with 8σ removed them in that dataset.
- [JWST #10559](https://github.com/spacetelescope/jwst/issues/10559) identifies missed jumps from contaminated standard deviations and proposes MAD clipping.
- [JWST #10644](https://github.com/spacetelescope/jwst/issues/10644) discusses the confusing integration-count switch.
- [Carter et al. 2025](https://arxiv.org/abs/2505.05571) find tens to hundreds of ppm differences between jump/ramp-fitting approaches for SOSS.

An explicit published derivation of your high-threshold segmentation effect, or JDox recommendation addressing it, is **not verified**.

## 3. Published practice

These are actual reduction choices, not universal pipeline defaults.

| Mode | Published treatment |
|---|---|
| G395H | Eureka! 10σ in Kirk’s text, ECFs 15/10. Tiberius skips, replaces 5σ temporal outliers using three integrations ([2410.08116](https://arxiv.org/abs/2410.08116)). ExoTiC-JEDI uses 15σ plus 20σ temporal cleaning ([2211.10488](https://arxiv.org/abs/2211.10488)). |
| G395M | FIREFLy skips and uses L.A.Cosmic. Eureka! skips and applies extraction rejection ([2508.10579](https://arxiv.org/abs/2508.10579)). HAT-P-12b uses 6σ, neighbors disabled ([2507.18722](https://arxiv.org/abs/2507.18722)). |
| PRISM | transitspectroscopy uses group differences, 200-integration median filtering and 10σ MAD rejection. Independent Eureka! reduction skips ([2509.05414](https://arxiv.org/abs/2509.05414), Appendix A). |
| F322W2/F444W | Eureka! 6σ for both ([2405.11018](https://arxiv.org/abs/2405.11018)). |
| SOSS | exoTEDRF temporal cosmic-ray detection ([2505.13602](https://arxiv.org/abs/2505.13602)), [tutorial](https://exotedrf.readthedocs.io/en/latest/content/notebooks/tutorial_niriss-soss.html) uses 7σ. Paper-specific threshold not verified. |
| MIRI LRS | Eureka! 7σ. Tiberius skips and replaces 5σ temporal outliers ([2407.07965](https://arxiv.org/abs/2407.07965)). |

## 4. Recommended survey rule

**Choose (d), the published transitspectroscopy approach across each complete exposure.** Compute adjacent-group differences, subtract a 200-integration running median, estimate residual scatter with Gaussian-scaled MAD, flag at 10σ in GROUPDQ, then perform ordinary ramp fitting. Preserve temporal continuity across archive boundaries. Retain subsequent outlier rejection.

This requires a custom Stage 1 replacement. Confidence **moderate**, pending injection tests.

- **(a)** Current stcal pools integrations even outside sigma clipping (`twopoint_difference.py:185–216,243–272,343–346,759–783`). Even the short-ramp threshold selection uses pooled usable differences. The old implementation genuinely loops over individual ramps (`:211–252`). I confirmed changed flags when repartitioning a raw sample under current forced two-point detection.
- **(b)** I would test 6σ if retaining standard clipping. It reduces self-masking substantially but retains segmentation dependence. A 1% transit changes a photon-limited difference containing 40,000 electrons by only 2σ. Pointing motion, trace gradients and nonlinearity can produce larger excursions and phase-dependent rejection.
- **(c)** Skipping sacrifices recoverable ramp information, particularly for long MIRI ramps. Residual positive hits can deepen transits when concentrated in baseline data.

For 3–6-group NIRSpec, NIRCam and SOSS ramps, false positives cost substantial slope information. Two-group ramps require temporal rejection because standard JumpStep skips them (`jwst/jump/jump_step.py:87–92`). The recommended method risks missing moderate hits and requires validation against bright-trace variability.

## 5. Decisive WASP-15b test

Repartition **identical pre-jump calibrated data** into 260/260/165, 230/230/225 and deliberately shifted boundaries. Hold everything else fixed. Compare all four methods.

Inject known persistent charge steps at random groups, amplitudes and transit phases, including bright trace pixels. Repeat with synthetic 3–6-group truncations.

Measure primary GROUPDQ completeness, false positives, recovered slopes, baseline discontinuities and wavelength-dependent depth recovery. Require identical flags under repartitioning for the proposed method and negligible injected-depth bias relative to survey uncertainties.

**The decisive criterion is recovered depth stability, not equal average flag fractions.**