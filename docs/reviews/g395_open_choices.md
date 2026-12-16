# Independent review of the G395H and G395M recipe

**I would retain both Stage 3 repairs, adopt a more conservative automatic column mask, and introduce a correlated-noise acceptance test before releasing spectra.** The most consequential unresolved issue is the WASP-166b extraction. There is also an unconfirmed stellar companion to HAT-P-26 that warrants investigation.

I inspected the installed Eureka! and JWST source, the actual published control files, the specified records, both commits, and the available intermediate science products. I performed additional calculations in memory using the project's Python environment. No files were changed.

I use **PUBLISHED** for a procedure explicitly described in a paper, **DEFAULT** for an installed Eureka! default, and **NO-PRECEDENT** for a specific survey choice for which I found no exact published prescription. Published control files are additional evidence, distinguished from the paper text.

## Q1. Median-frame outlier rejection

### (a) Both defects are real

| Defect | Independent verification |
|---|---|
| Gain-map displacement | Installed `S3_data_reduction/bright2flux.py:97–101` adds one to both coordinate differences. Installed `jwst/lib/reffile_utils.py:267–268` uses the differences directly. I also checked Eureka!'s current upstream source, which removes both additions. |
| Median-frame clipping | `optspex.py:569–570` passes `np.ma.median` and `np.ma.std` to `sigma_clip(axis=1)`. Installed Astropy 7.2.4 `sigma_clipping.py:470–473` converts masked entries to ordinary NaNs. The supplied statistics consequently produce invalid bounds. |

I reproduced the latter with a two-row synthetic array. Identical large outliers were rejected in the unmasked row alone using the shipped functions, and in both rows using the repaired functions.

I additionally reconstructed the first WASP-166b Stage 2 segment's median-frame test using its FITS science, error, DQ and correctly positioned gain data.

| Statistic | Shipped, 5σ | Repaired, 5σ | Repaired, 3σ |
|---|---:|---:|---:|
| Newly rejected valid pixels | 0 | 339 | 2,495 |
| Rejected on central trace row | 0 | 45 | 393 |
| Rejected within central three rows | 0 | 103 | 906 |

Every row contained invalid pixels. These are independent reconstruction results, using the installed extraction functions.

I cannot establish that **every** historical Eureka! reduction experienced this failure. That depends on the exact source revision, Astropy version, masks, extraction method and any local modifications. The categorical historical claim should be softened.

### (b) Keep the repaired clip

The HAT-P-12b experiment is compelling.

| Reduction | Approximate 4.1782 µm column depth |
|---|---:|
| Shipped | 14,729 ppm |
| Correct gain alone | 14,498 ppm |
| Correct gain and one clipping pass | 14,498 ppm |
| Correct gain and five passes | 18,729 ppm |

The surrounding columns are approximately 19,500 ppm. The final published-grid bin moves from 18,183 ± 101 to 18,684 ± 104 ppm, compared with 18,811 ± 133 ppm published.

The method has a close observational precedent. Crouzet et al., [arXiv:2507.18722v2, §3.1.1](https://arxiv.org/html/2507.18722v2), describe the same planet:

> “To identify bad pixels, we used a running median along rows and searched for outliers.”

Their subsequent interpolation differs from Eureka!'s profile replacement. Thus the principle is **PUBLISHED**, while this exact software repair is **NO-PRECEDENT** in the surveyed papers. Upstream Eureka! now exposes the alternative NaN-aware statistics, although it retains the masked-array functions as defaults.

### (c) Use 5σ, window 13, five passes

**DEFAULT** for the threshold, template value for the window, shipped iteration count.

The HAT-P-30b control files actually specify **3 on NRS1 and 5 on NRS2**. Across HAT-P-30b, both WASP-15b reductions and TrES-4b, six of eight Stage 3 files specify 5. The public transit-timing controls also use 5.

The independent WASP-166b calculation strongly favors 5 over 3.

### (d) Real-profile rejection is a genuine risk

This test smooths along dispersion before straightening the curved trace. It can flag genuine narrow stellar lines, changes in pixel phase and genuine structure near the spatial maximum. The rejected pixels are interpolated in the extraction profile. Their original measurements remain available to optimal extraction until its separate rejection step.

Keep `p7thresh=60`. Require a diagnostic comparing corrected-gain-only and corrected-gain-plus-clipping extractions on a representative bright visit per mode. Examine time-dependent changes in the optimal-to-box ratio.

Encouragingly, my conditional R100 fits to the two WASP-166b Stage 3 extractions, with the same proposed column mask, showed a maximum depth difference of **0.044 bin errors**. This supports the five-sigma repair on this bright star. It does not establish universal safety.

---

## Q2. Bad detector columns

**Adopt Eureka!'s 7/21 test together with a persistent central-pixel DQ mask expanded by one detector column on either side.** Do not select columns using their measured transit depths.

### What published reductions actually do

| Paper | Verified prescription and key quotation |
|---|---|
| Claringbold et al., [2601.13104, §3.1.1](https://arxiv.org/html/2601.13104v1) | “We further manually mask columns where the count is \(>15\sigma\) from a rolling mean of 20 pixels across the frame.” |
| Mayo et al., [2501.00609v2, Appendix A.4](https://arxiv.org/html/2501.00609v2) | Inspect DQ and anomalous spectral profiles. “The final mask included 10 columns” |
| Meech et al., [2503.24280, §3.2.1](https://arxiv.org/html/2503.24280v1) | “For that we identified outliers in the spectra, which differed more than \(20\times\) the uncertainty from the rolling mean of 25 pixels.” |
| Ahrer et al., [2505.11224, §3.2.1](https://arxiv.org/html/2505.11224v1) | “Prior to Stage 4, we manually masked one bad wavelength column in NRS2 and one for NRS1” |
| Barat et al., [2605.02036, Appendix A.1](https://arxiv.org/html/2605.02036v1) | Inspect stacked stellar spectra for dark or bright columns. “For the final light curve extraction these columns are masked.” |
| Kirk et al., [2410.08116, §3.2.1](https://arxiv.org/html/2410.08116v2) | “We also masked bad pixels flagged by the jwst pipeline’s data quality (dq_init) step.” |
| Fairman et al., [2603.18332, §2.1](https://arxiv.org/html/2603.18332v1) | Replace flagged pixels using “the median of a 4-pixel window on either side along the dispersion direction.” |

The consistent practice is detector-informed intervention. The exact criterion varies considerably.

### The current 15/20 setting does not implement Claringbold's test

I checked `S4_generate_lightcurves/outliers.py` and `lib/smooth.py:95–98`.

Eureka! 1.4 tests two quantities per column:

- Median absolute successive differences of the normalized time series.
- Mean absolute departures from the white time series.

It subtracts a running median from each statistic and sigma-clips the residuals. An even window of 20 is automatically increased to **21**.

Consequently, the practical difference between your two settings is the threshold. The 15σ value has weak justification for this different statistic.

### Independent WASP-166b experiment

I inspected all six retained calibrated segments in `scratch/w166_diag/both/`, covering 8,880 integrations. The headers identify `SUBSTRT2=946`, `mask_0077`, `gain_0025` and `jwst_1535.pmap`.

- Columns 1095 and 1096 at row 16 carry `DO_NOT_USE` in **8,880/8,880** integrations. The reference mask identifies both as dead.
- The local trace center is row 15.
- Column 1097 has no corresponding persistent flag.
- The default test identifies 1095 and 1096. I reproduce 18 rejected columns on the science wavelength range and 17 on the comparison range.

I fitted the repaired Stage 3 data directly using the saved white geometry and limb darkening, batman, and an ordinary least-squares linear baseline. These are conditional diagnostic fits, without the complete Eureka! clipping and MCMC procedure.

| Mask | Published bin, 3.46545–3.48342 µm | Science bin, 3.44799–3.48264 µm |
|---|---:|---:|
| 15/20 | 3,346 ± 40 | 3,091 ± 30 |
| 7/21 | 3,000 ± 42 | 2,898 ± 32 |
| Proposed combined mask | **2,863 ± 49** | **2,842 ± 33** |

All values are ppm. Mayo's published comparison bin is 2,857 ± 56 ppm.

The extra neighbor mask changes the science bin by approximately **1.7σ beyond the default test**. The result is physically motivated by the detector defect. Agreement with Mayo is corroborating evidence.

### Exact proposed rule — NO-PRECEDENT

1. Obtain the CRDS static pixel DQ mask in the science subarray coordinates.
2. Determine the integer trace center per column from the same smoothed center-of-mass track used for Stage 3 straightening.
3. Flag column \(x\) if any static `DO_NOT_USE` pixel lies within \(|y-y_{\rm trace}(x)|\leq1\).
4. Expand these flags once to \(x-1,x,x+1\). Do not recursively expand.
5. Union this mask with Eureka!'s `mad_sigma=7`, `mad_box_width=21`, `maxiters=5` result, computed once on the science band.
6. Use that identical detector-coordinate mask in the white, science and comparison extractions. Record the surviving columns and effective wavelength in every bin. Flag bins retaining less than half their nominal columns for review.

The static DQ requirement prevents individual cosmic rays from vetoing an entire visit's column.

My reconstructed combined mask removes 56/1,274 columns on WASP-166b, 37/1,440 on HAT-P-30b NRS1 and 36/2,035 on NRS2. Conditional HAT-P-30b fits changed by up to 0.45σ and 0.44σ respectively against 15/20.

**Risk:** this discards good neighboring pixels, changes spectral weighting, and can remove a substantial fraction of narrow comparison bins. The WASP-166b science bin above retains 13 of 19 columns. Test injections through the mask before freezing it. A per-column transit-depth cut would also suppress real narrow absorption and introduce selection bias.

---

## Q3. Light from companions and field stars

The S1600A1 entrance aperture is **1.6″ square**, as stated in Mayo et al., [2501.00609v2, §II](https://arxiv.org/html/2501.00609v2). A centered target has an aperture half-width of 0.8″ and a corner radius of 1.13″. SUB2048's 32 detector rows do not constitute a 3.2″ unobstructed sky aperture.

I found **one potentially important unresolved candidate, HAT-P-26**, and several wide companions that cannot place their direct stellar image inside a normally centered slit.

The following distinguishes verified imaging evidence from actual visit-level dilution measurements. “Negligible direct” means the known source is geometrically outside the slit. I have not measured its diffracted or scattered light.

| Host | Verified companion or field evidence | 3–5 µm assessment and visit treatment |
|---|---|---|
| HAT-P-12 | No AO companion in Ngo et al., [1501.00013, §3.1, Table 2](https://arxiv.org/pdf/1501.00013). | No established dilution. Crouzet §§3.1–3.2 describe no third-light correction. |
| **HAT-P-26** | AO nondetection, but a **4000 K spectroscopic candidate within 54 au** in Piskorz et al., [1510.08062, §4.1.2](https://arxiv.org/pdf/1510.08062). | Potentially inside the extraction. **Unresolved risk**, discussed below. Gressier et al., [2509.16082, §§III.1–III.2](https://arxiv.org/html/2509.16082v1), describe no companion subtraction that I could establish. |
| HAT-P-30 | Companion at 3.856″, additional background source around 10″. Evans et al., [1603.03274, §4.7](https://arxiv.org/pdf/1603.03274). | Negligible direct. Claringbold §3.1 gives no companion correction. |
| HAT-P-1 | Bright binary at 11″. Nikolov et al., [1310.0083, §1](https://arxiv.org/pdf/1310.0083). | Negligible direct. I could not verify a published G395H reduction of 5924/8. |
| HD 189733 | M dwarf at approximately 11″. Boyajian et al., [1411.5638, §2.1](https://arxiv.org/pdf/1411.5638). | Outside S1600A1. Survey visits are NIRCam. Fu et al., [2407.06163, main text around Fig. 2](https://arxiv.org/html/2407.06163v1), correct stellar spots. I did not establish a separate companion correction. |
| HD 209458 | A reported 1.66″ candidate was rejected with NACO follow-up. Faedi et al., [1305.3795, Appendix A(i)](https://arxiv.org/pdf/1305.3795). | No established companion dilution. Survey visits are NIRCam. |
| Kepler-12 | A source 5″ SE, approximately 8 mag fainter in J. Fortney et al., [1109.1611, §3.1](https://arxiv.org/pdf/1109.1611). | Negligible direct. PRISM visits. Holmberg et al., [2611.41912, §2.1](https://arxiv.org/abs/2611.41912), checked in the local paper, describe no third-light correction. |
| NGTS-2 | Gaia and centroid vetting in Raynard et al., [1805.10449, §2.1](https://arxiv.org/pdf/1805.10449). | No close contaminant established. Insufficient evidence for a quantitative limit. Fairman §2 describes no companion correction. |
| TOI-1130 | VLT/NaCo nondetection to 5.7 mag contrast at 1″. Huang et al., [2003.10852, Fig. 2 and accompanying AO analysis](https://arxiv.org/pdf/2003.10852). | No established dilution. Barat Appendix A.1 describes no third-light correction. |
| WASP-15 | Imaging nondetection confirmed by Evans et al., [1603.03274, §5.2](https://arxiv.org/pdf/1603.03274). | No established stellar dilution. Kirk §3.2 has no companion correction. Their Appendix D concerns planetary nightside emission. |
| WASP-39 | No close source in high-contrast imaging or target acquisition. Carter et al., [2407.13893, Methods, White Light Curve Analysis](https://arxiv.org/pdf/2407.13893). | **Explicitly assumed zero dilution** in the joint analysis. |
| WASP-80 | Candidate at 2.132″, contrast 9.25 mag in the SPHERE observations. Bohn et al., [2001.08224, §4.2.13](https://arxiv.org/pdf/2001.08224). | Outside S1600A1. NIRCam requires separate treatment. Triantafillides et al., [2604.13168v3, §3.2.1](https://arxiv.org/html/2604.13168v3), mask a background stellar trace. |
| WASP-94A | Bright binary companion at 15″. Neveu-VanMalle et al., [1409.7566, §2](https://arxiv.org/pdf/1409.7566). | Negligible direct. Ahrer §3.2 describes no companion correction. |
| WASP-96 | Two contaminating field spectra verified in SOSS. Radica et al., [2604.05049, §§II.1–II.2](https://arxiv.org/html/2604.05049v1). | SOSS dilution corrected. No corresponding G395H contamination established. |
| WASP-166 | Nearest Gaia DR2 source 8″ away and 9 magnitudes fainter. Hellier et al., [1811.05292, §3](https://arxiv.org/pdf/1811.05292). | Negligible direct. Mayo Appendix A describes no stellar dilution correction for G395M. |

Key evidence:

- Piskorz §4.1.2: “We detect a candidate companion in this system having an effective temperature of 4000⁺¹⁰⁰₋₃₅₀ K and a projected separation less than 54 AU.”
- Mancini et al., [2205.10549, §2.4](https://arxiv.org/pdf/2205.10549): “The Gaia EDR3 catalogue reports no objects close to HAT-P-26 within 10 arcsec.”
- Carter, White Light Curve Analysis: “Dilution factors for each light curve are fixed to 1, implying we assume no dilution from nearby contaminants on those light curves.”
- Radica §II.2: “to undo the dilution caused by two background contaminants that intersect the target trace.”
- Triantafillides §3.2.1: “Additionally, we masked image rows 180 to 200 in F444W and 200 to 220 in the F322W2 to mask a nearby background star.”

### HAT-P-26 deserves specific attention under a universal rule

The Piskorz separation limit corresponds to approximately 0.40″ at their adopted distance. Gaia's nondetection does not exclude such a close companion. The authors also acknowledge in §5 that starspots can imitate spectroscopic companions.

For scale, assuming a 4000 K, 0.60 solar-radius companion, a 5142 K, 0.816 solar-radius primary, blackbody spectra and full inclusion in the extraction, I calculate a companion-to-primary flux ratio of approximately 0.36–0.39 over 3–5 µm. That would reduce transit depths by **26–28%**. This is an illustrative hypothesis, not a measured dilution or a recommended correction.

**Universal rule — NO-PRECEDENT.** Screen every visit against propagated Gaia positions, available high-resolution imaging, acquisition images and the stacked two-dimensional spectrum. Forward-model any plausible contaminant through the slit, extraction and background. Require the uncertainty in contamination-induced depth changes to be below 0.3 bin errors before accepting the spectrum. Otherwise stop for investigation.

I could not establish numerical 3–5 µm dilution limits for all 15 hosts. Doing so requires visit-specific pointing, roll, source colors and PSF throughput. I would not publish zeros as measured values.

---

## Q4. Correlated noise

**Retain `scatter_mult`, calculate residual binning statistics explicitly, and add a quantitative acceptance criterion.**

There is an implementation discrepancy. `templates/S5.ecf:86` sets `isplots_S5=1`. Installed `fitters.py:521–525` generates the emcee time-averaging plot only at level 3 or above. Neither `white_fit.py` nor `compare.py` computes that curve. The current driver therefore does not itself guarantee the diagnostic described in the brief.

### Published practice

| Approach | Evidence |
|---|---|
| Inspect residual binning without a stated additional inflation | Kirk et al., [2410.08116, §3.2.2 and Appendix A](https://arxiv.org/html/2410.08116v2), and Mayo et al., [2501.00609v2, Appendix A.5](https://arxiv.org/html/2501.00609v2). Mayo reports significant correlated noise in two spectroscopic channels. |
| Explicit correlated-noise inflation | Bennett et al., [2508.10579, §§3.1–3.2](https://arxiv.org/pdf/2508.10579), covering both G395H and G395M: “We then inflate the calculated error bar for that channel in quadrature with the median correlated noise across all bin sizes.” |
| Gaussian process | Alderson et al., [2211.10488, Methods, Fitting pipeline 2 – Tiberius](https://arxiv.org/pdf/2211.10488): “We fitted the spectroscopic light curves using a GP with an exponential squared kernel”. |
| Common-mode correction | Barat et al., [2605.02036, Appendix B.1](https://arxiv.org/html/2605.02036v1), compare divide-white and ordinary linear-baseline fits. |

### Independent residual check

I calculated the RMS binning ratio \(\beta\) from the actual saved emcee white-light residuals in `scratch/w166_diag/both` and `scratch/h30_set1/base`.

| Visit | 5 min | 10 min | 20 min | 30 min | Median over six tested scales |
|---|---:|---:|---:|---:|---:|
| WASP-166b | 1.47 | 1.59 | 1.84 | 1.92 | **1.67** |
| HAT-P-30b NRS1 | 1.18 | 1.30 | 1.15 | 1.21 | 1.19 |
| HAT-P-30b NRS2 | 1.29 | 1.14 | 1.10 | 1.18 | 1.12 |

For WASP-166b the 99th percentile from 1,000 randomly permuted residual sequences was 1.20. Its excess remains after the proposed column mask. Adding linear spatial centroid and width terms in a conditional refit barely changed it.

This is significant even though the median spectroscopic ratio in my conditional fits was approximately unity. White-light correlation can bias the fixed orbital geometry.

### Recommended uniform procedure

1. Retain the fitted positive `scatter_mult` in every light curve.
2. Compute \(\beta_N=s_N\sqrt{N}/s_1\), using sample standard deviations of residuals and nonoverlapping means, at 2, 5, 10, 15, 20 and 30 minutes. Require at least ten complete groups and avoid spanning gaps.
3. Multiply each channel's credible interval by \(\max(1,\mathrm{median}\,\beta_N)\). Apply this to reporting and retrieval uncertainties, not the fitted depth.
4. Stop a visit when a detector's white-light median \(\beta>1.5\) and exceeds the 99th percentile of its permutation null, or when at least 10% of its spectroscopic channels meet that same criterion. Investigate isolated channels individually.

Explicit inflation has **PUBLISHED** precedent. This precise estimator and stopping threshold are **NO-PRECEDENT** survey choices. A universal GP introduces poorly constrained timescale and amplitude choices, particularly for short baselines.

**WASP-166b would stop under this rule.** I would require a correlated-noise white-fit sensitivity test before releasing its spectrum.

---

## Q5. Remaining settings

The archived control files are not unanimous on several settings described in the question. I checked the individual `.ecf` and `.epf` files, including the second WASP-15b reduction and TrES-4b.

| Setting | Recommendation for every applicable visit | Class | Evidence and risk |
|---|---|---|---|
| S3 `ywindow` | **[0,32]** | DEFAULT | Six files use `[1,30]`, the other two `[4,30]` and `[1,31]`. Full SUB2048 retains background and provides more tolerance for displaced traces. Inspect edge-row quality. |
| S2 `slit_y_low/high` | **None / None**, conditional on verifying full detector coverage | NO-PRECEDENT | All six BOWIE Stage 2 files use None. Eureka! otherwise overrides JWST's ±0.55 WCS limits with −1/50. Check actual cutout dimensions and origins on both detectors before adoption. A cropped product would invalidate the current gain and extraction assumptions. |
| S1 NRS2 `ignore_low` | **None** | NO-PRECEDENT | All six BOWIE files use 600, but `group_level.py:143–144` freezes the trace mask below that column. NRS2 is illuminated there. In the HAT-P-30b reconstruction the center changes from about row 7 to 9 over this region. Retain 600 for H NRS1 and 766 for M. |
| S3 `bg_method` | **median on both** | NO-PRECEDENT for the exact setting | Five of six explicit settings are median. `background.py:248–258` confirms it changes rejection scatter. With degree zero the fitted background is a mean. More robust to isolated large pixels. |
| `skip_saturation` | **False on both** | DEFAULT | Four of six Stage 1 files agree. Especially important for bright targets and short ramps. Never infer safety from a faint-star null test. |
| `minmu` | **0.1**, if full white-plus-channel tests are satisfactory | DEFAULT | No checked BOWIE file specifies it. Both installed Eureka! and ExoTiC-LD default to 0.1. High-impact-parameter targets are sensitive. |
| `clip_unbinned` | **False** | DEFAULT | Five published files have True and three False. Claringbold describes binned clipping. Changing the set of valid columns per integration can generate photometric structure. |
| Channel sampler | **50 walkers, 3,000 steps, 1,000 burn initially** | NO-PRECEDENT for channels | Claringbold §3.1.2 specifies this sequence for the white fit. Extend failed chains under a single convergence rule. The archived files vary enormously. |
| `lsq_first` | **True** | PUBLISHED | Kirk et al. §3.2.2 explicitly describe this. Six files say False, two True. Check optimizer failures and prior boundaries. |

Two corrections to the register matter.

**Least-squares initialization.** I could not find a statement specifying this initialization in Claringbold's Eureka! section. Its Levenberg–Marquardt discussion belongs to Tiberius. The correct citation is Kirk et al., [2410.08116, §3.2.2](https://arxiv.org/html/2410.08116v2):

> “the starting parameter values were set to the results of an initial least-squares fit.”

**Limb darkening.** The existing `audit/a4_summary.csv`, recalculated as the difference between its two fixed-geometry fits divided by the radius-ratio uncertainty, gives median changes of **0.46σ on NRS1 and 0.30σ on NRS2** for HAT-P-30b. This is enough to require the complete refit. I would not close `minmu` as negligible based on a comparison that subtracts a detector offset.

For bright visits, retain group-level saturation diagnostics before cleanup. Mayo §II reports using three groups to avoid saturation. I confirmed three groups in the actual WASP-166b products. The calibrated DQ arrays show occasional saturation flags but no persistent saturated core region in my screen. HD 189733b's selected survey visits use NIRCam and need their own instrument-specific assessment.

---

## Q6. Commit review

I inspected `git show bbabd0e`, `git show 966e480` and the relevant parent versions. The revision guard itself was introduced in **52e4f29**. Commit 966e480 changes the queue list and documentation.

I found three concrete defects affecting reproducibility.

| Severity | File and line | Defect |
|---|---|---|
| High | `reduce.py:42,104–110,308`; `targets.toml:27,34,43`; `templates/S2.ecf:8` | **Revision collision.** Commit 52e4f29 already writes revision 2 while using the old 2044 window and skipped wavecorr. bbabd0e changes both without incrementing the revision. A completed product from the earlier commit passes the new guard. |
| High | `queue.sh:112,125,208,229–231` | **Old `.done` markers bypass revision validation.** The queue skips these targets before calling `kept_stage3`. I verified existing `.done` markers alongside unversioned Stage 3 completion records for four targets. Restarting this queue as-is will silently skip them. |
| High | `queue.sh:163–188`; `white_fit.py:172–174`; `reduce.py:385–388` | **Raw reruns leave old downstream products in place.** The move-aside block runs only for a Stage 4 resume. When stale Stage 3 forces a raw rerun, existing Stage 5 directories survive and trigger the explicit refusal. Existing `Stage5_sci` and `Stage5_pub` directories make this reproducible. |

The solution is to version the completion decision, invalidate stale `.done` markers, and move downstream products aside on either rerun path. A fingerprint of effective settings, repairs and software versions would be stronger than a manually maintained integer.

I found no additional numerical implementation defect in bbabd0e's tolerance or Normal-prior changes. `likelihood.py:127–142` independently enforces positive scatter multipliers.

The commit's assertion of unanimous agreement is too strong. In particular one published window ends at 2042, and some published fit settings differ between reductions. That is a provenance correction.

---

## Q7. Other material risks, ranked

Excluding the issues already covered above, I would prioritize the following.

### 1. Detector-dependent offsets and wavelength slopes

Claringbold et al., [2601.13104, §3.3](https://arxiv.org/html/2601.13104v1):

> “We perform a linear fit on the differences, demonstrating a difference in slope of 100 ppm across the whole spectrum.”

The current comparison removes independent constants and reports a slope without enforcing a limit. These operations can conceal changes larger than the sulfur signal being sought.

Retain the existing pass bar, but additionally inspect the unshifted detector difference, the differential slope and the science-grid spectrum. Test retrieval sensitivity to detector offsets and slopes.

### 2. White-light geometry and fixed limb darkening

The project's WASP-39b shared-versus-separate geometry experiment already finds a median change of 0.36σ on NRS1 and a maximum of 0.72σ.

Retain separate detector fits for consistency with BOWIE-ALIGN. Propagate representative white-posterior draws through channel fits and quantify the resulting correlated depth uncertainty. Include the limb-darkening sensitivity test from Q5.

### 3. Baseline and exposure-boundary sensitivity

The installed driver fits only time and listed steps. Mayo Appendix A.5 additionally fits spatial centroid and PSF width. Crouzet §3.2.2 uses position, FWHM and quadratic time dependence.

My WASP-166b diagnostic introducing spatial centroid and width changed one channel by 0.46σ, with much smaller typical changes. I would retain the linear baseline and require a uniform alternative-baseline sensitivity check. Exposure joins deserve special attention when an exposure nearly coincides with transit.

### 4. Missing tilt events and incomplete transits

The width and residual screens are useful. Their documented blind regions and different detector sensitivities remain real. Require a complete transit with usable baseline on both sides and review simultaneous trace, flux and residual diagnostics before acceptance.

### 5. Incorrect limb-darkening passbands on noncontiguous comparison grids

Installed `S4_generate_lightcurves/generate_LD.py:69–73` constructs each passband from consecutive lower edges, using the true upper edge only for the last bin.

The science grids are effectively contiguous, so I found no material science-grid defect here. The saved TOI-1130b comparison bins have discrepancies up to 0.002845 µm between consecutive edges. Recompute coefficients from explicit edge pairs for any noncontiguous grid before interpreting a failed comparison. I could not establish a >0.3σ effect from this particular discrepancy, so it is a lower-priority validation issue.

## Recommended changes

The following is the consolidated list of changes I would make or explicitly ratify before the survey rerun.

| Setting | From | To | Class | Evidence |
|---|---|---|---|---|
| Gain-map repair | On | Keep on | NO-PRECEDENT in papers; upstream fix | JWST source and Eureka! upstream |
| Median-frame repair | On | Keep on, five passes | NO-PRECEDENT | HAT-P-12b recovery; Crouzet §3.1.1 analogue |
| `median_thresh` | 5 | Keep 5, window 13 | DEFAULT threshold | Six of eight controls; bright-star reconstruction |
| `mad_sigma`, `mad_box_width` | 15, 20 | **7, 21** | DEFAULT | Installed Stage 4 implementation and WASP-166b |
| Persistent bad-column mask | None | **Static DQ within ±1 trace row, expand ±1 column** | NO-PRECEDENT | Independent WASP-166b fits; Mayo A.4 |
| Column-mask consistency | Per grid | One mask per detector visit | NO-PRECEDENT | Different mask counts on two grids |
| Companion contamination | No formal rule | Screen all visits; investigate unresolved dilution above 0.3σ | NO-PRECEDENT | Piskorz §4.1.2; Carter Methods |
| Correlated-noise diagnostic | Not guaranteed | Calculate and save per-curve RMS ratios | PUBLISHED | Kirk Appendix A; Bennett §§3.1–3.2 |
| Correlated-noise uncertainty | None beyond multiplier | Median β inflation, floor 1 | NO-PRECEDENT exact rule | Bennett precedent; measured WASP-166b excess |
| Red-noise stop | None | White β >1.5 and significant, or ≥10% affected channels | NO-PRECEDENT | Independent residual tests |
| `slit_y_low/high` | −1, 50 | None, None after coverage verification | NO-PRECEDENT | Six published controls |
| `minmu` | 0.2 | 0.1 after full-fit sensitivity test | DEFAULT | Installed defaults; measurable geometry dependence |
| `lsq_first` | True | Keep True; correct attribution | PUBLISHED | Kirk §3.2.2 |
| Channel chains | 50/3000/1000 | Keep initial length; extend nonconverged fits uniformly | NO-PRECEDENT | Claringbold white-fit settings |
| Stage 3 revision | 2 | Increment immediately; fingerprint effective recipe | NO-PRECEDENT | Revision collision across commits |
| Queue completion | Unversioned `.done` | Validate against effective recipe | NO-PRECEDENT | Existing stale completion markers |
| Downstream cleanup | Resume path only | Both raw and resumed reruns | NO-PRECEDENT | Existing Stage 5 collision |
| Spectrum acceptance | Offset-adjusted comparison | Add absolute, slope and science-grid sensitivity checks | NO-PRECEDENT | Claringbold §3.3; measured geometry changes |