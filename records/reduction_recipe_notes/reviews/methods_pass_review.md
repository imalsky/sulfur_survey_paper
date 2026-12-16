# Outside review: a referee pass through the methods, and the open decisions

The brief is `methods_pass_review_brief.md`. The answer below is as returned, unedited. Nothing in the method was changed on it.

**I would hold the survey launch.** The largest risks are incorrect fit inputs, chemistry-dependent rejection of posterior support, and insufficient validation of the inferred S/O. The stopped WASP-39b run is valuable diagnostic evidence, but it does not establish readiness.

I inspected both repositories, the reduction products, the saved posterior and the published data archive. I made no file changes.

## Part 1 — Referee review

The **first five** are the objections I would expect a referee to pursue first. Below, M means `methods.md`, E means `extensive_methods.md`, VR means `vulcan-retrieval`, and P means `records/retrieval_method_checks/pre_final_review/`.

1. **Building the fit input — Blocks the survey.** The reduction writes `spectrum/*_R100.csv` containing radius ratios and asymmetric errors. The builder expects `spectra/*.txt` containing depths. Missing files can trigger regeneration using published inputs. All 14 existing survey YAMLs retain interim settings. Implement one tested conversion, require accepted reductions and an immutable input manifest, and prohibit production fallback. `compare.py:64–72`, `build_survey.py:75–86,290–335`.

2. **Sample / The 15 planets — Blocks the survey.** `planets.py:36–76` requests extra G395H visits for WASP-39b, HAT-P-26b and TOI-1130b, omits WASP-39b PRISM and F322W2, includes two HD 189733b eclipses, retains WASP-127b and hardwires four published G395H reductions. Reconcile every observation against `all_jwst_visits.csv`. Moreover, the local Zenodo 25105532 archive contains `Bell_WASP80b_LRS_spot.txt`, 28 bins including 6.5 µm. M:52 is obsolete. Verify release provenance and include that transit under the stated selection rule.

3. **Sampler and warm starts — Blocks the survey.** A history-dependent likelihood threatens nested sampling. Two certified states differ by 39–69 ppm. Reweighting surviving posterior points cannot detect missing modes, and `P/reject_bias.out` assumes locally representative rejected draws. Benchmark against independent cold, higher-cap solves and repeat seeds. Re-solve stratified rejected draws with their sampling-volume weights. Test tighter convergence tolerances and shuffled batches. E:825–849.

4. **Chemistry, radiative transfer, temperature — Blocks the survey.** E:735 claims ≤10 ppm bottom sensitivity above 300 K, contradicted by E:751–753 showing 398–628 ppm at 300 K in the low-opacity, high-mixing corner. At 200 K even the less extreme test reaches 146 ppm. The 100 K floor remains unvalidated there. Demonstrate posterior convergence against deeper columns or restrict the physically validated domain. Report the resulting effective priors.

5. **Checks / Reporting — Blocks the survey.** Changing S/O at fixed atmospheric parameters measures contrast, not recoverability. E:946–976 leaves injections undone and classification thresholds until after fitting. Establish recovery, interval coverage and false detections using noisy injections across hot G395-only, cool methane-rich and broad-coverage cases. Freeze measurement/limit criteria using the surviving physical prior, with prior-extension tests.

6. **Light curves — Blocks the survey.** The implemented driver is behind M:118–131. `templates/S4.ecf:14–17` still specifies 15/20 rather than 7/21. `reduce.py:157–161,332–339` lacks the complete masked-column coverage calculation, ramp selection and crossing treatment. Implement and validate the final recipe before accepting spectra. Include HAT-P-12b's documented SOSS crossing (E:886).

7. **Building the fit input — Blocks the survey.** I reproduced the WASP-39b empty-array crash in `overlap_rule` after the 1.02 µm cut removes SOSS order 2. The builder selects centres despite E:363 requiring whole MIRI bins, and chooses its reference from a restricted subset. Remove empty products before comparisons, use actual bin intervals and select the actual bluest group. `build_survey.py:127–134,329–349`.

8. **Accepting a spectrum — Should fix.** The reductions share photons, so quadrature errors do not calibrate discrepancy significance. A known defective WASP-15b reduction passes; WASP-166b retains an unexplained 38–42 ppm offset. The earlier WASP-96b discrepancy remains unresolved. Freeze comparison products and uncertainties, test slopes and sulfur-band differences explicitly, and resolve discrepancies as required by `oracle.md`. E:260–287,622–687.

9. **Orbit / Light curves / Tilt events — Should fix.** Independently fixed white-light geometry, circular orbits, fixed limb darkening, partial transits and diagonal errors omit coherent uncertainty. Propagate plausible geometry and limb-darkening perturbations, test alternative tilt intervals, and measure time and wavelength covariance. Check dilution for HAT-P-26b. E:222,453–584,611–619.

10. **Atmospheric model / Reporting — Should fix.** The metallicity parameter scales O/H. Independent sulfur enrichment permits S/H up to 30,000 times solar, potentially outside the assumed hydrogen-rich regime. State the elemental parameterization, validate that corner and distinguish input gas elemental ratios from local photospheric and bulk compositions. `config_schema.py:204–222`, E:964–976.

11. **Stellar UV / Limitations — Should fix.** HD 189733b is H₂S-dominated, making it a weak validation of SO₂ photochemistry. Geometry changes SO₂ by approximately four band standard deviations. Fixed mass also has appreciable leverage. Repeat retrieval sensitivities with plausible UV activity, limb structure and mass uncertainties propagated consistently through chemistry and transmission. E:934–945,981–1001.

12. **Sample / Starspots — Should fix.** The unconditional claim of selection before seeing sulfur results conflicts with the evolving pilot programme and subsequent additions. Published spot tests are heterogeneous, and Kepler-12b's epoch-dependent evidence straddles the exclusion threshold. Date the final freeze, identify pilots and specify how epoch evidence counts. M:14–23, E:879–897, VR `notes.md:189–206,1501–1545`.

13. **Sampler and reporting — Should fix.** Equal-weight MultiNest output counts do not establish equivalent nautilus precision. The 1% missed-mode result is experiment-specific. Validate 3,000 effective samples by repeats and require `finished:true` plus recorded successful checks before releasing any report. `warm_checks.py:45–70`, E:813–825.

## Part 2 — Decisions

### A. Cosmic rays

**Choose (i), with 6σ for NIRSpec and NIRCam, 7σ for MIRI. Retain the pipeline's normal switch.**

Moderate confidence. Published precedents include [2507.18722](https://arxiv.org/abs/2507.18722), [2405.11018](https://arxiv.org/abs/2405.11018) and [2407.07965](https://arxiv.org/abs/2407.07965). Validate SOSS and PRISM separately.  
The two-point rerun has finished through Stage 4, at **15/10**, not 10/10. My least-squares comparison gives −32.8/−76.1 ppm against publication.  
Require all three recuts in `recut_test.sh:19–20` to agree within 0.1σ in white depth and predefined sulfur-band contrasts, with no boundary step, and recover injected transits and jumps. This tolerance is my proposal. Choose (ii) if only it passes. Hold if neither passes.

### B. CS₂

**Include the existing HITRAN opacity universally and retain WASP-80b.**

High confidence on inclusion, moderate on abundance accuracy. [2604.13168](https://arxiv.org/abs/2604.13168) reports ln B 8.06 for NIRCam alone and 17.89 combined, using HITRAN.  
I found no publicly available comprehensive hot list in [ExoMol](https://www.exomol.com/data/molecules/), [HITEMP](https://hitran.org/hitemp/) or [NASA Ames](https://ahed.nasa.gov/datasets/da8a6d50dff204e167f08acf4292).  
The existing table is temperature-dependent but missing hot transitions. Calling it a strict lower bound is unjustified. Report S/O sensitivity to omission. The 420 ppm example is a 1,000 K test, not a WASP-80b prediction.

### C. Cold spot-check

**Use the maximum paired standardized mean shift across log O/H, log C/O, log Kzz and log S/O, with a 0.125σ limit.**

Moderate confidence. Keep the 15% certification-loss stop and report quantile shifts and reweighting ESS separately.  
I simulated 10,000 duplicate-aware draws using the saved posterior, empirical certified likelihood differences and approximately 10% random loss. False alarms were 0.86%, with 94% detection of an imposed 0.2σ log-S/O tilt.  
This is project-specific calibration. `P/spot_sim_dups.out:2` gives 21.8% passing the old shift test alone. Neither statistic detects missing posterior support.

### D. Four settled choices

**Keep all four.**

High confidence on retaining bins and solar normalization, moderate on activity and MIRI. Use visit-specific spot coverage in the sensitivity fit and avoid double correction. Flag activity-sensitive conclusions.  
The 10 µm cutoff is defensible if disclosed as data-informed. The WASP-39b diagnostic improves from χ² 47.1/28 to 25.5/20. `P/miri_cut.out:1–6`, `starspot_term_review.md:1–25`.

### E. Clouds

**Keep power law everywhere and add Mie for every MIRI planet, with a power-law-only sensitivity fit.**

Moderate confidence. Silicate structure extends below 10 µm and overlaps SO₂. I measure a 265–294 ppm rise from 5–8 to 8–9.8 µm across the four HD 209458b reductions. [2606.00177](https://arxiv.org/abs/2606.00177).  
The WASP-39b numbers are conditional medians within one model. They do not measure the effect of removing Mie. `P/post_edges.out:14–15`.

### F. Unmodelled species

**Treat HSO as an unresolved opacity systematic. Atomic S and S₂ are probably negligible at R=100.**

Moderate confidence for S and S₂ given sparse atomic transitions and dipole-forbidden S₂ vibrations. Quantitative upper bounds are **not verified**.  
[NIST](https://webbook.nist.gov/cgi/cbook.cgi?ID=C62470717&Mask=800) lists HSO gas bands at 4.30, 9.27 and 9.91 µm. Hot strengths are **not verified**. Report the abundances and repeat inference excluding those regions. Mixing ratio alone cannot establish spectral importance.

### G. Launch decision

**Require three end-to-end pilots before committing the remaining GPU budget.**

High confidence. Use WASP-39b, WASP-80b and one hot G395-only planet. Complete the final absorber screen including CS₂ and C₂H₄, injection recovery, independent chemistry benchmarks and input audits.  
The stopped WASP-39b run had ESS 3,538 and failed certification checks. It cannot serve as a successful pilot regardless of the revised stopping target.