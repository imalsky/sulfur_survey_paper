# Review of the limb-darkening rule

An outside review (read-only) of which limb-darkening rule the survey should use, given the measured step in
`records/reduction_checks/baseline_w15/limb_step.log`. The brief is `limb_darkening_review_brief.md`.

1. **What the field does — high confidence.** There is no consensus. Both fixed and fitted coefficients have strong published precedents.

   | Mode | Published spectroscopic treatment |
   |---|---|
   | G395H | [Claringbold et al. (2026)](https://arxiv.org/abs/2601.13104), HAT-P-30b, fixed both to Stagger. [Kirk et al. (2025)](https://academic.oup.com/mnras/article/537/4/3027/8002867), WASP-15b, fixed both in Tiberius and reported fixed \(u_1\), free \(u_2\) in Eureka!. |
   | G395M | [Crouzet et al. (2025)](https://arxiv.org/html/2507.18722v1), HAT-P-12b, fixed both to Stagger. [Mayo et al. (2025)](https://arxiv.org/html/2501.00609v1), WASP-166b, fitted both with independent uniform [0,1] priors. |
   | PRISM | [Rustamkulov et al. (2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9946832/) fitted an empirical offset to theoretical \(u_1+u_2\), then fixed that combination and fitted \(u_1-u_2\). |
   | NIRCam | [Zhang et al. (2025)](https://arxiv.org/pdf/2410.22398), HD 189733b, fixed Stagger \(u_1\), flat prior on \(u_2\) in both filters. [Triantafillides et al. (2026)](https://arxiv.org/html/2604.13168v3), WASP-80b, fixed both after empirically correcting MPS2 \(u_1\). |
   | MIRI LRS | [Grant et al. (2023)](https://arxiv.org/abs/2310.08637) fixed both in ExoTiC-MIRI. [Powell et al. (2024)](https://arxiv.org/pdf/2407.07965) used Stagger-centred Gaussian priors of width 0.1 in Eureka!. |
   | SOSS | [Radica et al. (2026)](https://arxiv.org/html/2604.05049v1) fitted both with Stagger-centred Gaussian priors of width 0.2, also for G395H. |

   Particularly relevant is [Carter & May et al. (2024)](https://arxiv.org/pdf/2407.13893). They fixed both across G395H, PRISM, F322W2 and SOSS. This improved agreement between binning procedures.

   Directly carrying empirical white-light coefficients into every channel has precedent in [Bouwman et al. (2023)](https://iopscience.iop.org/article/10.1088/1538-3873/acbc49) for MIRI LRS, although on a smaller planet. Empirical wavelength-dependent calibration is a separate approach.

2. **WASP-15b measurement — high confidence on method, moderate on interpretation.** The paired least-squares experiment is sensible. I found no sign error. Both archived EPFs confirm your account. Four qualifications matter.

   - `diff.std()` gives scatter about the mean, technically different from RMS.
   - The quoted 2.02σ uses published depth errors. It is not the significance of a paired difference between fits to identical observations.
   - Fits are unweighted, omit the published Gaussian priors and impose different nuisance-parameter bounds.
   - The script assumes matching times and wavelength grids across products without checking them.

   A reduction of 0.03 in \(u_2\) is physically plausible. [Sing et al. (2026)](https://iopscience.iop.org/article/10.3847/1538-3881/aea21e) find systematic departures from theoretical limb darkening across FGK stars. But fixing \(u_1\) forces its errors into \(u_2\). Geometry and baseline errors do likewise. I would not attribute this particular offset to stellar physics yet.

3. **Recommendation — (b), fixed \(u_1\), free \(u_2\). Moderate confidence.** Your baseline rule favours this choice. The existing experiment has not demonstrated that freeing \(u_2\) is defective. Fitting both independently is particularly vulnerable in noisy or grazing transits. Fixing both transfers stellar-model errors directly into depth and geometry.

   **Cheap deciding test.** Reuse Stage 4 products for WASP-15b, high-impact HAT-P-30b, WASP-166b and cool WASP-80b when available. Compare all three prescriptions, refitting white geometry consistently each time. Inject flat and SO₂-bearing spectra into time-block-resampled residuals, using alternative stellar intensity profiles. Measure recovered band bias, uncertainty coverage and boundary hits. Repeat with geometry held common to isolate its contribution. Adopt (a) if (b) demonstrably biases recovery.

4. **SO₂ risk — moderate confidence.** Expect mostly smooth shifts, with genuine potential for chromatic bias. The entire G395H band lies on NRS2. Its +0.2 ppm mean says little about local bias. The 27.1 ppm scatter survives constant-offset removal. Calculate the change in band depth relative to adjacent continuum directly. The supplied log cannot establish whether those changes are coherent.

5. **Other concerns — high confidence.** Test `minmu` 0.1 versus 0.2 through the complete white-plus-channel fit. Your HAT-P-30b result already warrants this. Record the actual nearest Stagger grid point, especially for cool and metal-rich hosts. Uniform [0,1] on \(u_2\) excludes negative values and permits \(u_1+u_2>1\). Check posterior truncation carefully. [Coulombe et al. (2024)](https://arxiv.org/abs/2409.03812) demonstrate wavelength-dependent biases from restrictive limb-darkening parametrisations.

I reviewed the code and recorded results without rerunning the fits or changing files.