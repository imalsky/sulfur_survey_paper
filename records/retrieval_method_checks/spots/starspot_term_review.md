# Outside review: a starspot term for every planet?

The brief is `starspot_term_review_brief.md`. The answer below is as returned, unedited. Nothing in the method was changed on it.

**I recommend D.** Keep the main retrieval free of stellar contamination parameters, but report a stellar-contamination sensitivity analysis for every planet. One universal spot parameter would provide less protection against bias than it might appear.

### 1. What does the field do? — High confidence

**(a) Population studies.** [Ahrer et al. (2026)](https://arxiv.org/abs/2612.07155), seven hot Jupiters observed with G395H, and [Dubey et al. (2026)](https://arxiv.org/abs/2611.26548), 20 planets with heterogeneous wavelength coverage, fit zero stellar-contamination parameters. Both provide precedent for your baseline.

**(b) Individual planets.** The following are checked examples. Temperatures are in kelvin, U denotes uniform and N denotes Gaussian priors.

| Paper | Stellar prescription |
|---|---|
| [Fournier-Tondreau et al. (2024), HAT-P-18b, SOSS](https://arxiv.org/abs/2310.14950) | PHOENIX. SCARLET fits three parameters, spot fraction U(0,0.5), temperature difference U(−800,−50), photosphere N(4803,80). Preferred POSEIDON model fits eight, including faculae and separate surface gravities. |
| [Krishnamurthy et al. (2025), WASP-107b, SOSS](https://arxiv.org/abs/2505.20588) | Three parameters, spot fraction U(0,0.5), temperature difference U(−1000,−50), photosphere N(4425,70). No faculae. Grid unspecified in the retrieval description. |
| [Gressier et al. (2025), HAT-P-26b, G395H](https://arxiv.org/abs/2509.16082) | Three PHOENIX parameters, fraction U(0,0.5), temperature U(3500,6094), photosphere N(Teff,100). One cool or hot component. Fraction unconstrained. |
| [Pan et al. (2026), WASP-52b, G395H](https://arxiv.org/abs/2609.21810) | Three PHOENIX parameters, fraction U(0,0.5), temperature U(3500,6000), photosphere N(5000,100). Additional faculae tested and unnecessary. |
| [Fu et al. (2024), HD 189733b, NIRCam](https://arxiv.org/abs/2407.06163) | Zero fitted parameters. Fixed 4250 K spots and visit-specific photometric corrections. |

### 2. Is one parameter defensible? — High confidence

Yes, as a sensitivity model. Fix the photosphere at Teff and use [Rackham et al. (2019), equation 1](https://arxiv.org/abs/1812.06184):

\[
T_{\rm spot}=0.418T_{\rm eff}+1620\,{\rm K}.
\]

Fit the covering fraction with PHOENIX contrasts. I would use a half-normal prior with scale 0.03, truncated at 0.20, and repeat with twice the scale. These are my proposed regularising priors. The smallest credible physical fit has two parameters, coverage and temperature contrast, assuming independently known photospheric properties and negligible faculae.

### 3. Will the spectrum constrain it? — High confidence

Usually weakly with G395H alone. Your offset-subtracted templates give χ² of 0.001 for WASP-15b and 0.171 for HAT-P-26b at typical coverage. Even before atmospheric degeneracies, those signals are tiny. WASP-52b demonstrates an exception.

Full SOSS or PRISM coverage helps considerably. **Your actual wavelength cut at 1.02 µm removes much of that leverage.** WASP-39b still gives χ² 7.44, but Kepler-12b gives only 0.56.

Marginalising over spots generally broadens haze, offset and abundance posteriors. S/O should be relatively robust where narrow SO₂ features dominate, more vulnerable where H₂S or inferred water abundance drives it. The bias direction is planet-dependent.

### 4. Can the excluded planets return? — High confidence

One parameter is insufficient. WASP-107b shows strong water–spot degeneracy, HAT-P-18b favours spots plus faculae, and WASP-52b shows epoch-dependent contamination. Reconsider them after dedicated validation.

Keep HD 189733b conditionally. Your predicted −20 ppm shift over 3.7–4.0 µm exceeds three band-mean errors. Use Fu’s visit-specific monitoring constraints on uncorrected spectra. Avoid double correction.

### 5. Principal risks — High confidence

Offsets absorb grey contamination while leaving chromatic slopes and stellar water bands. Haze can conceal these residuals while biasing composition. PHOENIX model discrepancies can themselves compromise corrections ([Rackham & de Wit 2024](https://arxiv.org/abs/2303.15418)). Share coverage between simultaneous detectors, but allow different visits to differ.

### 6. Recommended implementation — Moderate-to-high confidence

Use D with the prescription in §2, independently per visit. Numerically marginalise coverage using precomputed stellar templates alongside the offsets to save GPU time.

Inject realistic and elevated coverages, alternative temperatures, faculae and epoch variability into synthetic spectra at the actual errors. Recover them with both models. Require median log S/O bias below 0.3 posterior standard deviations, calibrated interval coverage and stable population trends. These are proposed acceptance criteria.

Complete the residual calculation for HAT-P-1b and WASP-80b, missing from the existing CSV. Apply the same validation rule to all 15. A published non-detection and an absence of testing carry very different evidential weight.