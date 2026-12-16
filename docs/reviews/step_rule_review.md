**Verdict — NOT SOUND as an automatic survey-wide decision rule.** The new statistic is a substantial improvement, and the WASP-39b detection is convincing. But I found a reproducible failure in the iterative fitting loop, and I demonstrated that undetected jumps can bias the delivered R = 100 depths by more than their quoted uncertainties.

I would retain the statistic, fix the iterative fitting and coverage problems, and calibrate the detection rule against the actual residuals before adopting it for the survey.

I read both implementations, the working recipe, the tests, the installed Eureka! model, and the saved fits. I ran independent calculations using the specified environment with `-I -B`. No files were changed.

All file references below are relative to `reductions/`. Integration indices are zero-based.

## 1. SHOULD-FIX — The statistic works, with important qualifications

**Files:** [driver_dev/white_fit.py:64–90](reductions/driver_dev/white_fit.py#L64), [RECIPE_USED.md:106](reductions/RECIPE_USED.md#L106).

Write the filter as

\[
S=\tfrac12 M_{-2}-\tfrac32 M_{-1}
 +\tfrac32 M_0-\tfrac12 M_1.
\]

For a regularly sampled, locally monotonic function, the four medians equal its values at block centers \(x=(-3h/2,-h/2,h/2,3h/2)\), where \(h=W\Delta t\).

| Input | Response |
|---|---:|
| Constant | 0 |
| Step of amplitude \(A\) at the candidate boundary | \(A\) |
| Linear trend \(a+bx\) | 0 |
| Quadratic \(a+bx+cx^2\), monotonic within each block | 0 |
| Cubic \(cx^3\) | \(-3ch^3\) |

The coefficients have vanishing zeroth, first and second moments. Taylor expansion gives

\[
S=-\frac{h^3}{2}f'''(0)+O(h^5).
\]

This is a better smooth-trend rejection property than the documentation claims.

There are three qualifications.

- **Medians are nonlinear.** A quadratic whose vertex lies inside a block need not cancel. I evaluated \(f(n)=(n-98)^2\) at candidate 90. The four medians were \(961,256,16,196\), giving \(S=22.5\).
- **Irregular sampling breaks the cancellation in physical time.** The code uses integration counts. TOI-1130b has gaps of 12.9–14.2 nominal cadences.
- **The step response has sidelobes.** For a noiseless isolated jump, the response is \(A\) within seven integrations of the true boundary, \(-A/2\) at offsets 8–22, and zero farther away. This matters for the time prior in finding 6.

### Limb-darkening and orbit mismatch

To first order, the residual from a misspecified transit is a combination of transit-model derivatives,

\[
r(t)\simeq \sum_j \delta\theta_j
 \frac{\partial F(t)}{\partial\theta_j},
\]

after allowing for the parameters absorbed by the fit. The filter suppresses the locally smooth part of this residual, leaving approximately \(-h^3r'''/2\) under the conditions above.

For example, the small-planet quadratic limb-darkening model contains terms proportional to \(\mu=\sqrt{1-b^2-v^2(t-t_0)^2}\). Its third derivative grows sharply toward the limb. An orbit or timing error can produce similarly sharp structure. Excluding the contact regions is sensible. There is no general guarantee that the remaining mismatch scores below threshold.

I reproduced the documented synthetic mismatch, including the distinction between changing the filter and changing the exclusion.

| Search on the same residuals | NRS1 | NRS2 |
|---|---:|---:|
| Old statistic, unrestricted | 70.66 | 81.37 |
| Old statistic, 30-point contact exclusion | 38.91 | 41.12 |
| Old statistic, **60-point** contact exclusion | 26.45 | 27.71 |
| New statistic, unrestricted | 63.90 | 74.44 |
| New statistic, 60-point contact exclusion | **4.20** | **4.48** |

Both changes contribute materially. The original false-positive example is genuine.

## 2. SHOULD-FIX — The quoted significance is misnormalized

**Files:** [driver_dev/white_fit.py:83–90](reductions/driver_dev/white_fit.py#L83), [RECIPE_USED.md:106](reductions/RECIPE_USED.md#L106).

For independent Gaussian samples with standard deviation \(\sigma\), the asymptotic variance of a median is

\[
\operatorname{Var}(M)\simeq
\frac{1}{4Wf(0)^2}=\frac{\pi\sigma^2}{2W}.
\]

The four blocks are disjoint at a given candidate, and their squared coefficients sum to five. Consequently,

\[
\operatorname{SD}(S)\simeq
\sigma\sqrt{\frac{5\pi}{2W}}.
\]

The code uses the variance appropriate to **means**.

I also calculated the finite-sample result for \(W=15\). The transformed median follows \(U\sim\mathrm{Beta}(8,8)\), so numerical integration gives

\[
E[\Phi^{-1}(U)^2]=0.10169465.
\]

Thus the correct white-noise standard deviation is \(0.713073\sigma\), versus \(0.577350\sigma\) in the code.

**A reported 10 corresponds to approximately 8.10 local standard deviations**, assuming accurately known white noise. The asymptotic answer is 7.98. Neither is an exact Gaussian tail probability because the statistic uses medians and an estimated denominator.

### Expected maximum over a visit

I simulated independent Gaussian visits using the actual overlapping-window statistic and recomputed the point-to-point MAD for each realization. These are in the code's current significance units, before contact exclusion.

| Integrations | Mean maximum, one detector | 95th percentile | Mean maximum, two independent detectors |
|---:|---:|---:|---:|
| 400 | 3.44 | 4.51 | 3.78 |
| 500 | 3.55 | 4.59 | 3.87 |
| 900 | 3.83 | 4.78 | 4.13 |
| 2,750 | 4.30 | 5.13 | 4.56 |
| 9,000 | 4.74 | 5.51 | 4.98 |

I used 10,000 realizations for each short visit and 2,000–4,000 for the longer visits. Applying the actual WASP-39b contact mask reduced its expected single-detector maximum to 3.28.

The existing threshold is very conservative under white noise. I would preserve its numerical detection boundary initially and rename it a **detection score**, or correct the denominator and change the threshold to 8.10. Simply correcting the denominator while retaining 10 would unnecessarily reduce sensitivity.

## 3. SHOULD-FIX — Red noise can defeat the nominal threshold

**Files:** [driver_dev/white_fit.py:85–88](reductions/driver_dev/white_fit.py#L85), [step_test2/WASP-127b/orbit.json:109–125](reductions/step_test2/WASP-127b/orbit.json#L109).

For stationary Gaussian residuals with lag-one correlation \(\rho_1\),

\[
\sigma_{\rm pt}\simeq\sigma\sqrt{1-\rho_1}.
\]

Positive correlation simultaneously reduces the denominator and usually increases the variance of the block medians. The relevant numerator variance is \(w^\mathsf{T}\operatorname{Cov}(M)w\), including correlations between blocks.

Independent simulations of 10,000 AR(1) visits, each with 500 integrations, gave the following results.

| Lag-one correlation | Mean maximum score | Fraction exceeding 10 |
|---:|---:|---:|
| 0.0 | 3.55 | 0 |
| 0.3 | 5.01 | 0.01% |
| 0.4 | 5.81 | 0.08% |
| 0.5 | 6.81 | 1.23% |
| 0.6 | 8.22 | 11.71% |
| 0.7 | 10.36 | 53.93% |

These results depend on the correlation timescale and spectrum. A single lag-one coefficient cannot characterize the risk.

### What the real white curves show

I reconstructed the residuals from Stage 4 and the saved fit parameters, using the `step_test2` fits where available.

| Target | Measured lag-one correlation | Maximum new score after fitted steps |
|---|---:|---:|
| HAT-P-26b | 0.063 / −0.031 | 3.42 / 3.22 |
| HAT-P-30b | 0.052 / 0.087 | 3.53 / 4.49 |
| TOI-1130b | 0.010 / 0.032 | 3.99 / 4.08 |
| WASP-39b | 0.135 / 0.023 | 3.46 / 3.85 |
| WASP-127b | 0.251 / 0.283 | 6.42 / 6.73 |
| WASP-166b | 0.047 | 5.09 |

I additionally randomized the Fourier phases of the fitted residuals, preserving their power spectra, and reapplied the search with the actual contact masks. For WASP-127b, **4 and 19 of 10,000** realizations exceeded 10 on the two detectors respectively. The other tested curves produced no exceedances in 2,000 realizations each.

My assessment is that false triggering is unlikely on most of these visits. WASP-127b deserves particular scrutiny. The phase-randomization experiment assumes stationary noise and cannot establish the real false-alarm probability for intermittent instrumental disturbances.

## 4. BLOCKER — The rule misses scientifically consequential jumps

**Files:** [driver_dev/white_fit.py:74–82](reductions/driver_dev/white_fit.py#L74), [WASP-96b/orbit.json:3–31](reductions/WASP-96b/orbit.json#L3), [RECIPE_USED.md:106](reductions/RECIPE_USED.md#L106).

The excluded region extends approximately **30 integrations on either side of each ingress and egress interval**, in addition to the first and last 30 integrations of the visit.

I calculated the actual eligible candidate indices for NRS1.

| Target | Integrations | Eligible indices |
|---|---:|---|
| WASP-39b | 465 | 30–148, 233–285, 370–435 |
| HAT-P-26b | 481 | 30–129, 206–313, 391–451 |
| TOI-1130b | 2,673 | 30–887, 1005–1694, 1812–2643 |
| WASP-96b | 152 | **30–35 only** |

WASP-96b passes the minimum-length and nonempty-window checks while having **no search coverage anywhere in transit or after transit**.

TOI-1130b has its two large timing gaps at indices 891 and 1782 on both detectors. Both are excluded. These are precisely the boundaries that warrant an independent exposure-jump check.

### How much bias matters at R = 100?

The nominal amplitude threshold is \(10\sqrt{5/15}\sigma_{\rm pt}=5.774\sigma_{\rm pt}\). For HAT-P-26b this is 679/795 ppm. For TOI-1130b it is 1,078/1,224 ppm. Those amplitudes are large compared with the delivered depth uncertainties.

For a small omitted step, after projecting out the fitted baseline, the first-order depth bias is

\[
\Delta D=A\frac{g^\mathsf{T}WP_\perp s}
{g^\mathsf{T}WP_\perp g},
\]

where \(g=\partial F/\partial D\), \(s\) is the unit throughput step, and \(P_\perp\) removes the baseline columns.

I went beyond that approximation. I injected multiplicative jumps into the real Stage 4 white and spectroscopic curves, refitted the shared orbit by weighted least squares, reran the development search, and refitted the R = 100 channels with the resulting fixed geometry.

| Target and injection | Maximum scores | Median depth bias, ppm |
|---|---:|---:|
| HAT-P-26b, −100 ppm at T2 | 3.38 / 3.19 | +50.8 / +50.3 |
| HAT-P-26b, −200 ppm at index 206 | 3.32 / 4.25 | +66.9 / +65.4 |
| HAT-P-26b, −500 ppm at index 206 | 6.19 / 7.81 | +168.9 / +165.4 |
| TOI-1130b, −100 ppm at index 1005 | 4.00 / 4.07 | +49.4 / +48.5 |
| WASP-96b, −2,500 ppm at index 103 | 3.31 / 1.21 | −206.8 / −204.7 |

**Every injection in this table escaped detection.**

For comparison, I calculated median delivered R = 100 depth uncertainties of 49/73 ppm for HAT-P-26b and 32/49 ppm for TOI-1130b.

A reasonable practical answer is that **a 100–200 ppm unmodelled jump can already matter**, depending on its phase. An achromatic bias may largely shift the reference radius. Detector-dependent or wavelength-dependent jumps can distort spectral features and relative detector levels.

I also tried fitting steps at both actual TOI-1130b gaps without injecting anything. The median R = 100 depths changed by −104/−3 ppm. This is a sensitivity result, not evidence that real jumps occurred. Those additional parameters are strongly degenerate with the transit and baseline.

**Required fix:** Check known exposure boundaries separately, record phase coverage, flag visits with inadequate coverage, and validate detection completeness against a depth-bias tolerance. A local 10-score search alone cannot establish that a spectrum is free of consequential jumps.

## 5. NOTE — The throughput model is reasonable, and WASP-39b is a convincing detection

**Files:** [driver_dev/white_fit.py:124–131](reductions/driver_dev/white_fit.py#L124), [driver_dev/reduce.py:206–232](reductions/driver_dev/reduce.py#L206), [step_test2/WASP-39b/orbit.json:130–185](reductions/step_test2/WASP-39b/orbit.json#L130).

I verified the installed Eureka! `StepModel.py`, lines 38–49 and 163–171. It subtracts the first time and adds the active step amplitudes to unity. The new white model and Stage 5 convention agree.

A shared time and wavelength-dependent amplitude are physically sensible for a mirror tilt. The PSF and extraction throughput can change differently across wavelengths. This treatment is consistent with the published [WASP-39b G395H analysis by Alderson et al.](https://www.nature.com/articles/s41586-022-05591-3).

Using the archived no-step white fit, I independently recovered scores of **36.80/22.71**. The new fit gives −2,895/−2,621 ppm at index 270. The production fit gives −2,897/−2,620 ppm at the same integration.

### Degeneracy

I directly measured the correlations in all 60 saved WASP-39b Stage 5 posterior chains.

| Median posterior correlation | NRS1 | NRS2 |
|---|---:|---:|
| Step amplitude versus transit depth | −0.232 | −0.224 |
| Step amplitude versus baseline slope | −0.864 | −0.864 |

The depth degeneracy is modest here. The baseline-slope degeneracy is substantial. An event closer to second or third contact can be much worse. I obtain a predicted depth-step correlation magnitude of approximately 0.82–0.84 near those contacts for HAT-P-26b.

The archived WASP-39b spectra without the step have median depths **379/347 ppm shallower** than the current production spectra. This confirms the scientific importance of fitting the event.

### SHOULD-FIX — Handle the partially affected integration

At index 270, the production white-model residual is +1,189/+978 ppm. The preceding and following samples are much closer to zero. This is consistent with a transition during an integration.

Removing that single integration in my spectroscopic least-squares refits changed median depths by +13.3/+10.5 ppm, with individual changes reaching about 28 ppm.

I would mask the transition integration or fit an exposure-integrated step and propagate the timing uncertainty when it spans multiple possible integrations.

## 6. BLOCKER — The iterative search can fit the same event three times

**Files:** [driver_dev/white_fit.py:142–159](reductions/driver_dev/white_fit.py#L142), [196–224](reductions/driver_dev/white_fit.py#L196), [step_test2/synthetic.py:23–46](reductions/step_test2/synthetic.py#L23).

I extended the supplied `LD mismatch + tilt in transit` case through the actual iterative fitting logic in memory, using 50 walkers, 3,000 steps, 1,000 burn-in and the synthetic test's seed.

The data contain exactly one −2,500 ppm jump, at index 210.

| Steps already fitted | Fitted step indices | Next maximum scores |
|---:|---|---:|
| 0 | — | 156.21 / 187.93 |
| 1 | 210 | 30.54 / 35.96 |
| 2 | 210, 210 | 31.47 / 39.56 |
| 3 | 210, 210, 210 | 31.38 / 29.33 |

**The loop reaches its fourth-trigger failure branch.**

The first fit estimates approximately −2,913/−2,916 ppm. The limb-darkening mismatch biases the fitted step amplitude, leaving a compensating discontinuity in the residual. The search rediscovers that discontinuity. Coincident step columns are linearly dependent, so adding another step cannot resolve the underlying mismatch.

The clean tilt-only case recovered index 210, amplitudes −2,489/−2,490 ppm and final scores 2.87/3.51. The failure specifically involves model mismatch interacting with the iterative procedure.

Require distinct, identifiable change points. A persistent residual at an existing step should trigger a model-adequacy diagnostic, including a check of limb darkening, rather than consume another step slot.

### Additional implementation findings

| Severity | File and lines | Finding |
|---|---|---|
| SHOULD-FIX | `white_fit.py:210–217` | The ±10-cadence prior can exclude the true event when a sidelobe wins. I injected a +2,000 ppm jump at index 10 with 20 ppm noise. The search reported **−998 ppm at index 30**, score 87.9. The resulting prior excludes index 10. |
| SHOULD-FIX | `white_fit.py:216–217` | Each detector's starting amplitude comes from its own strongest candidate, potentially at an entirely different time. Initialize amplitudes at the selected common boundary. |
| SHOULD-FIX | `white_fit.py:142–158` | The step-time likelihood is piecewise constant between samples. Powell and continuous ensemble sampling can struggle with separated modes. Explicitly profile or marginalize discrete integration boundaries. |
| SHOULD-FIX | `white_fit.py:155–158,199–202` | Componentwise posterior medians need not represent a jointly probable model, especially with correlated or coincident steps. Use a representative joint fit for detection and evaluate stability across posterior draws. |
| SHOULD-FIX | `white_fit.py:85–88` | Zero MAD produces `NaN` or infinity. I reproduced `NaN` on a constant residual series. Explicitly reject nonpositive or nonfinite scales and ensure positive input errors. |
| SHOULD-FIX | `white_fit.py:144–153,234–249` | The optimizer's success flag is ignored. Autocorrelation is recorded with `tol=0`, without a convergence criterion. The new WASP-39b fit retains only about 17–20 estimated autocorrelation times per walker. |
| SHOULD-FIX | `white_fit.py:148–153,248` | `default_rng(SEED)` seeds the walker initialization. The installed emcee initializes its proposal RNG from NumPy's global state. The recorded seed therefore does not fully reproduce the fit. |
| NOTE | `reduce.py:214,218,229` | Legacy HAT-P-26b and TOI-1130b orbit files lack the `steps` key. Re-rendering Stage 5 directly from those files would raise `KeyError`. |

The contact equations, inclusive window bounds, parameter indexing, shared time origin, and maximum-of-three loop limit otherwise check out.

## 7. SHOULD-FIX — The tests demonstrate the original failure but do not protect the full procedure

**Files:** [synthetic.py](reductions/step_test2/synthetic.py#L23), [synth_grid.py](reductions/step_test2/synth_grid.py#L23), [synth_profile.py](reductions/step_test2/synth_profile.py#L24), [additive/check.py](reductions/step_test2/additive/check.py#L28), [guards/check.py](reductions/step_test2/guards/check.py#L23).

| Test | What it actually establishes |
|---|---|
| `synthetic.py` | Reproduces the original false trigger and demonstrates improved first-pass detection. It never refits a detected event. |
| `synth_grid.py` | Compares the same imported statistic with and without the contact exclusion. Its `old` variable does not invoke the old filter. |
| `synth_profile.py` | Computes the old two-block statistic manually. It does not evaluate the new four-block profile. |
| `additive/check.py` | A useful algebraic comparison with the installed Eureka! model. It mocks the optimizer and sampler and manually duplicates the EPF rendering. |
| `guards/check.py` | Exercises short-series and no-window refusals, among other guards. It does not demand that the expected exception occurred. |
| Real visit outputs | Useful empirical checks of a strong known tilt and several apparent negatives. They cannot establish completeness for unknown weak events. |

None of these scripts contains numerical assertions that enforce the intended outcomes. The saved `synth_new.txt` also represents an intermediate implementation. `synth_new2.txt` matches the current development statistic.

The most important missing regression is the exact combined synthetic case run through detection, refitting, termination and recovered-depth verification. **That test would currently fail.**

I would add automated assertions for the analytic filter response, white-noise normalization, correlated-noise maxima, event recovery across transit phase and amplitude, duplicate-event rejection, and the actual rendered Stage 5 configuration.

## What I could not establish

- I did not rerun Eureka! Stages 1–5 or the atmospheric retrieval. The injection and masking experiments used independent weighted least-squares refits with the real Stage 4 data, channel limb darkening and corresponding model structure.
- I did not establish that TOI-1130b or WASP-96b actually contains an undiscovered instrumental jump. The coverage and injection results demonstrate vulnerability.
- I did not establish a universal red-noise false-alarm probability or certify posterior convergence from the saved white-fit summaries.

**Recommendation:** Keep the WASP-39b step and the new four-block statistic. Before promoting `driver_dev`, fix duplicate detections, add explicit exposure-boundary and coverage checks, calibrate the score, and require end-to-end injection recovery at the depth precision relevant to the retrieval.