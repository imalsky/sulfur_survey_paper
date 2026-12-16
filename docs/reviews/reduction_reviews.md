# Outside reviews of the reductions

Each review is left as written, with the brief it answered after it.

## Independent review of the reduction driver (per-detector white-light fit, tilt events, chain floor)

Brief: `driver_review_brief.md`. The review read `reductions/driver/`, `reductions/tests/`, the installed Eureka!
1.4 and emcee sources and the saved papers, and ran short calculations; it changed no file. It read the driver
check while that was still running: WASP-39b had finished, HAT-P-12b had finished only its white-light fit.

### Plain summary

The new white-light fit does what its docstrings say. In Eureka! 1.4, setting t0, inc and a to 'white_fixed' while
skipping every channel gives the same fit as making those three parameters 'free' with the uniform priors in the
parameter file. Nothing is carried over or written that the driver does not expect.

The tilt-event handling is correct in code:

- removing integration i, the step's time zero, and the "time >= steptime" rule all work together;
- there is no off-by-one error;
- the clip does not shift anything that white_fit.py or compare.py reads.

The chain-length reshape matches how emcee flattens the chain, and Eureka! uses 50 walkers.

On the check run, WASP-39b passes the comparison bar on both detectors. Its numbers match the old joint fit.

Four things are wrong or weak: one mislabelled value in the output; one check that can never fire; tests that
would pass a broken statistic; two screens that cannot see several realistic cases.

Two choices differ from what the papers state: one integration removed instead of Alderson's three, and the step
time fixed by hand instead of fitted.

### Bugs and wrong claims (most serious first)

**1. The two screens cannot see several real cases.** (Verified from code. The scores come from short synthetic
runs of the driver's own `step_sigma`, with noise set to the measured residual scatter of 142 ppm on WASP-39b
NRS1.)

Cases where a real tilt event passes both screens unseen:

- **Near the ends of the visit.** `step_sigma` (white_fit.py:58) is NaN for the first 30 integrations and the
  last 29, so both screens are blind there. That is 59 of 465 integrations on WASP-39b.
- **Within 30 integrations of a listed event.** The width screen masks +-30 integrations around a listed event
  (white_fit.py:73-74).
- **A listed integration that is slightly wrong.** Nothing checks that a listed integration is correct, and
  `listed_event_sigma` is recorded but never tested (white_fit.py:71). If the listed time is late by k
  integrations, the residuals keep a block of k points at about -2950 ppm. The residual screen scores such a
  block at a median of 3.3 for k=1, 3.9 for k=5, and at most 7.4 for k=7, all under the limit of 10.
- **A small event.** An unmodelled white-light step scores a median of 4.3 at 300 ppm, 6.4 at 500 ppm and 9.9 at
  800 ppm. So steps below about 800 ppm usually pass the residual screen. These scores are upper bounds, because
  the fit absorbs part of a step through c1, t0, a/R* and Rp.
- **Weak in the trace width.** The width screen scores the known WASP-39b event at only 3.35 on NRS2
  (orbit.json). The KELT-7b paper (2509.12479, line 184) says its tilt event "was not clearly visible in the
  FWHM or positional tracers".

Cases where a healthy visit would be stopped (inferred):

- **Correlated noise.** `sigma_pt` is a point-to-point scatter, so correlated noise in the width or the residuals
  inflates the score. TOI-1130b NRS2 already reaches 6.2 against a limit of 8.
- **Time gaps.** The statistic counts integrations, not time. A gap with a re-settling ramp or a width change at
  an exposure boundary scores like a step.
- **Starspots and flares.** A spot crossing or a flare leaves a step-like residual, and the error message then
  tells the user to list it as a tilt event.
- **Model mismatch at the contacts.** `residual_screen` has no exclusion around ingress and egress. HAT-P-12b's
  largest value (4.3) sits 18 minutes before first contact, which suggests contact mismatch already drives it.
  The earlier review (`step_rule_review.md`) shows mismatch at the contacts scoring 64-74 without an exclusion.

**2. `t_bmjd` in residual_screen is not BMJD.** (white_fit.py:91-96; verified.) Eureka!'s table time is
`lc.time - time_offset` (s5_fit.py, `time = lc.time.values - offset`). orbit.json stores `"t_bmjd": 0.9516`, and
the error message reports that value as "BMJD". It needs `+ time_offset`, or the label should change.

**3. The walker-count guard can never fire.** (reduce.py:268; verified.)

- Kept steps are 3000 - 1000 = 2000. 2000 x k is a multiple of 50 for every walker count k, so the modulo test
  cannot catch a wrong walker count.
- In practice this does not matter with the current settings. In `initialize_emcee_walkers` (fitters.py:840-843),
  with only uniform priors, `in_range2` is all True. So `pos[in_range+in_range2]` keeps every walker, and the
  count stays at `run_nwalkers` (checked with a 5-line snippet).
- The saved white chains hold 100000 = 2000 x 50 samples, and no log contains "walkers instead".
- The reshape itself is right: emcee's `get_value(flat=True)` (backends/backend.py:53-57) flattens a (steps,
  walkers, dim) array in C order, and `integrated_time` expects (steps, walkers, dim).

**4. Tests that cannot fail as intended.** (Verified by a mutation run in memory; no file was changed.)

- **test_step_sigma, line 40.** With the statistic replaced by a plain two-block difference (`m0 - mm1`), which
  has no trend cancellation, the trend still scores 3.39, under 6. The argmax still lands at 270, and the score
  is 16.3 against an expected 13.9, inside the 20% tolerance. All asserts pass. The test's trend (0.75 per block)
  is too small to test the cancellation.
- **steptime assert, test line 90.** It repeats the code's own formula `time[EVENT]-time[0]`, so it cannot catch
  a wrong time-zero convention. Only the real output proves the convention: in the WASP-39b white table, the step
  column changes from 0 to the step value exactly at the first row after the clipped integration.
- **Channel pass with an event.** The channel half of the test (line 96) uses `tilt_events=[]`. The channel pass
  with an event, which is what WASP-39b actually runs, is never rendered in a test.
- **Never driven to fail.** No test makes the compare.py stale-file guard (compare.py:38) or the channel chain
  floor (compare.py:55) fail. The fake chains in test_pass_bar are white noise, with a ratio near 200.
- **test_tilt_screen is adequate.** Narrowing the exclusion to +-15 integrations makes it fail (score 10.0),
  though +-22 would still pass.

**5. Minor.**

- **Masked points.** In residual_screen (white_fit.py:89), a masked point comes back as a number through
  `np.asarray`, not NaN. In an in-memory ECSV round trip the masked residual read back as 0.0. So the finite
  check at line 53 cannot see masked points. This is harmless for a median statistic unless many points are
  masked.
- **Source not enforced.** `source` in tilt_events is documented as required but never checked.
- **Silent default.** `s.get("t0_start_bjd", 0.0)` at white_fit.py:107 is a silent default.
- **Stale file name.** queue.sh:169 moves `orbit_failed.json` aside, but no code writes that file.

### Answers to the brief's questions

**(i) Is anything carried over in the white fit?** No (verified).

- `group_variables` (fitters.py:1287-1291) treats any ptype containing 'white' exactly like 'free', with the
  parameter file's U bounds.
- After the fit, `fit_channel` (s5_fit.py:1032-1070) only turns the white parameters into 'fixed' or N priors for
  the channel loop. Every channel is skipped, so nothing uses them.
- The extra files written are `S5_emcee_lsq_fitparams_white.csv`, which the driver's glob correctly excludes, and
  `_white_Meta_Save`.
- `S5_emcee_fitparams_white.csv` is the right file. Its columns (Parameter, 16th, 50th, 84th; fitters.py:442-445)
  are read correctly.
- The limb darkening is the Stage 4 white-light set. The log shows u1 = 0.104538 and u2 = 0.118787, equal to
  `exotic-ld_quad_white` in the LCData file.
- `meta.nints` is not updated after the clip in the single-light-curve path. That is harmless: for one channel,
  `get_trim` slices 0:465 on 464 points.

**(ii) Does manual_clip shift any time zero?** No (verified).

- `util.manual_clip` (util.py:268-274) builds its mask on the original indices, so `[[i, i+1]]` removes exactly
  integration i. It removes it from every time-dependent variable, including mask, mask_white and the centroids,
  before the time offset is subtracted.
- StepModel's zero is `time.data[0]` (StepModel.py:41). That is the first integration, unchanged unless i = 0,
  and the channel mask does not move it.
- PolynomialModel uses the masked mean (line 47). It shifts negligibly and only affects c0 and c1, which nothing
  reads.
- batman's t0 is relative to `time_offset`, which the clip does not change.
- compare.py reads only rp and scatter_mult.
- On the real output, the step applies from integration 271 onward.

**(iii) Does the chain reshape match Eureka! and emcee?** Yes, and Eureka! uses 50 walkers (see item 3).

- The floor of 10 is defensible against gross failure only. It is not evidence of convergence: emcee's own
  default is `tol=50` (autocorr.py:49), and with `tol=0`, short chains underestimate tau.
- Measured ratios: white fits 30.8 and 28.9 (WASP-39b), 31.1 (HAT-P-12b); WASP-39b channels 37.3-44.7 on the
  science grid; shortest 37.4 and 38.0 on the published grid. These are slightly below the "38-46" in the
  comment at reduce.py:33.

**(iv) The screens.** See item 1. The statistic's arithmetic is right: a step keeps its size, a linear trend
cancels, and "about 1.25 x true sigma" matches sqrt(pi/2). The +-30 exclusion covers every candidate that a
listed jump can affect. The scores quoted in the comments match the check run: 12.11 and 3.35 for the width;
3.44, 3.88 and 4.30 for the residuals.

**(e) compare.py.** The orbit block reads keys that exist in orbit.json. The stale-file guard compares only the
mtimes of the fitparams files against orbit.json, which is adequate for the queue's order. The chain floor works
on real chains. WASP-39b passes on both detectors:

| Detector | Offset, new | Offset, old | Median abs resid / sigma | Error ratio |
|---|---|---|---|---|
| NRS1 | -0.1 ppm | -19.4 ppm | 0.24 | 0.95 |
| NRS2 | -8.8 ppm | -14.7 ppm | 0.19 | 1.00 |

### Departures from stated published choices

- **Alderson et al. 2023, Eureka! pipeline 11** (2211.10488.txt:752-754): "the three integrations during the tilt
  event clipped", with the step time taken from the NRS1 white-light fit and both limb-darkening coefficients
  fitted. The driver removes one integration, matching only their ExoTEP pipeline ("removed the first point",
  line 673). In the check's WASP-39b white residuals, integration 271 is +176 ppm on NRS1 and +174 ppm on NRS2,
  about 1 sigma and the same sign: a weak hint of a partly affected integration.
- **KELT-7b, a BOWIE-ALIGN Eureka! reduction** (2509.12479.txt:190): "We further fit for the step time and step
  amplitude", per detector, then fixed the time for the channel fits. The driver fixes the step time by hand.
- **Fixing both limb-darkening coefficients** matches HAT-P-30b. It departs from Alderson's pipeline 11 and from
  KELT-7b.

### What the papers do not say

- **Integration 270.** Alderson et al. do not give it. A grep for "270" and "integration #" finds nothing; the
  paper says only "~3 integrations". Citing Alderson for the number in targets.toml and RECIPE_USED.md overstates
  the source.
- **Trimming at the start.** BOWIE-ALIGN does not say whether integrations are trimmed. The first WASP-39b
  residuals are -1061 ppm (NRS1) and -988 ppm (NRS2), untrimmed, and inside both screens' blind zone. Alderson's
  other pipelines dropped 10-15 integrations.
- **Step prior.** The +-0.1 bound and the uniform prior shape are not stated.
- **Screens.** No paper uses an automatic stop rule. The ExoTEP pipeline used a running median of the PSF width
  only to locate the event.

### Other numbers from the check run (WASP-39b, measured)

- **NRS1 vs NRS2 mid-transit times.** They differ by 9.2e-5 d (8 s), about 3.0 sigma combined. This is allowed,
  since the detectors are fitted separately.
- **New vs old fit.** NRS1 t0 is 3.9 s earlier than the old joint fit, and a/R* is 11.449 against 11.434.
- **HAT-P-12b.** Its t0 is within 0.6 s of the published mid-transit time.
- **Channel step sizes** range from -4057 to -1844 ppm on NRS1 and -3001 to -2144 ppm on NRS2.

### Not checked

- HAT-P-12b's channel fits and comparison, which had not finished.
- The other five visits (TOI-1130b, WASP-127b, WASP-96b, HAT-P-26b, WASP-166b). The gap and red-noise cases in
  item 1 are inferred.
- Integration 270 against guide-star data.
- The numbers in RECIPE_USED.md beyond the tilt rows.

### The brief this review answered

You are an independent reviewer of a JWST transit-spectroscopy reduction driver. Read-only: change no file.

Folder: /home/imalsky/VULCAN_Project/sulfur_survey_paper/reductions
- driver/reduce.py, driver/white_fit.py, driver/compare.py, driver/queue.sh, driver/targets.toml,
  driver/templates/S5.ecf and S5.epf, tests/test_driver.py: the code under review (Eureka! 1.4 wrapper).
- driver_dev/white_fit.py: the EARLIER custom joint white-light fit that this change replaces. For comparison only.
- RECIPE_USED.md "Survey reductions": the settings table.
- recipe_notes/recipe.md and recipe_notes/reviews/: what the BOWIE-ALIGN papers (Eureka! G395H reductions) state.
- recipe_notes/downloads/2211.10488.txt: Alderson et al. 2023 (WASP-39b G395H; the tilt event).
- The installed Eureka! source: /home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages/eureka
  (S5_lightcurve_fitting/s5_fit.py, fitters.py, models/StepModel.py, lib/util.py manual_clip).
- Scratch test outputs of the new code on kept Stage 3-4 products:
  /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/driver_test/<Planet>/ (orbit.json, <det>/Stage5_white/,
  logs/). The old results are in /home/imalsky/VULCAN_Project/sulfur_survey_paper/reductions/<Planet>/orbit.json.

What changed:
1. The white-light fit is now Eureka!'s own, one detector at a time: an S5 call on the Stage 4 science light curves
   with t0, inc and a set to 'white_fixed' and every spectroscopic channel skipped (white_fit.py + render_s5 in
   reduce.py). The channel fits then hold each detector's t0, a/R*, inc fixed at its white-light medians.
2. Mirror tilt events are no longer searched for and fitted automatically. They are listed by hand in
   targets.toml (tilt_events) with a source; each becomes a Eureka! `step` (size free, time fixed) and the listed
   integration is removed with `manual_clip`. Two screens stop a target on an unlisted step: the Stage 3 trace
   width before the fit, and the white-light residuals after it.
3. A chain-length floor (reduce.chain_over_tau) on the white-light and channel fits.

Please check independently, from the code and the Eureka! source, and say for each point whether it is right,
wrong, or cannot be told:
a. Does the 'white_fixed' route do what the docstrings claim in Eureka! 1.4: which parameters are free in the
   white-light fit, with which priors; is anything shared or carried over in a way the code does not expect when all
   channels are in skip_channels? Is `S5_emcee_fitparams_white.csv` the right file and are its columns read
   correctly? Are the limb-darkening coefficients of the white fit the Stage 4 white-light ones?
b. manual_clip and steptime: are the index convention ([i, i+1] removes integration i), the time zero of the step
   model and the 'time >= steptime' rule handled correctly by render_s5, in the white pass and the channel pass?
   What happens to the Stage 4 mask and to the time axis after the clip? Any off-by-one?
c. chain_over_tau: is the reshape of Eureka!'s saved flat chain into (steps, walkers) correct for how Eureka!
   saves it? Is using it as a refusal floor at 10 defensible?
d. The two screens (step_sigma, tilt_screen, residual_screen): correctness of the statistic and of the exclusion
   around listed events; cases where a real event would pass both screens unseen; cases where a healthy visit would
   stop. The trace-width screen scores the known WASP-39b event 12.1 on NRS1 and 3.3 on NRS2.
e. compare.py: the per-detector orbit block, the stale-file guard, the chain floor on channels.
f. Anything in this change that departs from what the BOWIE-ALIGN papers or Alderson et al. 2023 state they did,
   with the passage. Separate "departs from a stated published choice" from "the papers do not say".
g. Bugs, wrong comments, or tests in tests/test_driver.py that cannot fail.

Answer in plain technical English, findings first, most serious first, each with file:line and how you checked it.
Mark each finding as verified (you read or ran it) or inferred. Do not restate the code.

**Verdict — NOT SOUND as an automatic survey-wide decision rule.** The new statistic is a substantial improvement, and the WASP-39b detection is convincing. But I found a reproducible failure in the iterative fitting loop, and I demonstrated that undetected jumps can bias the delivered R = 100 depths by more than their quoted uncertainties.

I would retain the statistic, fix the iterative fitting and coverage problems, and calibrate the detection rule against the actual residuals before adopting it for the survey.

I read both implementations, the working recipe, the tests, the installed Eureka! model, and the saved fits. I ran independent calculations using the specified environment with `-I -B`. No files were changed.

All file references below are relative to `reductions/`. Integration indices are zero-based.

### 1. SHOULD-FIX — The statistic works, with important qualifications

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

#### Limb-darkening and orbit mismatch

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

### 2. SHOULD-FIX — The quoted significance is misnormalized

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

#### Expected maximum over a visit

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

### 3. SHOULD-FIX — Red noise can defeat the nominal threshold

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

#### What the real white curves show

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

### 4. BLOCKER — The rule misses scientifically consequential jumps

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

#### How much bias matters at R = 100?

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

### 5. NOTE — The throughput model is reasonable, and WASP-39b is a convincing detection

**Files:** [driver_dev/white_fit.py:124–131](reductions/driver_dev/white_fit.py#L124), [driver_dev/reduce.py:206–232](reductions/driver_dev/reduce.py#L206), [step_test2/WASP-39b/orbit.json:130–185](reductions/step_test2/WASP-39b/orbit.json#L130).

I verified the installed Eureka! `StepModel.py`, lines 38–49 and 163–171. It subtracts the first time and adds the active step amplitudes to unity. The new white model and Stage 5 convention agree.

A shared time and wavelength-dependent amplitude are physically sensible for a mirror tilt. The PSF and extraction throughput can change differently across wavelengths. This treatment is consistent with the published [WASP-39b G395H analysis by Alderson et al.](https://www.nature.com/articles/s41586-022-05591-3).

Using the archived no-step white fit, I independently recovered scores of **36.80/22.71**. The new fit gives −2,895/−2,621 ppm at index 270. The production fit gives −2,897/−2,620 ppm at the same integration.

#### Degeneracy

I directly measured the correlations in all 60 saved WASP-39b Stage 5 posterior chains.

| Median posterior correlation | NRS1 | NRS2 |
|---|---:|---:|
| Step amplitude versus transit depth | −0.232 | −0.224 |
| Step amplitude versus baseline slope | −0.864 | −0.864 |

The depth degeneracy is modest here. The baseline-slope degeneracy is substantial. An event closer to second or third contact can be much worse. I obtain a predicted depth-step correlation magnitude of approximately 0.82–0.84 near those contacts for HAT-P-26b.

The archived WASP-39b spectra without the step have median depths **379/347 ppm shallower** than the current production spectra. This confirms the scientific importance of fitting the event.

#### SHOULD-FIX — Handle the partially affected integration

At index 270, the production white-model residual is +1,189/+978 ppm. The preceding and following samples are much closer to zero. This is consistent with a transition during an integration.

Removing that single integration in my spectroscopic least-squares refits changed median depths by +13.3/+10.5 ppm, with individual changes reaching about 28 ppm.

I would mask the transition integration or fit an exposure-integrated step and propagate the timing uncertainty when it spans multiple possible integrations.

### 6. BLOCKER — The iterative search can fit the same event three times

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

#### Additional implementation findings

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

### 7. SHOULD-FIX — The tests demonstrate the original failure but do not protect the full procedure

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

### What I could not establish

- I did not rerun Eureka! Stages 1–5 or the atmospheric retrieval. The injection and masking experiments used independent weighted least-squares refits with the real Stage 4 data, channel limb darkening and corresponding model structure.
- I did not establish that TOI-1130b or WASP-96b actually contains an undiscovered instrumental jump. The coverage and injection results demonstrate vulnerability.
- I did not establish a universal red-noise false-alarm probability or certify posterior convergence from the saved white-fit summaries.

**Recommendation:** Keep the WASP-39b step and the new four-block statistic. Before promoting `driver_dev`, fix duplicate detections, add explicit exposure-boundary and coverage checks, calibrate the score, and require end-to-end injection recovery at the depth precision relevant to the retrieval.

### The brief this review answered

You are an independent reviewer of a numerics change in a JWST transit light-curve pipeline. Read the code yourself
and check it; do not assume it is right. Read-only: change no file.

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper (in-house Eureka! 1.4 reductions of JWST NIRSpec G395H/G395M
transits at R = 100; the product is a transmission spectrum per planet, used in an atmospheric retrieval).

What changed. After a joint white-light fit of the detectors of one visit, the residuals are searched for a flux jump
(a mirror tilt event or an exposure-boundary jump). A jump above 10 "sigma" is added to the model as a step and the fit
is redone (up to 3 steps). The first version used a plain running-median difference and fired falsely at ingress and
egress at very high S/N. The new version uses a statistic meant to cancel a local linear trend:
  step(i) = 1.5 (M_0 - M_-1) - 0.5 (M_1 - M_-2), M_k = median of the k-th block of W = 15 integrations from index i,
  significance = |step| / (sigma_pt sqrt(5 / W)), sigma_pt = robust point-to-point scatter of the residuals,
and it does not search spans that overlap ingress (T1-T2) or egress (T3-T4).

Files:
- new code: reductions/driver_dev/white_fit.py (step_search, run_fit, main); the old code is reductions/driver/white_fit.py
- how Stage 5 uses the steps: reductions/driver_dev/reduce.py (render_s5_chunk)
- the rule as documented: reductions/RECIPE_USED.md, table "Survey reductions", rows "Steps ..." (working copy)
- tests and their outputs: reductions/step_test2/ (synthetic.py, synth_grid.py, synth_profile.py, synth_*.txt,
  additive/, guards/, and per-planet folders with real white-light results)
- real results: reductions/<Planet>/orbit.json (WASP-39b has a fitted step; HAT-P-26b, TOI-1130b have none)

Questions. Answer each with your reasoning and, where you can, a number you computed yourself (you may run Python
read-only with /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I; write nothing into the project).
1. Is the statistic correct for its purpose? Derive its response to (a) a pure step, (b) a linear trend, (c) a
   quadratic trend, (d) the residual left by a limb-darkening or orbit mismatch inside transit.
2. Is the noise normalisation right? Derive the standard deviation of the statistic for white Gaussian noise given
   that M_k are medians, not means, and say what the quoted "10 sigma" threshold really is. What is the expected
   maximum of the statistic over a typical visit (400-900 integrations, some up to about 9000) under white noise?
3. How does time-correlated (red) noise change the false-trigger rate, given sigma_pt comes from point-to-point
   differences? Is the threshold still safe at the levels real JWST white light curves show?
4. What real jumps does the rule now miss (inside the excluded ingress/egress spans, near the ends, small tilts
   below threshold), and how large an unmodelled step can bias a transit depth at R = 100 before it matters
   (give ppm for a typical case)?
5. The step enters the model as a factor (1 + sum of sizes passed), time shared by detectors, size free per detector,
   and in Stage 5 the time is fixed and the size is free per spectroscopic channel. Is that a sound model of a tilt
   event? Any degeneracy with the transit depth when the step falls inside the transit (as for WASP-39b)?
6. Any bug or statistical flaw in step_search, run_fit or main, including the loop that adds steps, the prior
   window on the step time, and the use of the posterior median for residuals.
7. Do the tests in step_test2 actually exercise the failure they claim to (would they fail if the code were wrong)?

Form of the answer: a verdict first (sound as is / sound with named fixes / not sound), then numbered findings, each
tagged BLOCKER, SHOULD-FIX or NOTE, with file and line, and the evidence. Say plainly what you could not check.

## Independent review of the G395H and G395M recipe

**I would retain both Stage 3 repairs, adopt a more conservative automatic column mask, and introduce a correlated-noise acceptance test before releasing spectra.** The most consequential unresolved issue is the WASP-166b extraction. There is also an unconfirmed stellar companion to HAT-P-26 that warrants investigation.

I inspected the installed Eureka! and JWST source, the actual published control files, the specified records, both commits, and the available intermediate science products. I performed additional calculations in memory using the project's Python environment. No files were changed.

I use **PUBLISHED** for a procedure explicitly described in a paper, **DEFAULT** for an installed Eureka! default, and **NO-PRECEDENT** for a specific survey choice for which I found no exact published prescription. Published control files are additional evidence, distinguished from the paper text.

### Q1. Median-frame outlier rejection

#### (a) Both defects are real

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

#### (b) Keep the repaired clip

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

#### (c) Use 5σ, window 13, five passes

**DEFAULT** for the threshold, template value for the window, shipped iteration count.

The HAT-P-30b control files actually specify **3 on NRS1 and 5 on NRS2**. Across HAT-P-30b, both WASP-15b reductions and TrES-4b, six of eight Stage 3 files specify 5. The public transit-timing controls also use 5.

The independent WASP-166b calculation strongly favors 5 over 3.

#### (d) Real-profile rejection is a genuine risk

This test smooths along dispersion before straightening the curved trace. It can flag genuine narrow stellar lines, changes in pixel phase and genuine structure near the spatial maximum. The rejected pixels are interpolated in the extraction profile. Their original measurements remain available to optimal extraction until its separate rejection step.

Keep `p7thresh=60`. Require a diagnostic comparing corrected-gain-only and corrected-gain-plus-clipping extractions on a representative bright visit per mode. Examine time-dependent changes in the optimal-to-box ratio.

Encouragingly, my conditional R100 fits to the two WASP-166b Stage 3 extractions, with the same proposed column mask, showed a maximum depth difference of **0.044 bin errors**. This supports the five-sigma repair on this bright star. It does not establish universal safety.

---

### Q2. Bad detector columns

**Adopt Eureka!'s 7/21 test together with a persistent central-pixel DQ mask expanded by one detector column on either side.** Do not select columns using their measured transit depths.

#### What published reductions actually do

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

#### The current 15/20 setting does not implement Claringbold's test

I checked `S4_generate_lightcurves/outliers.py` and `lib/smooth.py:95–98`.

Eureka! 1.4 tests two quantities per column:

- Median absolute successive differences of the normalized time series.
- Mean absolute departures from the white time series.

It subtracts a running median from each statistic and sigma-clips the residuals. An even window of 20 is automatically increased to **21**.

Consequently, the practical difference between your two settings is the threshold. The 15σ value has weak justification for this different statistic.

#### Independent WASP-166b experiment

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

#### Exact proposed rule — NO-PRECEDENT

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

### Q3. Light from companions and field stars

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

#### HAT-P-26 deserves specific attention under a universal rule

The Piskorz separation limit corresponds to approximately 0.40″ at their adopted distance. Gaia's nondetection does not exclude such a close companion. The authors also acknowledge in §5 that starspots can imitate spectroscopic companions.

For scale, assuming a 4000 K, 0.60 solar-radius companion, a 5142 K, 0.816 solar-radius primary, blackbody spectra and full inclusion in the extraction, I calculate a companion-to-primary flux ratio of approximately 0.36–0.39 over 3–5 µm. That would reduce transit depths by **26–28%**. This is an illustrative hypothesis, not a measured dilution or a recommended correction.

**Universal rule — NO-PRECEDENT.** Screen every visit against propagated Gaia positions, available high-resolution imaging, acquisition images and the stacked two-dimensional spectrum. Forward-model any plausible contaminant through the slit, extraction and background. Require the uncertainty in contamination-induced depth changes to be below 0.3 bin errors before accepting the spectrum. Otherwise stop for investigation.

I could not establish numerical 3–5 µm dilution limits for all 15 hosts. Doing so requires visit-specific pointing, roll, source colors and PSF throughput. I would not publish zeros as measured values.

---

### Q4. Correlated noise

**Retain `scatter_mult`, calculate residual binning statistics explicitly, and add a quantitative acceptance criterion.**

There is an implementation discrepancy. `templates/S5.ecf:86` sets `isplots_S5=1`. Installed `fitters.py:521–525` generates the emcee time-averaging plot only at level 3 or above. Neither `white_fit.py` nor `compare.py` computes that curve. The current driver therefore does not itself guarantee the diagnostic described in the brief.

#### Published practice

| Approach | Evidence |
|---|---|
| Inspect residual binning without a stated additional inflation | Kirk et al., [2410.08116, §3.2.2 and Appendix A](https://arxiv.org/html/2410.08116v2), and Mayo et al., [2501.00609v2, Appendix A.5](https://arxiv.org/html/2501.00609v2). Mayo reports significant correlated noise in two spectroscopic channels. |
| Explicit correlated-noise inflation | Bennett et al., [2508.10579, §§3.1–3.2](https://arxiv.org/pdf/2508.10579), covering both G395H and G395M: “We then inflate the calculated error bar for that channel in quadrature with the median correlated noise across all bin sizes.” |
| Gaussian process | Alderson et al., [2211.10488, Methods, Fitting pipeline 2 – Tiberius](https://arxiv.org/pdf/2211.10488): “We fitted the spectroscopic light curves using a GP with an exponential squared kernel”. |
| Common-mode correction | Barat et al., [2605.02036, Appendix B.1](https://arxiv.org/html/2605.02036v1), compare divide-white and ordinary linear-baseline fits. |

#### Independent residual check

I calculated the RMS binning ratio \(\beta\) from the actual saved emcee white-light residuals in `scratch/w166_diag/both` and `scratch/h30_set1/base`.

| Visit | 5 min | 10 min | 20 min | 30 min | Median over six tested scales |
|---|---:|---:|---:|---:|---:|
| WASP-166b | 1.47 | 1.59 | 1.84 | 1.92 | **1.67** |
| HAT-P-30b NRS1 | 1.18 | 1.30 | 1.15 | 1.21 | 1.19 |
| HAT-P-30b NRS2 | 1.29 | 1.14 | 1.10 | 1.18 | 1.12 |

For WASP-166b the 99th percentile from 1,000 randomly permuted residual sequences was 1.20. Its excess remains after the proposed column mask. Adding linear spatial centroid and width terms in a conditional refit barely changed it.

This is significant even though the median spectroscopic ratio in my conditional fits was approximately unity. White-light correlation can bias the fixed orbital geometry.

#### Recommended uniform procedure

1. Retain the fitted positive `scatter_mult` in every light curve.
2. Compute \(\beta_N=s_N\sqrt{N}/s_1\), using sample standard deviations of residuals and nonoverlapping means, at 2, 5, 10, 15, 20 and 30 minutes. Require at least ten complete groups and avoid spanning gaps.
3. Multiply each channel's credible interval by \(\max(1,\mathrm{median}\,\beta_N)\). Apply this to reporting and retrieval uncertainties, not the fitted depth.
4. Stop a visit when a detector's white-light median \(\beta>1.5\) and exceeds the 99th percentile of its permutation null, or when at least 10% of its spectroscopic channels meet that same criterion. Investigate isolated channels individually.

Explicit inflation has **PUBLISHED** precedent. This precise estimator and stopping threshold are **NO-PRECEDENT** survey choices. A universal GP introduces poorly constrained timescale and amplitude choices, particularly for short baselines.

**WASP-166b would stop under this rule.** I would require a correlated-noise white-fit sensitivity test before releasing its spectrum.

---

### Q5. Remaining settings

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

### Q6. Commit review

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

### Q7. Other material risks, ranked

Excluding the issues already covered above, I would prioritize the following.

#### 1. Detector-dependent offsets and wavelength slopes

Claringbold et al., [2601.13104, §3.3](https://arxiv.org/html/2601.13104v1):

> “We perform a linear fit on the differences, demonstrating a difference in slope of 100 ppm across the whole spectrum.”

The current comparison removes independent constants and reports a slope without enforcing a limit. These operations can conceal changes larger than the sulfur signal being sought.

Retain the existing pass bar, but additionally inspect the unshifted detector difference, the differential slope and the science-grid spectrum. Test retrieval sensitivity to detector offsets and slopes.

#### 2. White-light geometry and fixed limb darkening

The project's WASP-39b shared-versus-separate geometry experiment already finds a median change of 0.36σ on NRS1 and a maximum of 0.72σ.

Retain separate detector fits for consistency with BOWIE-ALIGN. Propagate representative white-posterior draws through channel fits and quantify the resulting correlated depth uncertainty. Include the limb-darkening sensitivity test from Q5.

#### 3. Baseline and exposure-boundary sensitivity

The installed driver fits only time and listed steps. Mayo Appendix A.5 additionally fits spatial centroid and PSF width. Crouzet §3.2.2 uses position, FWHM and quadratic time dependence.

My WASP-166b diagnostic introducing spatial centroid and width changed one channel by 0.46σ, with much smaller typical changes. I would retain the linear baseline and require a uniform alternative-baseline sensitivity check. Exposure joins deserve special attention when an exposure nearly coincides with transit.

#### 4. Missing tilt events and incomplete transits

The width and residual screens are useful. Their documented blind regions and different detector sensitivities remain real. Require a complete transit with usable baseline on both sides and review simultaneous trace, flux and residual diagnostics before acceptance.

#### 5. Incorrect limb-darkening passbands on noncontiguous comparison grids

Installed `S4_generate_lightcurves/generate_LD.py:69–73` constructs each passband from consecutive lower edges, using the true upper edge only for the last bin.

The science grids are effectively contiguous, so I found no material science-grid defect here. The saved TOI-1130b comparison bins have discrepancies up to 0.002845 µm between consecutive edges. Recompute coefficients from explicit edge pairs for any noncontiguous grid before interpreting a failed comparison. I could not establish a >0.3σ effect from this particular discrepancy, so it is a lower-priority validation issue.

### Recommended changes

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

### The brief this review answered

You are an independent expert on JWST NIRSpec transit data reduction. Read-only: change no file. You may search the
web and read papers; cite only papers you have checked exist (arXiv id or DOI, with the section), and quote the key
sentence. Check independently: do not assume the project's notes are right. Where you cannot establish something,
say so.

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey of 15 planets reduces public JWST transits in
house with Eureka! 1.4 (jwst 2.0.1, CRDS jwst_1535.pmap; python at
/home/imalsky/VULCAN_Project/.eureka-env/bin/python, source under its site-packages/eureka). The rule is one method
for every planet, no per-planet special case, and to follow the published papers and the field as closely as
possible. This brief is about the NIRSpec G395H (9 visits) and G395M (2 visits) recipe, which follows the
BOWIE-ALIGN Eureka! reductions (HAT-P-30b: Claringbold et al. 2026, arXiv:2601.13104).

Read first:
- code/reduction_pipeline/RECIPE_USED.md (every setting with its source), reduce.py, white_fit.py, compare.py,
  templates/, targets.toml.
- records/reduction_recipe_notes/register/open_choices.md and choice_register.csv (every choice, its status).
- records/reduction_checks/results.md, section "Bad pixels in the extraction".
- records/reduction_checks/outlier_bins/ (repair_grid.log, gain_offset_test.log, w166_rerun_columns.log, HAT-P-12b.log).
- records/reduction_recipe_notes/reviews/field_audit_g395.md (an earlier audit), public_control_files/, and the
  BOWIE-ALIGN control files under data/published_spectra/raw/zenodo_18682265 and zenodo_14779026.
- records/reduction_recipe_notes/downloads/2501.00609.txt (Mayo et al. 2025, WASP-166b), 2507.18722.txt (HAT-P-12b).

Questions. For each: your verdict, the evidence (papers and what you verified in code or files), the value or rule
you recommend for ALL visits, and whether it is PUBLISHED (a named paper states it), DEFAULT (Eureka!'s), or
NO-PRECEDENT.

Q1. The median-frame outlier test. The driver repairs two defects of Eureka! 1.4 in Stage 3 (reduce.py:
repair_gain_map_cut, repair_median_frame_clip). The first is Eureka!'s own later fix. The second makes the
median-frame sigma clip (median_thresh, window_len) run on every row; as shipped it never acts on NIRSpec, so every
published Eureka! 1.x G395 reduction effectively ran without it. Without it an unflagged hot pixel biases HAT-P-12b's
bin near 4.17 um by 3.8 sigma. (a) Verify both defects in the installed source. (b) Should a survey that "follows
the papers" keep the clip repair on, or use the gain fix alone? (c) median_thresh 5 (most control files) or 3 (the
HAT-P-30b files)? (d) Any risk that the repaired clip removes real signal on bright stars (the profile peak)?

Q2. A rule for bad detector columns. WASP-166b (G395M) has an outlier bin at 3.465-3.483 um: ours 3304 +- 41 ppm,
Mayo et al. 2857 +- 56 ppm. After both repairs, detector columns 1096 and 1097 still give depths of 5116 and 3930 ppm
against 3059 +- 275 for the 80 columns around them (w166_rerun_columns.log); 1096 holds a dead pixel next to the trace
peak. Mayo et al. (App. A.4) masked 10 columns by hand. Our Stage 4 column test is mad_sigma 15, mad_box_width 20
(from the HAT-P-30b paper's text); it masks 3 of 1274 columns and none of these. Eureka!'s default (7, 21) masks 18,
including 1095 and 1096 but not 1097. We want one automatic rule for every visit and no hand masks. What do published
G395 reductions do about such columns (manual masks, DQ-based masks, thresholds)? Which rule do you recommend: the
Eureka! default, the paper's 15/20, a DQ-based rule (mask a column whose aperture holds a DO_NOT_USE pixel within N
pixels of the trace centre), or a test on per-column depth? Give the exact rule and its risks.

Q3. Light from other stars. For each of the 15 hosts (HAT-P-12, HAT-P-26, HAT-P-30, HAT-P-1, HD 189733, HD 209458,
Kepler-12, NGTS-2, TOI-1130, WASP-15, WASP-39, WASP-80, WASP-94A, WASP-96, WASP-166): is there a known companion or
field star that can put light in the NIRSpec S1600A1 aperture or in the background rows of SUB2048, and how large
is the dilution at 3-5 um? What do the papers on these visits do about it? State which you verified.

Q4. Correlated noise. The driver fits one error multiplier per light curve and lists the binning (Allan) curve of the
residuals, with no further inflation. What do published G395 analyses do (a red-noise beta factor, nothing, a GP)?
Recommend one rule for all visits, and say when a visit should be stopped for it.

Q5. Settings where the driver differs from every BOWIE-ALIGN control file (rows marked "ours" in the register):
Stage 3 ywindow [0,32] against [1,30]; Stage 2 slit_y_low/high left at Eureka!'s -1/50 against None; NRS2
ignore_low None against 600 in Stage 1 group-level background; bg_method median on both detectors against std on
NRS2 (note that in 1.4 it only sets the scatter estimate of the outlier rejection); skip_saturation False on both
detectors; minmu 0.2 against Eureka!'s code default 0.1 in the limb-darkening calculation; clip_unbinned off against
on in the HAT-P-30b files; channel fits at 50 walkers, 3000 steps, 1000 burn (the paper's text, stated for the white
fit) against 100 or 50 walkers, 5000 steps, 2000 burn in the files; lsq_first True (paper text) against False
(files). Each is being measured on HAT-P-30b from raw data. For each, say which value a survey that follows the papers
should adopt if the measured effect is below the noise, and flag any where the choice can matter on other targets
(bright stars near saturation: WASP-166b, HD 189733b) even if HAT-P-30b shows nothing.

Q6. Code review of two commits in this repository (git show): bbabd0e ("adopt the four settings on which every
published control file agrees") and the Stage 3 revision guard (STAGE3_REVISION, stage3_is_current, and its use in
reduce.py and queue.sh, commit 966e480). Report real defects only, with file and line.

Q7. Anything else in the G395 recipe that you judge wrong or risky for a published-quality spectrum, in order of
importance, limited to what can change a spectrum by more than about 0.3 of a bin error.

Answer compactly: one section per question, tables where they help, and end with one table of recommended changes
(setting, from, to, class, evidence).

## Outside review: the cosmic-ray (jump) step and one rule for the survey

The brief is `jump_rule_review_brief.md`. The answer below is as returned, unedited. Nothing in the method was changed on it.

### 1. Is the sigma-clipping analysis correct?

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

### 2. Is this known?

There are closely related reports.

- [Eureka! #846](https://github.com/kevin218/Eureka/issues/846) reports MIRI/LRS final-segment flux discontinuities. Setting `minimum_sigclip_groups=10` with 8σ removed them in that dataset.
- [JWST #10559](https://github.com/spacetelescope/jwst/issues/10559) identifies missed jumps from contaminated standard deviations and proposes MAD clipping.
- [JWST #10644](https://github.com/spacetelescope/jwst/issues/10644) discusses the confusing integration-count switch.
- [Carter et al. 2025](https://arxiv.org/abs/2505.05571) find tens to hundreds of ppm differences between jump/ramp-fitting approaches for SOSS.

An explicit published derivation of your high-threshold segmentation effect, or JDox recommendation addressing it, is **not verified**.

### 3. Published practice

These are actual reduction choices, not universal pipeline defaults.

| Mode | Published treatment |
|---|---|
| G395H | Eureka! 10σ in Kirk’s text, ECFs 15/10. Tiberius skips, replaces 5σ temporal outliers using three integrations ([2410.08116](https://arxiv.org/abs/2410.08116)). ExoTiC-JEDI uses 15σ plus 20σ temporal cleaning ([2211.10488](https://arxiv.org/abs/2211.10488)). |
| G395M | FIREFLy skips and uses L.A.Cosmic. Eureka! skips and applies extraction rejection ([2508.10579](https://arxiv.org/abs/2508.10579)). HAT-P-12b uses 6σ, neighbors disabled ([2507.18722](https://arxiv.org/abs/2507.18722)). |
| PRISM | transitspectroscopy uses group differences, 200-integration median filtering and 10σ MAD rejection. Independent Eureka! reduction skips ([2509.05414](https://arxiv.org/abs/2509.05414), Appendix A). |
| F322W2/F444W | Eureka! 6σ for both ([2405.11018](https://arxiv.org/abs/2405.11018)). |
| SOSS | exoTEDRF temporal cosmic-ray detection ([2505.13602](https://arxiv.org/abs/2505.13602)), [tutorial](https://exotedrf.readthedocs.io/en/latest/content/notebooks/tutorial_niriss-soss.html) uses 7σ. Paper-specific threshold not verified. |
| MIRI LRS | Eureka! 7σ. Tiberius skips and replaces 5σ temporal outliers ([2407.07965](https://arxiv.org/abs/2407.07965)). |

### 4. Recommended survey rule

**Choose (d), the published transitspectroscopy approach across each complete exposure.** Compute adjacent-group differences, subtract a 200-integration running median, estimate residual scatter with Gaussian-scaled MAD, flag at 10σ in GROUPDQ, then perform ordinary ramp fitting. Preserve temporal continuity across archive boundaries. Retain subsequent outlier rejection.

This requires a custom Stage 1 replacement. Confidence **moderate**, pending injection tests.

- **(a)** Current stcal pools integrations even outside sigma clipping (`twopoint_difference.py:185–216,243–272,343–346,759–783`). Even the short-ramp threshold selection uses pooled usable differences. The old implementation genuinely loops over individual ramps (`:211–252`). I confirmed changed flags when repartitioning a raw sample under current forced two-point detection.
- **(b)** I would test 6σ if retaining standard clipping. It reduces self-masking substantially but retains segmentation dependence. A 1% transit changes a photon-limited difference containing 40,000 electrons by only 2σ. Pointing motion, trace gradients and nonlinearity can produce larger excursions and phase-dependent rejection.
- **(c)** Skipping sacrifices recoverable ramp information, particularly for long MIRI ramps. Residual positive hits can deepen transits when concentrated in baseline data.

For 3–6-group NIRSpec, NIRCam and SOSS ramps, false positives cost substantial slope information. Two-group ramps require temporal rejection because standard JumpStep skips them (`jwst/jump/jump_step.py:87–92`). The recommended method risks missing moderate hits and requires validation against bright-trace variability.

### 5. Decisive WASP-15b test

Repartition **identical pre-jump calibrated data** into 260/260/165, 230/230/225 and deliberately shifted boundaries. Hold everything else fixed. Compare all four methods.

Inject known persistent charge steps at random groups, amplitudes and transit phases, including bright trace pixels. Repeat with synthetic 3–6-group truncations.

Measure primary GROUPDQ completeness, false positives, recovered slopes, baseline discontinuities and wavelength-dependent depth recovery. Require identical flags under repartitioning for the proposed method and negligible injected-depth bias relative to survey uncertainties.

**The decisive criterion is recovered depth stability, not equal average flag fractions.**

### The brief this review answered

You are an independent expert on JWST time-series detector processing (the jwst pipeline's jump step, stcal, Eureka!). Read-only review. Check everything yourself; do not take my reading as given.

##### Setting
A survey reduces 30 public JWST transit visits of 15 giant planets with Eureka! 1.4 on jwst 2.0.1 (CRDS jwst_1535.pmap): NIRSpec G395H/G395M/PRISM, NIRCam F322W2/F444W, NIRISS SOSS, MIRI LRS. Rule: one method for every visit, no per-visit special case, and each setting follows a published reduction unless a test shows the published value is defective.

##### Finding to check
In stcal's `twopoint_difference.py` (installed copy: .eureka-env/lib/python3.12/site-packages/stcal/jump/twopoint_difference.py; the jwst 1.12.2 copy is at .eureka-env-jwst1122/lib/python3.11/site-packages/stcal/jump/twopoint_difference.py), when a file has at least `minimum_sigclip_groups` (default 100) integrations and `only_use_ints` is True, the step calls `astropy.stats.sigma_clip(first_diffs, sigma=rejection_threshold, axis=0)`: each pixel's group differences are clipped across the integrations of ONE exposure segment file, about the median, with the standard deviation of the same N values.

My claim: for one hit of size A on Gaussian noise s, the ratio is A / sqrt(s^2 + A^2 (N-1)/N^2), so a hit is flagged only when A/s > T / sqrt(1 - T^2 (N-1)/N^2), and never when T^2 (N-1) >= N^2. Numbers (script and log: sulfur_survey_paper/records/reduction_checks/baseline_w15/sigclip_limit.py and sigclip_limit.log): T=15: N=165 never, N=225 needs 225 s, N=230 needs 93 s, N=260 needs 40 s. T=10: 13 to 16 s. T=4: 4.1 s.

Evidence on WASP-15b G395H (program 3838; Kirk et al. 2025, arXiv:2410.08116; their Eureka! control files set jump_rejection_threshold 15 for NRS1 and 10 for NRS2 and leave minimum_sigclip_groups at its default):
- Their published Stage 1 rateints (jwst 1.12.2; files of 260, 260 and 165 integrations): JUMP_DET on 0.0030 of pixels in the first two files and 0.00000 in the third, on both detectors.
- Ours from the same raw data (jwst 2.0.1; today's archive files are 230, 230, 225 integrations): NRS1 (T=15) 0.0023, 0.0023, 0.0014; NRS2 (T=10) 0.0039 in all three.
- Ours with `minimum_sigclip_groups 100000` (so the classic two-point-difference test on each ramp): NRS1 0.0051 in the first file and 0.0051 in the third.
- Light curves: their baseline after the transit (the 165-integration file) is 148 ppm (NRS2) and 53 ppm (NRS1) too bright against ours, and their NRS2 depths are about 70 ppm deeper than ours with a slope. Over those integrations their images hold 1574 ppm more aperture flux than ours, 1565 ppm of it in the 0.39 % of pixels our jump step flags.
Group counts: this visit has few groups per integration (check the uncal headers if useful: sulfur_survey_paper/scratch/baseline_w15/rung1/uncal/).

##### Questions
1. Is the analysis of the sigma-clipping mode right? Is there anything in the code path (iterations, masking, `only_use_ints`, multiprocessing slices, min groups) that changes it? Does the same hold in jwst 1.12.2?
2. Is this known? Any STScI issue, JDox note, Eureka! issue, or paper that reports it, or that recommends a setting for TSO data because of it?
3. What do published JWST transit reductions actually do for the jump step (Eureka!, exoTEDRF, Tiberius, ExoTiC-JEDI, FIREFLy, transitspectroscopy), per instrument: threshold, method, or skip plus time-domain outlier rejection? Give the cited values.
4. What single rule should this survey adopt for all seven modes, so that the cosmic-ray flagging does not depend on how the archive segments a visit? Candidates: (a) two-point-difference on every file (`minimum_sigclip_groups` above any file's integration count) with the thresholds of the published files (15/10, or one value); (b) keep sigma clipping but with a low threshold (which value? what about real transit signal: ingress and egress change the flux by about 1 % inside one file, and bright pixels); (c) skip the jump step and rely on the time-domain outlier rejection in Stage 3/4; (d) something else. State the risks of each for few-group ramps (NIRSpec bright stars with 3-6 groups, NIRCam, MIRI with many groups, SOSS), for false positives on the trace, and for transit-depth bias. Give one recommendation and how confident you are.
5. What test on the WASP-15b data would best confirm the choice?

Answer in plain technical English, numbered as above, under about 900 words, with sources (file:line for code, arXiv ids or URLs for papers and issues). Say "not verified" where you could not check.

## Review of the limb-darkening rule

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

### The brief this review answered

You are an independent expert on JWST transit light-curve fitting. Read-only review: change no file.

Context. A uniform in-house reduction of 15 hot giant planets (JWST NIRSpec G395H/G395M/PRISM, NIRCam F322W2/F444W,
later NIRISS SOSS and MIRI LRS), all with Eureka! 1.4, for an atmospheric retrieval survey of sulfur. Host stars run
from about 4100 K (WASP-80) to about 6500 K. The NIRSpec recipe is tied to one fully published reduction, the
BOWIE-ALIGN Eureka! reduction of WASP-15b (Kirk et al. 2025, Zenodo 14779026). Rule of the project: one method for
every planet, taken from published practice; a setting of ours that differs from the baseline stays only when a test
shows the baseline's value is defective.

The open choice: quadratic limb darkening in the spectroscopic (R = 100) channel fits.
- Ours now: u1 and u2 both fixed per bin to ExoTiC-LD values (Stagger 3D grid).
- The baseline's files: u1 fixed to ExoTiC-LD, u2 free (uniform 0-1) in the NRS1 parameter file; the published NRS2
  products were made with u2 fixed; the paper says u2 is free in all fits.
- The other fully published recipe we reproduced (Mayo et al. 2025, WASP-166b G395M) fits both coefficients.

Measured here on WASP-15b (same light curves, same least-squares recipe, published orbit; file
records/reduction_checks/baseline_w15/limb_step.log, script limb_step.py beside it), fixed-u2 depth minus free-u2
depth, in the published bin errors:
- NRS1: mean -18.0 ppm (2.0 sigma of the mean), rms 20.3 ppm, largest bin -57.6 ppm (1.30 sigma, 3.561 um);
  fitted u2 minus model u2: median -0.030, range -0.128 to +0.021.
- NRS2: mean +0.2 ppm, rms 27.1 ppm, largest bin -50.4 ppm (0.71 sigma); fitted minus model u2: median +0.008,
  range -0.085 to +0.193.
Each fit in the retrieval has a free constant offset per detector, so a constant shift costs nothing; a
wavelength-dependent shift does.

Files you may read (paths from this folder):
- methods.md and extensive_methods.md (the survey's rules; "Where a setting comes from"),
- records/reduction_checks/results.md (entries "WASP-15b baseline", "Setting steps on WASP-15b", "WASP-166b replicas"),
- records/reduction_recipe_notes/reviews/ (earlier audits of what the field does),
- records/planet_papers/pdf/*.txt (saved paper texts),
- data/published_spectra/raw/zenodo_14779026/extraction_input_files/Eureka_r1/Eureka_WASP-15b_control_files/.

Questions. Answer each in short plain sentences, and say how confident you are.
1. What does the field do for limb darkening in JWST transmission spectroscopy of hot giants at 3-5 um, per mode
   where it differs (G395H/M, PRISM, NIRCam, MIRI LRS, SOSS)? Name papers. Distinguish: both fixed to a model; one
   fixed and one free; both free (with which priors or parametrisation); empirical from the white light curve.
2. Check the measurement above for mistakes in method (read limb_step.py). Is a -0.03 median offset of fitted u2 from
   the Stagger value on NRS1 physically expected, or more likely a degeneracy with the fixed orbit or the baseline?
3. For this survey, which single rule do you recommend for every planet and mode: (a) both fixed, (b) u1 fixed and u2
   free as the baseline paper states, (c) both free? Consider cool hosts where 3D models are less tested, grazing or
   high-impact-parameter transits, low signal-to-noise bins, and that the white-light orbit is fitted per detector
   and then held fixed. State what test would settle it, cheaply, on data we hold.
4. Does the choice risk a wavelength-dependent bias across the SO2 band at 3.9-4.1 um, or mainly a constant offset?
5. Anything else in how limb darkening is handled that looks wrong or unusual.
Give the answer as numbered points, under 700 words.

## Review of the change that brings the driver to the WASP-15b baseline

An outside review (read-only) of commits `20c397e` to `cecce67`: the baseline settings, the static-flag column
rule, the reference paths and the WASP-15b target. The brief is `driver_baseline_review_brief.md`. What was done
with each finding is in `records/reduction_checks/results.md`.

**I found two bugs and several numerical risks.** The column coordinate is correct. The main concern is how the trace is estimated at the window boundaries.

I read the diff, the installed Eureka! and JWST source, the published controls and the reduction records. I checked saved FITS and HDF5 products and ran small in-memory Python checks. I changed no files and did not rerun the reduction.

### Bugs

1. **The trace filter can miss a flagged pixel at either window edge.** `reduce.py:138–146`

   `mode="nearest"` repeats the endpoint ten times. Its own value supplies the eleventh vote in a 21-point median. A bad endpoint therefore determines its own trace row.

   I reproduced this with a bright trace at row 15. Flagging its peak in every integration at either endpoint returned `[]`. Moving the flag one column inward returned the expected three columns.

   Use a median over the available neighbours without repeating the endpoint. Add a regression test for this case.

2. **The revision check can certify old fits as revision 3.** `compare.py:37–43,118–133`

   `stage3_revision` checks the newest Stage 3 directory and returns the driver's constant. It never establishes which Stage 3 run produced the fitted spectra.

   Rerunning Stage 3 alone leaves the old orbit and Stage 5 files mutually consistent under the existing timestamp check. Running `compare.py` then gives those old fits the new revision. `build_survey.py:123–126` would accept that revision.

   This is a code-path finding. I did not manufacture a stale run on disk.

### Risks

3. **The measured column-rule experiment used a different trace estimator.** `reduce.py:138–142`, `records/reduction_checks/outlier_bins/static_dq_columns.py:18–26`

   The experiment used the unsmoothed maximum of summed SCI. The driver excludes flagged pixels and smooths the maxima. The published comparison in `outlier_bins/column_rule.log:18–22` therefore does not establish that the new code selects the same columns.

   The gradual tilt itself looks safe over 21 columns. The sampled WASP-15b endpoints had stable peak rows. Weak illumination, sustained contamination and missing peaks remain risks. An entirely dark column selects row zero.

   I would check the new rule against WASP-166b columns 1095–1096 before relying on the measured improvement. The G395M Stage 2 files were unavailable for that check.

4. **The empty-bin guard and Eureka! use slightly different edges.** `reduce.py:194–210`

   The guard uses full precision. The file rounds to six decimals. I reproduced a float32 wavelength that changes bin membership across that rounding. I found no such membership change on the saved survey grids.

   The guard also excludes only the static list. Existing `optmask` values and Eureka!'s additional MAD rejection can still empty a bin. This is acceptable if the intended guarantee covers only static masking.

5. **The WASP-15b stellar parameters select a different limb-darkening model.** `targets.toml:218–220`, published `S4_nirspec_WASP-15_nrs1.ecf:41–42`, `baseline_w15/resolved_settings.py:27–30`

   The driver uses 6300 K and log g 4.35. The baseline uses 6371 K and 4.1811. I queried the installed ExoTiC-LD grid. These select 6500/4.5 and 6500/4.0 respectively.

   The settings comparison explicitly excludes these parameters. This is a real numerical departure worth recording, even if the catalogue policy is intentional.

6. **Resume validation does not require the new mask list.** `reduce.py:112–122,223–224`, `queue.sh:94–104`

   Older revisions are correctly refused. A revision-3 record missing `masked_columns` passes validation and subsequently raises `KeyError`. Normal successful runs write the key.

   Separately, `queue.sh:125,163–178,227–231` preserves old `.done` markers and moves old Stage 5 output aside only on a Stage 4 resume. A revision bump alone will therefore neither reprocess completed targets nor clear old fits for a fresh reduction. `reduce.py:434–437` refuses those existing fits.

7. **A completely empty visit produces a meaningless mask.** `reduce.py:135–146`

   A zero-integration array contributes all True to the AND and zero to the sum. That is correct alongside populated files. I verified it in memory. With only empty arrays, every column is selected. An empty file list also fails without a useful diagnostic.

8. **Eureka! computes limb darkening over different edges for noncontiguous bins.** Installed `S4_generate_lightcurves/generate_LD.py:69–74`, `reduce.py:181–188`

   This is pre-existing. Eureka! substitutes the next lower edge for each upper edge except the last. The WASP-127b NRS2 reference has an overlap of 0.01375 µm at CSV lines 33–34. Its light curve and limb-darkening calculation therefore cover different intervals.

### Nits and documentation

- `RECIPE_USED.md:66–67,131` gives 31 NRS2 bins and a 5.205 µm white-light limit. The coverage cut leaves 30 bins and 5.153894 µm on all seven saved G395H visits I checked.
- `RECIPE_USED.md:18–19` overstates the completeness of `resolved_settings.log`. The comparison substitutes an empty static list and excludes stellar parameters and wavelength limits.
- `RECIPE_USED.md:58` lists `p5thresh=10`. That matches the template, but Eureka! sets it to `None` for `meddata` in `s3_meta.py:148–153`.
- `RECIPE_USED.md:120` is stale relative to `targets.toml:188–225` and `queue.sh:14`. The queue also omits WASP-127b and WASP-15b.
- `templates/S4.ecf:27` calls the clipping filter a rolling median. Eureka! uses a moving mean in `lib/clipping.py:68–84`.

### Checks that passed

**Coordinates and array layout.** `reduce.py:141–146` returns zero-based Stage 2 array columns. This is exactly the coordinate Stage 4 uses.

- `astraeus/xarrayIO.py:116` creates `x` from `arange`.
- Eureka! `lib/util.py:216–217` trims with `isel`, preserving labels.
- `straighten.py:164–190` shifts rows within each column and updates wavelengths without changing `x`.
- `s4_genLC.py:346–369` unions both masks and matches the retained labels.

Neither `SLTSTRT1` nor `SUBSTRT1` should be added. I verified matching SCI and DQ shapes of `(230,32,2048)` or `(225,32,2048)` in all six saved WASP-15b calints files. The saved G395M spectra also start at `x=766`.

**Bins.** `reduce.py:194–205` preserves the alignment of `x` and `wave_1d`. I verified the HDF5 dimension scale. Dropped bins cannot trigger the new guard. The lower-inclusive, upper-exclusive comparison matches `s4_genLC.py:494–496`, including the final bin.

**Stage ordering.** `reduce.py:348–358` computes the list after Stage 3 returns successfully and before writing the completion record. `queue.sh:179–187` deletes Stage 2 afterwards. This ordering is correct.

**Templates.** I verified the following in the installed source.

| Setting | Result |
|---|---|
| Jump threshold 6 | Applied, `s1_process.py:176–179` |
| Expand mask 8 | Applied, `group_level.py:153–156` |
| Background limits 16/16 | Overridden to 17/16 with trace masking, `s1_meta.py:137–143` |
| Slit limits `None` | Parsed correctly and use the slit geometry, `s2_calibrate.py:225–236,273–279` |
| Median window 20 | Applied directly, `optspex.py:559–569` |
| MAD 7/21 | Applied, `outliers.py:53–64` |
| Box 5, maxiters 10 | Applied to binned and white curves, `s4_genLC.py:542–549,640–647` |
| `minmu=0.1` | Passed to ExoTiC-LD, `generate_LD.py:165–184` |
| Spaced Python list | Parsed correctly, `lib/readECF.py:240–251` |

**Reference paths.** `reduce.py:88`, `compare.py:142` and `build_survey.py:105` agree on the paper root. All 16 reference files are tracked. All 14 relocated files match their previous copies byte for byte. The two WASP-15b files reproduce the archived depths and mean errors to rounding precision.

**Tests.** Both new tests cover real behaviour. I exercised their numerical fixtures in memory. Removing smoothing adds columns 159–161 to the first result (`tests/test_driver.py:274–291`). Removing the empty-bin guard prevents the expected exception in the second (`:294–305`).

### Settings described as having no effect

I found **no hidden numerical effect** from the unused ramp-weight parameters, `bg_disp`, old Stage 2 skip names, disabled drift settings or `inst_filter` in `resolved_settings.log`.

One qualification matters. Stage 3 `p3thresh` is inactive with `bg_deg=-1`, but active with the adopted `bg_deg=0` (`background.py:207–217,263–268`). The recorded experiment tested its change only at −1 (`setting_steps.sh:54`). Its zero measured effect cannot be carried over to the adopted recipe.

Likewise, the identical WASP-15b results for `box_width` and `maxiters` are empirical. Both settings execute. `maxiters` also controls the MAD column test, which was disabled in that baseline experiment.

### The brief this review answered

You are an independent reviewer of a numerics change to a JWST data-reduction driver. Read-only: change no file.

Repository: workspace:sulfur_survey_paper (a wrapper around Eureka! 1.4, jwst 2.0.1, for NIRSpec
G395H and G395M transit time series). The change under review is the diff in
(a scratch file) (four commits, `git diff 480ec6d HEAD -- code/`). The code is in
code/reduction_pipeline/ (reduce.py, compare.py, templates/S1-S4.ecf, targets.toml, RECIPE_USED.md, tests/).
Installed Eureka!: workspace:.eureka-env/lib/python3.12/site-packages/eureka.

What the change is meant to do:
1. Bring the Stage 1-4 settings to those of one published reduction, the "baseline" (BOWIE-ALIGN WASP-15b; its
   control files are in data/published_spectra/raw/zenodo_14779026/extraction_input_files/Eureka_r1/
   Eureka_WASP-15b_control_files/), except for listed departures. The intended remaining differences are in
   records/reduction_checks/baseline_w15/resolved_settings.log (made by resolved_settings.py beside it); the
   measured steps behind each choice are in records/reduction_checks/results.md, entry "Setting steps on WASP-15b".
2. Add an automatic bad-column rule at Stage 4: Eureka!'s own column test (mad_sigma 7, mad_box_width 21), plus
   `mask_columns` = each column of the Stage 3 window that has a pixel flagged DO_NOT_USE in every integration within
   one row of the trace, and the column on each side. reduce.py computes the list from the Stage 2 calints files
   when Stage 3 ends (static_dq_columns) and saves it in the STAGE3_COMPLETE record; Stage 4 reads it.
3. Record the Stage 1-3 revision in compare.json, and keep the pass-bar reference spectra inside this repository.

Please check, independently, and report findings ranked by severity (bug / risk / nit), each with file and line:
- static_dq_columns: is the column index it returns the same coordinate that Eureka! 1.4 Stage 4 compares with
  `mask_columns` (s4_genLC.py, `spec.optmask.x.values == w`)? Consider xwindow, the Stage 2 cut-out (SLTSTRT1),
  subarrays, and whether Stage 3 changes the x coordinate (curvature correction, trimming). Is the trace estimate
  (brightest row of the summed images, running median over 21 columns) safe for a tilted trace at the window
  edges, for G395M, and for columns with little light? Are the DQ and SCI arrays of a calints file in the layout
  assumed (integration, row, column)? Does AND-ing over files behave when a file has no integrations?
- write_bins: the new empty-bin guard. Is `x` in the Stage 3 SpecData file aligned with `wave_1d`? Could a bin
  dropped for low coverage still raise? Is the comparison of bin edges with wave_1d right for bins at the edges?
- render and run_stage: the order of operations (Stage 2 files must still exist when the list is computed; the
  record must be written only when Stage 3 finished); anything that reads a STAGE3_COMPLETE record without
  "masked_columns".
- templates: does each changed key take effect in Eureka! 1.4 as intended (jump_rejection_threshold 6.0,
  expand_mask 8, bg_y1/bg_y2, slit_y_low/high None in Stage 2, window_len 20 in Stage 3, mad_sigma 7,
  mad_box_width 21, box_width 5, maxiters 10, minmu 0.1, mask_columns as a rendered Python list)? Is "None" parsed
  as None for slit_y_low? Is a rendered list with spaces parsed correctly by Eureka!'s control-file reader?
- load_settings / compare.py / build_survey.py: the pub_file path change (relative to the paper folder), and
  compare.stage3_revision.
- tests/test_driver.py: do the two new tests fail without the code they cover? Name a missing test only if a
  decision rests on it.
- RECIPE_USED.md: any row that no longer matches the templates or targets.toml.
Also say whether any setting in resolved_settings.log that is described as having no effect could in fact change
a number in Eureka! 1.4.

Answer in short plain sentences. Say what you verified by reading code and what you infer. Do not rerun the
reduction; you may run small read-only Python checks with workspace:.eureka-env/bin/python -E -s
(set no files).

### Review verdict

**I found no evidence that the running queue needs to be stopped or that its completed extractions need to be discarded.** I did find a genuine CPU-dependent Stage 1 behavior, several remaining stale-product paths, and a limb-darkening mismatch affecting the comparison grid.

I read all four commits with `git show`, inspected the installed Eureka! 1.4, jwst 2.0.1 and stcal 1.22.0 implementations, and checked available products and published data. I made no file changes.

### Findings, most serious first

#### 1. The CPU count can change cosmic-ray flags

**`c671a0e` — `targets.toml:15`, `templates/S1.ecf:7`, `reduce.py:45`**

`ncpu` controls the JWST jump detector's `maximum_cores`. This changes how the detector is divided into row slices.

In the installed stcal:

- `jump/jump.py:203–220,255–283` divides the detector and reassembles neighboring flags.
- `jump/twopoint_difference.py:458–465` clears jump-only flags when an entire slice's group is flagged.
- `jump/twopoint_difference.py:562–568` treats saturated and unusable neighbors differently inside a slice than across slice boundaries.

I exercised these functions in memory on synthetic ramps with 32 detector rows, 110 integrations and the driver's six-sigma threshold. A row-wide jump produced zero flagged pixels with 32 slices and 384 with 18. An isolated jump beside an unusable pixel also produced different DQ values. An ordinary isolated jump gave identical results.

**The real-data check was reassuring.** WASP-15b NRS1 had both the previous 32-worker and current 18-worker reductions available. I compared all three segments.

| Product | Result |
|---|---|
| Stage 1 SCI, DQ, ERR, VAR_POISSON, VAR_RNOISE | Identical |
| Stage 2 same five arrays | Identical |
| Stage 3 all 14 stored arrays, including extracted flux and uncertainty | Identical |
| Static masked columns | Identical |

Stage 2 has no direct `ncpu` setting. Stage 3 parallelizes individual integrations. Stage 5 retains 32 fixed chunks, fixed seeds and single-threaded fit processes (`reduce.py:40,459–478`, `white_fit.py:177–187`). I found no direct change to its sampling scheme. Differences introduced upstream can propagate through all later stages.

**Before use:** Record 18 workers as part of the reduction provenance. Revision 4 currently admits both settings. Distinguish them before combining or resuming products across CPU configurations. The observed WASP-15b result gives no reason to restart this run.

The survey documentation also needs updating at `docs/RECIPE_USED.md:34,136`.

#### 2. A failed detector lookup can lead to premature raw-file deletion

**`bb85740` review — `queue.sh:179–195`**

`process()` does not check whether `read ... < <(info "$t")` succeeds. With `set -u`, a failed producer leaves `dets` as an empty string. Both detector loops then execute zero times, and execution reaches deletion of `uncal`.

I reproduced the relevant Bash control flow with a failing producer and a harmless print in place of deletion. This is a pre-existing vulnerability in the modified function.

The queue also lacks a final independent check that every expected detector has a current, readable Stage 3 spectrum before deletion.

**Before use:** Fix before relying on unattended recovery. For this run, verify the detector records and integration counts. A lookup failure would ordinarily cause a later step to fail, so this is primarily a data-loss and re-download risk.

#### 3. Completion markers can bypass revision checks, and concurrent queue launches can defeat claims

**`bb85740`, `c671a0e` — `queue.sh:112–135,211–245`**

Three separate issues remain.

- A retained `.done` skips the target before `kept_stage3()` checks its revision. Four `.done` files are tracked in Git. Their corresponding earlier comparison records lack the current revision.
- A second queue launch removes `.claimed` directories belonging to the first queue. Both launches can then process the same target.
- On the Stage 3 resume path, `.downloaded` is created before `.staged` in the same `touch` invocation. A lane can observe the first marker before the second exists and attempt Stage 1 without raw files.

I traced the shell branches and inspected the live marker directory. None of the ten active targets retained an old `.done` in the inspected working tree. The leftover WASP-127b markers are outside the target list.

Within a single uninterrupted launch, the atomic `mkdir` claim correctly prevents two lanes from taking the same target.

**Before use:** Verify current completion and revision records independently of `.done`. Fix marker validation and introduce a queue-wide lock before future unattended restarts.

#### 4. Stage 3 provenance and fit freshness are still incomplete

**`bb85740` — `reduce.py:113–125,156–166,235–243,363–374`; `compare.py:37–62,125–135,150–171`**

The new chronological checks correctly reject the straightforward stale-fit cases. Several substitutes can still pass silently.

- `stage3_is_current()` checks only revision and whether `masked_columns` is a list. It ignores target, detector, observation, input identity and actual spectrum contents.
- Stage 3 can be run manually over an older Stage 2 folder and receive a fresh revision-4 marker.
- The comparison checks the Stage 3 completion marker's timestamp, not the spectrum file's timestamp. Replacing the spectrum inside a completed folder escapes detection.
- `fitted_rp()` checks fit CSV timestamps but does not establish the provenance of the sample files or `bins_*.txt`. Replacing a science bin file with another of equal length silently relabels fitted depths.
- A standalone comparison can overwrite science CSVs before failing on another detector, leaving an earlier successful `compare.json` in place.

I traced these paths through the driver and the retrieval builder. The builder checks `pass_all`, filename and revision at `code/retrieval_spec_builder/build_survey.py:139–156`, but does not bind the CSV contents to the comparison.

The queue's new `set_aside()` substantially reduces these risks during normal operation.

**Before use:** Verify the Stage 3 input directories and compare each bin file against the corresponding LCData `wave_low` and `wave_hi` arrays. Resolve any discrepancies before accepting the spectra. Durable provenance checks are warranted before manual reruns.

#### 5. The published-grid limb-darkening mismatch remains real

**`bfaaf9d`, `7139760` — `reduce.py:194–220`; `templates/S4.ecf:33–40`**

The science-only guard leaves published bins exposed to the same Eureka! behavior that motivated the fix.

I verified that Eureka! uses the supplied lower and upper edges for flux extraction (`s4_genLC.py:495–496`), but consecutive lower edges for limb darkening (`generate_LD.py:69–74`).

TOI-1130b provides a concrete example. One NRS2 comparison bin spans 4.335270–4.371910 µm. Its limb darkening extends to 4.374755 µm, an extra **7.8% of the bin width**.

I reproduced the stored earlier coefficients exactly using the earlier `minmu=0.2`, then calculated both edge conventions using the current `minmu=0.1` and cached stellar grid. A synthetic BATMAN fit using the previous orbit and observation times gave maximum depth shifts of approximately 0.02 ppm on NRS1 and 0.43 ppm on NRS2.

**Before use:** Correct or quantify this before claiming exact published-band comparisons. The measured scale is small. I found no evidence that it changes the science spectrum or overturns the TOI-1130b verdict.

#### 6. The edge join can conceal a genuine tiny gap or change column membership

**`7139760` — `reduce.py:211–221`**

The join cannot determine whether a difference was intentional. After rounding, its tolerance admits a difference of exactly one decimal step.

| Quantity | Maximum |
|---|---:|
| Change made by the join to an already rounded edge | 0.000001 µm |
| Change relative to the original unrounded edge, including rounding | 0.0000015 µm |
| Join alone at the affected G395H wavelengths | Approximately 0.0015 pixel |

A genuine unrounded gap approaching 0.000002 µm can round to a one-step gap and disappear. A two-step **rounded** gap is rejected.

I demonstrated a column changing membership using an upper edge of 3.300000 µm, a following lower edge of 3.300001 µm and a column at 3.3000005 µm. Eureka!'s half-open interval includes that column after joining.

For the actual science grid:

- Six NRS1 and five NRS2 boundaries move.
- The original adjacent-edge mismatches are all below 0.000000464 µm.
- Across the available Stage 3 wavelength arrays for six queued G395H targets, **no detector column changed membership**.

**Before use:** No correction needed for the examined grids. Check the remaining wavelength solutions when available. Apply a stricter input-grid policy if intentional sub-pixel gaps ever become supported.

#### 7. The new edge-joining test cannot detect removal of the join

**`7139760` — `tests/test_driver.py:348–353`**

The `touching` portion of `test_a_bin_with_every_column_masked_is_refused` rounds to the following edges before the join executes.

```text
3.200000  3.300000
3.300000  3.400000
3.400000  3.500000
```

I disabled the join in memory and the assertion still passed. The example tests ordinary rounding.

The `bfaaf9d` large-gap example does exercise its guard. The `bb85740` timestamp and missing-column-list assertions are meaningful. I also confirmed that reverting the edge filter to `nearest` fails both new bad-column examples, while `mirror` passes.

`c671a0e` adds no automated reference-conversion or CPU-invariance test.

**Before use:** No product correction. Repair the regression test before relying on it to protect future grid changes.

#### 8. A nonfinite autocorrelation estimate bypasses the chain floor

**Pre-existing — `reduce.py:437–443`; `compare.py:57`; `white_fit.py:152–156`**

An in-memory chain with a constant parameter returned `NaN` from `chain_over_tau()`. Both callers test only whether the result is below 20. That comparison is false for `NaN`.

An invalid chain can therefore escape this quality check.

**Before use:** Check that every reported chain statistic is finite and above threshold. Add an explicit finiteness guard.

### New targets and published references

#### System parameters

All eight requested fields for both targets exactly match `records/planet_parameters/pscomppars.csv` and the saved `reduction_params.csv`. The transit durations match too.

| Parameter | WASP-94Ab | NGTS-2b |
|---|---:|---:|
| Period, days | 3.950190 | 4.511164 |
| Reference transit, BJD | 2458300.64763 | 2457759.1261 |
| a/R★ | 8.44 | 7.714 |
| Inclination | 88.7° | 88.5° |
| Rp/R★ | 0.1094 | 0.09619 |
| Teff | 6170 K | 6478 K |
| log g | 4.27 | 4.197 |
| [Fe/H] | +0.26 | −0.06 |

**WASP-94Ab — `targets.toml:227–244`.** The adopted values have published catalogue support. The archive combines an older period with a more recent transit epoch. The period associated with that epoch is 3.9502001 days. The JWST Eureka! white-light result gives a/R★ = 7.246, inclination 88.47° and Rp/R★ = 0.10606. Its stellar inputs are 6194 K, 4.210 and +0.320. [NASA archive](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/DisplayOverview/nph-DisplayOverview?objname=WASP-94+A&type=PLANET_HOST) · [Ahrer et al. 2025, Tables 1–2](https://evamariaa.github.io/files/ahrer-jwst-wasp-94ab.pdf)

The driver's predicted visit midpoint is about **9.7 minutes early**. The fitted orbit can accommodate this. The stellar difference deserves attention because I checked that it selects a different nearest Stagger gravity grid point, 4.5 versus 4.0.

**NGTS-2b — `targets.toml:247–264`.** The discovery ephemeris is legitimate. The JWST analysis uses 4.511123 days and the same stellar parameters as the driver. Its Tiberius weighted white-light solution gives a/R★ = 7.709, inclination 87.276° and Rp/R★ = 0.099292. [NASA archive](https://exoplanetarchive.ipac.caltech.edu/overview/NGTS-2) · [Fairman et al. 2026, Table 1 and Section 2](https://arxiv.org/html/2603.18332v1)

The driver's predicted midpoint is **35.4 minutes late**. I checked both predictions against the actual archived light-curve time spans. Both satisfy the driver's starting-time guard.

**Disposition:** Neither target has a transcription error requiring a restart. Check the fitted white-light solutions against the published values. Document the WASP-94Ab stellar-grid difference when interpreting its comparison.

#### Is Tiberius a fair known answer for NGTS-2b?

**Yes, as a cross-pipeline validation.** It cannot establish exact reproduction of Eureka!.

Fairman et al. use Tiberius and ExoTiC-JEDI, with different extraction and fitting choices. Tiberius uses least-squares fitting, rescales photometric errors and fixes a common weighted orbit across detectors. The driver uses detector-specific orbits and samples the error multiplier. The paper reports small systematic differences around 4.2–4.8 µm, where ExoTiC-JEDI tends to be deeper. [Fairman et al., Sections 2.2–2.3](https://arxiv.org/html/2603.18332v1)

I independently compared the archived R100 reductions using the driver's offset and residual arithmetic, retaining 30 bins per detector.

| Comparison | NRS1 | NRS2 |
|---|---:|---:|
| NGTS-2b ExoTiC-JEDI minus Tiberius offset | +5.7 ppm | +17.7 ppm |
| Median absolute residual | 0.215σ | 0.226σ |
| Median error ratio | 1.049 | 1.008 |
| WASP-94Ab Eureka! versus Tiberius median absolute residual | 0.169σ | 0.154σ |

The NGTS-2b calculation pairs corresponding channels, whose reported wavelength centers differ slightly, so it is an indicative comparison. Both examples comfortably clear the numerical bar.

Expect pipeline-dependent offsets and channel differences of tens of ppm. A failure deserves investigation before attributing it to the driver. I see no evidence supporting a relaxed threshold specifically for this target.

#### Reference conversion

**`c671a0e` — `records/reduction_checks/bowie_align_references/make_reference.py:24–39` at that commit.**

I checked all 122 output rows against the source archives.

- **WASP-94Ab:** The text header misleadingly says full width. The values are half widths. The independently stored HDF5 bin geometry confirms the script's interpretation.
- **NGTS-2b:** The second column is full width and the depths and errors are ppm. Both conversions are correct.
- Both detector splits correctly yield 30 and 31 bins.
- The radius conversion and linearized error propagation invert the arithmetic used by `compare.py`. The largest reconstructed depth discrepancy was approximately 0.000011 ppm.

The NGTS-2b text input is rounded. Its reconstructed edges differ from the higher-precision light-curve HDF5 edges by at most 0.00000072 µm. Using those HDF5 edges would remove the small published-grid discontinuities.

### Other checks that passed

- `bb85740` correctly increments the extraction revision to 4 and refuses older or incomplete records.
- The Stage 4 template change alters comments only. The installed clipping implementation indeed uses a moving boxcar mean.
- `set_aside()` covers both fresh and resumed passes, including white fits, bins, exported spectra and comparisons.
- The two new CPU sets each contain 18 CPUs and are disjoint.
- The G395M constant-R grid remains contiguous.
- The new program and observation identifiers agree with the recorded transit visits.
- The queue passes Bash syntax checking.

### What I could not verify

I did not execute the file-writing pytest suite, launch another reduction, modify markers or download additional data. I used read-only inspection and in-memory numerical checks.

The complete ten-visit products were unavailable during this review. In particular, I could not establish CPU equivalence for every detector, determine the final comparison verdicts, or measure the WASP-94Ab stellar-grid sensitivity through a complete refit.

**My recommendation is to let the current run continue, retain its provenance, and verify the completed products against the checks above before scientific use.**

### The brief this review answered

You are an independent reviewer of a JWST transit data-reduction driver. Read-only: change no file.

Repository: /home/imalsky/VULCAN_Project/sulfur_survey_paper (git, branch main).
The driver is in code/reduction_pipeline/ (reduce.py, compare.py, white_fit.py, queue.sh, targets.toml,
templates/, tests/test_driver.py). It wraps Eureka! 1.4 Stages 1 to 5 for NIRSpec G395H and G395M.
Its settings and their sources are listed in docs/RECIPE_USED.md. A run of ten visits is in progress from this
code, and the queue deletes each visit's raw files after Stage 3, so a defect in Stages 1 to 3 costs a new
download.

Four commits have had no independent review. Read each with `git show <hash>`:

1. bb85740  changes made after an earlier outside review (comparison refuses stale fits, the queue moves old fit
   products aside, a bad-column edge case, the Stage 4 template).
2. bfaaf9d  the driver refuses a science-bin grid with a gap.
3. 7139760  science-bin edges that miss by one rounding step are joined, so the gap guard passes the G395H grid.
4. c671a0e  two new targets (WASP-94Ab, NGTS-2b) with their published reference spectra, made by
   records/reduction_checks/bowie_align_references/make_reference.py; queue lanes of 18 CPUs.

For each commit, check independently and report:

- Any defect that would change a spectrum, an error bar, or the pass/fail verdict of compare.py.
- Any way a stale or wrong product could be used silently (a fit older than its spectrum, a Stage 3 folder from an
  older revision, a marker left behind, two lanes writing the same folder).
- In 7139760: can joining edges within 1.5 rounding steps ever move a bin edge that was meant to differ, hide a
  real gap, or change which detector columns enter a bin? State the largest shift it can make, in um and in
  G395H pixels.
- In c671a0e: are the system parameters in targets.toml for WASP-94Ab and NGTS-2b consistent with the published
  values you know (period, mid-transit time, a/R*, inclination, Rp/R*, stellar Teff, log g, [Fe/H])? Is the
  reference for NGTS-2b (a Tiberius spectrum, since the record holds no Eureka! spectrum) a fair known answer for
  the pass bar in compare.py, and what difference between pipelines should be expected there? Does
  make_reference.py convert units and bin edges correctly?
- Whether the tests added in these commits can fail (name any that cannot).
- Whether the change of `ncpu` from 32 to 18 can change any Stage 1 to 5 result (not only its run time).

Form of the answer: a list of findings, most serious first. For each: the file and line, what is wrong, how you
checked it, and whether it must be fixed before the run's products are used. Then a short list of what you
checked and found correct. Say plainly what you could not check.
