# Independent review of the reduction driver (per-detector white-light fit, tilt events, chain floor)

Brief: `driver_review_brief.md`. The review read `reductions/driver/`, `reductions/tests/`, the installed Eureka!
1.4 and emcee sources and the saved papers, and ran short calculations; it changed no file. It read the driver
check while that was still running: WASP-39b had finished, HAT-P-12b had finished only its white-light fit.

## Plain summary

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

## Bugs and wrong claims (most serious first)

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

## Answers to the brief's questions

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

## Departures from stated published choices

- **Alderson et al. 2023, Eureka! pipeline 11** (2211.10488.txt:752-754): "the three integrations during the tilt
  event clipped", with the step time taken from the NRS1 white-light fit and both limb-darkening coefficients
  fitted. The driver removes one integration, matching only their ExoTEP pipeline ("removed the first point",
  line 673). In the check's WASP-39b white residuals, integration 271 is +176 ppm on NRS1 and +174 ppm on NRS2,
  about 1 sigma and the same sign: a weak hint of a partly affected integration.
- **KELT-7b, a BOWIE-ALIGN Eureka! reduction** (2509.12479.txt:190): "We further fit for the step time and step
  amplitude", per detector, then fixed the time for the channel fits. The driver fixes the step time by hand.
- **Fixing both limb-darkening coefficients** matches HAT-P-30b. It departs from Alderson's pipeline 11 and from
  KELT-7b.

## What the papers do not say

- **Integration 270.** Alderson et al. do not give it. A grep for "270" and "integration #" finds nothing; the
  paper says only "~3 integrations". Citing Alderson for the number in targets.toml and RECIPE_USED.md overstates
  the source.
- **Trimming at the start.** BOWIE-ALIGN does not say whether integrations are trimmed. The first WASP-39b
  residuals are -1061 ppm (NRS1) and -988 ppm (NRS2), untrimmed, and inside both screens' blind zone. Alderson's
  other pipelines dropped 10-15 integrations.
- **Step prior.** The +-0.1 bound and the uniform prior shape are not stated.
- **Screens.** No paper uses an automatic stop rule. The ExoTEP pipeline used a running median of the PSF width
  only to locate the event.

## Other numbers from the check run (WASP-39b, measured)

- **NRS1 vs NRS2 mid-transit times.** They differ by 9.2e-5 d (8 s), about 3.0 sigma combined. This is allowed,
  since the detectors are fitted separately.
- **New vs old fit.** NRS1 t0 is 3.9 s earlier than the old joint fit, and a/R* is 11.449 against 11.434.
- **HAT-P-12b.** Its t0 is within 0.6 s of the published mid-transit time.
- **Channel step sizes** range from -4057 to -1844 ppm on NRS1 and -3001 to -2144 ppm on NRS2.

## Not checked

- HAT-P-12b's channel fits and comparison, which had not finished.
- The other five visits (TOI-1130b, WASP-127b, WASP-96b, HAT-P-26b, WASP-166b). The gap and red-noise cases in
  item 1 are inferred.
- Integration 270 against guide-star data.
- The numbers in RECIPE_USED.md beyond the tilt rows.
