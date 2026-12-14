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
