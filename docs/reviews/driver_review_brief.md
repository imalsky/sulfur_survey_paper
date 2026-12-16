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
