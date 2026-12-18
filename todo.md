# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

1. **The ramp rule** (tests in `scratch/ramp_rule/analysis/`, three rounds). The start was never the problem;
   the BIC choice reads the medians (`bugs_found.md`) and its rate bound (500/day) has no source. With the
   field's bound (1-100) and the BIC at the best fit, NGTS-2b NRS2 takes a ramp by 0.37 on a visit with no
   visible ramp, moving an accepted spectrum by 0.8 errors. Being measured: what each visit's paper does (to list
   the ramp per visit, as tilt events are) and how many accepted visits a BIC rule would flip.
2. **The chain floor where a channel has no ramp** (WASP-39b MIRI): with the rate free per channel, as every
   published file has it, all four pass-bar checks pass, but channels with no ramp miss 20 autocorrelation times
   at 6,000 steps; their tau keeps growing with chain length, and the depths move at most 0.10 errors from 6,000
   to 34,000 steps. Question to come, with the numbers: should the floor gate only the depth (and the orbit in the
   white light), with the ramp parameters reported?
3. **HAT-P-12b SOSS order 1 fails only the slope check** (+43.7 ppm/um, 4.9 scaled errors; order 2 passes;
   `records/reduction_checks/baseline_soss/known_answer/trace_fit.log`): 38 of the 44 ppm/um come from two stated
   rules, the orbit fitted per order (+22.8) and fixed MPS-ATLAS limb darkening (+15.3). Accept it as the
   WASP-166b and HAT-P-30b slopes were (`accepted_comparisons.csv`)? Recommended: yes.
4. **HD 209458b NIRCam reference re-placed on our columns** (`92491a2`): Xue et al. 2024 appear to use the
   pre-2023 NIRCam wavelength map, up to 50 nm off (`errors_found.md` item 21), so `targets.toml` now points at a
   copy of their spectrum with each bin moved to our columns, as for MIRI. The F444W case rests on inference
   only. Keep the re-placed copy, or compare with the file as published? Recommended: keep, and run both
   comparisons when the visit runs.

Decided, and written into `methods.md` or `extensive_methods.md`: 15 planets, 13 that pass the cuts and 2 by the
sulfur rule (WASP-94Ab and Kepler-12b out; the limb cut may be looked at
again later); NIRSpec PRISM is not used; limb darkening is interpolated to each host; the 700 K floor stays,
with its limit stated; MIRI stays 5-10 um; Kzz stays constant, as a limitation; no H-; no hierarchical model
for now; the limb-asymmetry limit is 300 K; the stellar UV rule stays as it is; SOSS has one first pass per
visit; MIRI keeps the first group of each ramp; the NIRSpec spatial profile uses every file from the next
change to Stages 1-3 on; the planet mass is sampled with a normal prior (item 18); the slope counts in the
pass bar; WASP-107b and GJ 3470b join by the sulfur rule (published SO2 detections; results with and without
them); the Kzz prior stays 1e7-1e12; no author is emailed; each job has the time for the cold check; WASP-166b
and HAT-P-30b NRS2 are used, their slopes assigned; a longer chain for every visit at the next refit; the
white-light residual screen stops at 7; TOI-1130b gets no step, its limit stated. The retrieval files of the
removed planets are deleted.

## Work

1. **G395H and G395M.** Nine of ten visits accepted at revision 4 (two on assigned slopes,
   `data/inhouse_reductions/accepted_comparisons.csv`). Left: every visit reruns Stages 4-5 once for the ramp
   choice and the 6000-step chain (WASP-94Ab's refusal included), then the two accepted rows get the new
   commit (delete the `.done` markers first: the queue skips a target that has one); HAT-P-1b (new) runs once.
2. **WASP-107b and GJ 3470b (sulfur rule).** Visits proved (`records/planet_selection/visit_plan/visits.csv`);
   GJ 3470 takes GJ 15A as UV proxy. Left: the screens the 13 went through, system numbers, reductions, specs.
3. **NIRCam (11 visits), MIRI (5), SOSS (6).** NIRCam and MIRI are in the driver; SOSS is being wired in. Left per
   mode: known-answer visit through the driver (NIRCam F322W2 passed), raw-ramp injection test, one outside review,
   its settings table (NIRCam written); MIRI's clipping arm; a SOSS trace check
   (`notes.md` "Current state"); for each MIRI planet, one retrieval with the cut at 9 um to show the result holds.
4. **Build HAT-P-1b and WASP-80b:** system numbers, UV file, specs, starspot estimate.
5. **Starspot sensitivity test for every planet:** each final fit with and without a spot term, HD 189733b
   first. Owed first: the design (the term's settings; a second run or a reweighting of the posterior).
6. **Absorber screen** on every planet over its full band, with C2H4, on the final spectra; the change in S/O
   without CS2 for WASP-80b.
7. **Before the first final run:** update the NAS pins; run the final code path once end to end (about 1 h).
   Detail: `records/retrieval_method_checks/pre_final_review/findings.txt`.
8. **Cold check, second solve of lost rows** (decided, built): one GPU batch of the 601 rows lost on WASP-39b
   (vulcan-retrieval `scratch/cold_check/second_cap.pbs`, about 2 h) before any rule changes.
9. **Injection tests of S/O** (three truths on WASP-39b, a hot G395H-only and a cool methane-rich case), after
   the in-house spectra pass; one NAS job of about 46 h each. They fix the S/O class thresholds first.
10. **The review's should-fix list** (`notes.md` "Outside reviews"): orbit and limb-darkening errors, the S/H
    corner, UV and mass sensitivity, S/O without the Mie cloud, the audits' extra pass-bar checks.
11. **Three pilots, then every planet.** WASP-39b, WASP-80b and WASP-15b through the whole final path first
    (own spectra, rebuilt spec, NAS run, cold check, report), then the rest; hard planets need a chained job.
12. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case.
13. **Old scratch:** one held folder in the JWST tool; the survey reports still to move.
14. **Code cleanup of the reduction driver** (lint findings), in one pass of its own, proved by the tests and a
    Stage 4 rerun with identical light curves; then install the pre-commit hooks.
15. **Driver hardening** (`notes.md` "Outside reviews"): fixed core count for the cosmic-ray step, no raw delete
    after a failed lookup, `.done` checked against the revision, one queue at a time, seeded emcee moves, an end-to-
    end limb-darkening test with the model's origin saved. Until then each product is checked by hand.
16. **Review findings for the next Stage 1-3 change** (`notes.md` "Outside reviews: findings of our own work that
    are still open"): `p7thresh` 60 against smaller values, the stcal 1.22.1 jump fix, the one-row background
    asymmetry (`errors_found.md` item 14); with item 15, durable provenance.
17. **Injection into the raw ramps:** done for G395M and G395H (`notes.md` "Injection into the raw ramps");
    owed for each new mode (item 3).
18. **Sampled planet mass** (decided, coded): rebuild the specs of WASP-39b, HD 209458b, HD 189733b, HAT-P-30b
    and WASP-166b, which still fix it, when their spectra are accepted; paired fits that show the cost.
19. **Low priority, for later:** look at the limb-asymmetry cut again (published one-column biases do not
    follow the limb temperature difference); rerun the planet search with the temperature floor near 400 K.
20. **Visit-audit driver edits, what is left:** Stage 4-5 reruns of the changed visits (reviewed); WASP-96b SOSS
    field-star dilution (a per-wavelength subtraction, Radica et al. 2023 Section 2.2.4; check whether exoTEDRF
    has it) left uncorrected; SUBSTRIP96 for WASP-166b SOSS. The TOI-1130b SOSS step stays at integration 217:
    the paper's MJD read as BMJD_TDB, as JWST light-curve times are; the white-light statistic there (3.1, peak
    at 237) is below the screen's 7 and cannot place it.
