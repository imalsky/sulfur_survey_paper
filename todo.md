# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

1. **The ramp fits: how emcee starts** (tests in `scratch/ramp_rule/analysis/`). Our least-squares start parks
   some ramp fits at the 1/day floor (NGTS-2b: ramp BIC 63 worse than the nested linear fit) and stalls HD 189733b
   F444W (19.75 autocorrelation times). Without it, HD 189733b converges (37.9) but walkers strand 1-1.7 h off in
   t0 where the start ephemeris is off, which the floor does not catch. 93 of 105 public fit files start emcee at
   the solution without least squares; that rule is being tested now. Not decided yet.
2. **WASP-39b MIRI pass bar** (`records/reduction_checks/baseline_miri/driver_trace/`): with the ramp rate free
   per channel, as the published fit, it passes only with the chain floor relaxed (median 0.483, error ratio
   0.84); channels 16-17, where the ramp is absent, stay under the floor at 12,000 steps; a 5/day rate floor or a
   normal prior does not fix it (the normal one fails the bar). How the floor treats a channel with no ramp is
   yours to decide, after item 1's test.
3. **HAT-P-12b SOSS order 1 fails only the slope check** (+43.7 ppm/um, 4.9 scaled errors; order 2 passes;
   `records/reduction_checks/baseline_soss/known_answer/trace_fit.log`): 38 of the 44 ppm/um come from two stated
   rules, the orbit fitted per order (+22.8) and fixed MPS-ATLAS limb darkening (+15.3). Accept it as the
   WASP-166b and HAT-P-30b slopes were (`accepted_comparisons.csv`)? Recommended: yes.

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
   commit (delete the `.done` markers first: the queue skips a target that has one); a target for HAT-P-1b;
   WASP-127b (a reserve) still has `reduce=yes` in the manifest and a target table.
2. **WASP-107b and GJ 3470b (sulfur rule).** Visits proved (`records/planet_selection/visit_plan/visits.csv`);
   GJ 3470 takes GJ 15A as UV proxy. Left: the screens the 13 went through, system numbers, reductions, specs.
3. **NIRCam (11 visits), MIRI (5), SOSS (6).** NIRCam and MIRI are in the driver; SOSS is being wired in. Left per
   mode: known-answer visit through the driver (NIRCam F322W2 passed), raw-ramp injection test, one outside review,
   its settings table (NIRCam written); MIRI's clipping arm; a WASP-80b MIRI spot-window rule; a SOSS trace check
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
20. **Driver edits waiting for the HAT-P-12b SOSS test to end** (visit audits, `scratch/visit_audit/`): MIRI
    `pub_file` to the four `*_pinned.csv`; HD 189733b to `F322W2_Zhang.csv`/`F444W_Zhang.csv`; HAT-P-1b target and
    manifest row; a tilt step allowed with a start trim (TOI-1130b SOSS kink); no WASP-96b SOSS step, its two
    field-star dilutions; TOI-1130b 3385/3 excluded; SUBSTRIP96 for WASP-166b SOSS; WASP-107b F444W cut at 4.998 um
    and integrations 475-490 masked; HD 189733b F322W2 spot window at Fu et al.'s integrations 6500-7200; GJ 3470b
    label (Pegasus); WASP-127b off `reduce=yes`; WASP-80b F322W2 to `F322W2_Triantafillides.csv`;
    GJ 3470b F322W2 rows 130-140 masked (a background star, Beatty et al. 2024); WASP-107b G395H spot window BMJD
    60118.457274-60118.466711 (`records/reduction_checks/wasp107b_spot_window/`, the 1.5x window).
21. **NIRCam wavelength solution:** Zhang et al. 2025 report a 30 nm error in solutions before Sept 2023, which the
    Fu, Xue and Bell references predate; measure the shift of their bins against ours before those comparisons.
22. **WASP-80b:** a spot-window rule for F444W and MIRI (inputs on disk: Zenodo 24953069, 25105532) and the
    limb-darkening check before its visits run.
