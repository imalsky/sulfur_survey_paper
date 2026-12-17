# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

None open.

Decided, and written into `methods.md`: 15 planets, 13 that pass the cuts and 2 by the sulfur rule (WASP-94Ab
and Kepler-12b out; the limb cut may be looked at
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

1. **G395H and G395M.** Refitted with the new limb darkening at Stage 1-3 revision 4: nine visits are accepted
   (two on assigned slopes). Left: a longer white-light chain for all ten at the next refit (WASP-94Ab stopped at
   its floor); the ramp rule and the crossing masks in the white-light fit; a target for HAT-P-1b. The spec
   builder refuses WASP-166b and HAT-P-30b while their `compare.json` reads fail: their accepted slopes need a
   sourced, machine-readable entry it reads, with a test, before their specs are rebuilt.
2. **WASP-107b and GJ 3470b (sulfur rule).** Prove each visit in the manifest (public, a transit, published;
   GJ 3470b G395H 4536/1 only with a paper), the screens the 13 went through (eccentricity, limb asymmetry,
   ephemeris, own team), a UV source for GJ 3470, then system numbers, reductions and specs.
3. **NIRCam (7 visits), MIRI (4), SOSS (5).** For each mode: reproduce its baseline record, close its
   choices, pass a known-answer visit and an injection test. MIRI enters a fit from 5 to 10 um only. The SOSS
   visits use exoTEDRF for Stages 1-3 (decided), with our light-curve fits.
   The choices for these modes are decided (`methods.md` "Data"). A draft recipe per mode is written and
   reviewed; the driver changes wait for the queue. Owed before the visits they touch:
   - the ramp rule in the driver (it is in `methods.md` and not coded; MIRI is 377 ppm high without it), and
     how the ramp is fitted per channel: left free in every channel, least squares does not pin it down
     (`notes.md` "PRISM baseline form"). It needs a rule and an outside review;
   - MIRI: the WASP-39b pilot matches its baseline record (`notes.md` "MIRI pilot"). Owed: one arm with
     clipping (it needs the raw data again; the first group stays, decided); the bad-row rule in the driver,
     with its neighbour rows tested apart; the guard on files under 100 integrations; the templates;
   - the rule for a spot-crossing window where a paper gives none (WASP-80b MIRI);
   - SOSS: the baseline record is reproduced with both passes from raw data (`notes.md` "SOSS, both passes
     from raw data"); one first pass per visit is the rule. Owed: the SOSS path in the driver; a
     trace-width series and trace check per visit, since exoTEDRF Stages 1-3 give the width screen nothing
     to read;
   - an explicit review before accepting HD 189733b F322W2 and WASP-80b F444W;
   - NIRCam: the F322W2 pilot is done and its four choices are decided (`notes.md` "NIRCam pilot"). Owed: the
     F444W pilot, then the templates in the driver.
4. **Build HAT-P-1b and WASP-80b:** system numbers, UV file, specs, starspot estimate.
5. **Starspot sensitivity test for every planet:** each final fit with and without a spot term, HD 189733b
   first. Owed first: the design (the term's settings; a second run or a reweighting of the posterior).
6. **Absorber screen** on every planet over its full band, with C2H4, on the final spectra. CS2 is now in every
   fit; the change in S/O without it is owed for WASP-80b.
7. **Before the first final run:** the NAS pins are 51 and 16 commits old; the final code path runs once end to
   end (about 1 h). The spec builder is fixed and reviewed. The cold check on two full batches of the saved
   WASP-39b posterior passes its shift limit and fails its lost-rows limit (item 8).
   Detail: `records/retrieval_method_checks/pre_final_review/findings.txt`.
8. **Cold check: a second solve of the lost rows** (decided; built and reviewed in vulcan-retrieval). A row
    counts as lost only after a second cold solve at three times the step cap; the 15 % limit is unchanged.
    Owed: one GPU batch of the 601 rows the two saved WASP-39b cold batches lost (`scratch/cold_check/
    second_cap.pbs` in vulcan-retrieval, about 2 hours), to see how many are still lost before any rule
    changes. Evidence: vulcan-retrieval notes "Warm starts".
9. **Injection tests of S/O** (three truths on WASP-39b, then a hot G395H-only and a cool methane-rich case),
    after the in-house spectra pass. One NAS job of about 46 h each.
    They also fix the thresholds of the S/O classes, before any final run.
10. **The review's should-fix list:** orbit and limb-darkening errors, the S/H corner, UV and mass sensitivity, the
    report line for S/O without the Mie cloud; a pass bar that knows the two reductions share photons, with the
    audits' absolute, shape, band (SO2, CO2), science-grid and column, group and amplifier checks.
    Detail: `notes.md` "Outside reviews".
11. **Three pilots, then every planet.** WASP-39b, WASP-80b and WASP-15b go through the whole final path
    first (own spectra, rebuilt spec, NAS run, cold check, report). Then the other 10. Hard planets need a
    chained resume job.
12. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case.
13. **Old scratch:** one held folder in the JWST tool; the survey reports still to move.
14. **Code cleanup: the reduction driver.** The spec builder and the record scripts pass the configured linters: the
    builder with 10 `Any` and loosely typed public arguments, the records with the rules whose fix would change
    code switched off (1,247 findings with every rule on). The driver has 116 lint findings; the queue has
    ended, so it can be cleaned now, in one pass of its own. Proof
    owed with it: the tests, and a Stage 4 rerun on kept Stage 3 output with identical light curves. Then install
    the pre-commit hooks. The shell scripts in `records/` are left as they ran.
15. **Driver hardening from the review of the fix commits** (`notes.md` "Outside reviews"), after the
    queue ends: a fixed core count for the cosmic-ray step; no raw-file delete after a failed detector lookup; a
    `.done` marker that is checked against the revision; one queue at a time; a seed that also covers emcee's
    moves, so a fit repeats; a test of the Stage 4 limb-darkening step end to end, and the model file's origin
    saved with each reduction.
    Until then each product is checked by hand first.
16. **Review findings, sorted** (`notes.md` "Outside reviews: findings of our own work that are still open").
    With the next Stage 1-3 change, since they need raw data again: the `p7thresh` 60 test against smaller
    values; whether the jump-step fix of stcal 1.22.1 touches our runs; the one-row background asymmetry, on
    each mode's replica (`errors_found.md` item 14). With item 15, since they change no number: durable
    Stage 3 and fit provenance; `.downloaded` set before `.staged`.
17. **Injection into the raw ramps** (an outside review): done for G395M (WASP-166b) and G395H (WASP-15b,
    both detectors). Every injected change returns within 2 ppm, 4 ppm in a feature and 2.5 ppm/um, also with
    the unchanged orbit (`notes.md` "Injection into the raw ramps"). Owed: the same test for each new mode.
18. **The planet mass as a sampled parameter** (decided): the code and the spec builder are done and reviewed,
    and six specs are rebuilt with it. Owed: the specs of WASP-39b, HD 209458b, HD 189733b, WASP-80b, HAT-P-30b,
    WASP-166b and HAT-P-1b still fix the mass (they also keep the old 200 K floor and sample target) and are
    rebuilt when their spectra are accepted, before any run; paired fits that show the cost.
19. **Low priority, for later:** look at the limb-asymmetry cut again (published one-column biases do not
    follow the limb temperature difference); rerun the planet search with the temperature floor near 400 K.
