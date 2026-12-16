# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

1. **Limb-asymmetry cut.** An external collaborator advises dropping planets with strong limb asymmetry. Their
   papers give 449 +- 83 K between the limbs for WASP-94Ab and 650 K for Kepler-12b. Drop both (13 planets),
   and by which one rule? A rule on detection significance may also remove WASP-39b.
2. **Mass:** a Gaussian prior at the measured mass, in place of a fixed mass (same collaborator; our own test
   moved CO2 by 3.9 sigma for +1 sigma in mass on WASP-39b).
3. **MIRI red cut:** 10 um (now) or 9 um (the collaborator's advice).
4. **Limb darkening:** MPS-ATLAS set 1 is decided. Open: nearest node, or interpolation to the star with our own
   step feeding Eureka! a coefficient file. The nearest node costs WASP-80b up to 40 ppm (0.85 bin errors).
5. **Sensitivity runs on the pilots:** Kzz that varies with pressure, and a scaled stellar UV.
6. **A hierarchical model for a population trend,** and a collaborator for it.
   Also from the same comments, as tests with no decision needed: bin the finer published-bin fits down to
   R = 100 and compare; check the literature for an eccentric orbit of each of the 15 planets.

## Work

1. **G395H and G395M reruns.** The queue is reducing 10 visits at Stage 1-3 revision 4 (WASP-15b first, then
   the 7 older visits, WASP-94Ab and NGTS-2b). Then: check the WASP-166b and HAT-P-12b outlier bins; the ramp
   rule and the crossing masks in the white-light fit; the injection and seed-repeat tests at this recipe; a
   target for HAT-P-1b (it has no published table to compare with); the figure of ours against published.
2. **NIRCam (7 visits), PRISM (3), MIRI (4), SOSS (6).** For each mode: reproduce its baseline record, close its
   choices, pass a known-answer visit and an injection test. MIRI enters a fit from 5 to 10 um only. The SOSS
   visits use exoTEDRF for Stages 1-3 (decided), with our light-curve fits.
   The choices for these modes are decided (`methods.md` "Data"). A draft recipe per mode is written and
   reviewed; the driver changes wait for the queue. Owed before the visits they touch:
   - the ramp rule in the driver (it is in `methods.md` and not coded; MIRI is 377 ppm high without it);
   - limb darkening from MPS-ATLAS set 1 in the driver: the template, the prefetch, a guard that refuses a bin
     with no grid row inside it, and a refit of Stages 4-5 of every finished visit (`notes.md` "Limb-darkening
     grid");
   - the PRISM time baseline (line, ramp, quadratic) on the record's light curves, with an outside review;
   - MIRI: one run with trace position and width terms; the bad-column rule along MIRI's axis;
   - the rule for a spot-crossing window where a paper gives none (WASP-80b MIRI);
   - SOSS: the replica of the HAT-P-12b record on its own software; a trace-width series and trace check per
     visit, since exoTEDRF Stages 1-3 give the width screen nothing to read;
   - an explicit review before accepting Kepler-12b, HD 189733b F322W2 and WASP-80b F444W.
3. **Build HAT-P-1b and WASP-80b:** system numbers, UV file, specs, starspot estimate.
4. **Starspot sensitivity test for every planet:** each final fit with and without a spot term, HD 189733b
   first. Owed first: the design (the term's settings; a second run or a reweighting of the posterior).
5. **Absorber screen** on every planet over its full band, with C2H4, on the final spectra. CS2 is now in every
   fit; the change in S/O without it is owed for WASP-80b.
6. **Before the first final run:** the NAS pins are 51 and 16 commits old; the final code path runs once end to
   end (about 1 h). The spec builder is fixed and reviewed. The cold check on two full batches of the saved
   WASP-39b posterior passes its shift limit and fails its lost-rows limit (item 7).
   Detail: `records/retrieval_method_checks/pre_final_review/findings.txt`.
7. **Cold check: a second solve of the lost rows** (decided). A row counts as lost only after a second cold
    solve at a higher step cap; the 15 % limit stays. Owed: the code in vulcan-retrieval, a review, and one test
    batch on the saved WASP-39b posterior (NAS). With it: the outside review's benchmark of cold, higher-cap
    solves of posterior rows and rejected draws.
8. **Injection tests of S/O** (three truths on WASP-39b, then a hot G395H-only and a cool methane-rich case),
    after the in-house spectra pass. One NAS job of about 46 h each.
    They also fix the thresholds of the S/O classes, before any final run.
9. **The review's should-fix list:** orbit and limb-darkening errors, the S/H corner, UV and mass sensitivity, the
    report line for S/O without the Mie cloud; a pass bar that knows the two reductions share photons, with the
    audits' absolute, shape, band (SO2, CO2), science-grid and column, group and amplifier checks.
    Detail: `notes.md` "Outside reviews".
10. **Three pilots, then every planet.** WASP-39b, WASP-80b and WASP-15b go through the whole final path
    first (own spectra, rebuilt spec, NAS run, cold check, report). Then the other 12. Hard planets need a
    chained resume job.
11. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case.
12. **Old scratch:** one held folder in the JWST tool; the survey reports still to move.
13. **Code cleanup: the reduction driver.** The spec builder and the record scripts pass the configured linters: the
    builder with 10 `Any` and loosely typed public arguments, the records with the rules whose fix would change
    code switched off (1,247 findings with every rule on). The driver has 116 lint findings and waits until the queue ends, since it must not change while it runs. Proof
    owed with it: the tests, and a Stage 4 rerun on kept Stage 3 output with identical light curves. Then install
    the pre-commit hooks. The shell scripts in `records/` are left as they ran.
14. **Driver hardening from the review of the fix commits** (`notes.md` "Outside reviews"), after the
    queue ends: a fixed core count for the cosmic-ray step; no raw-file delete after a failed detector lookup; a
    `.done` marker that is checked against the revision; one queue at a time; a chain statistic that is not
    finite fails; a test of the edge join that can fail; a seed that also covers emcee's moves, so a fit repeats; the comments in
    `targets.toml` and `reduce.py` that name removed pages. For this run, each product is checked by hand first.
15. **Review findings with no owner yet** (`notes.md` "Outside reviews: findings of our own work that are still
    open"): the correlated-noise ratio in the driver; durable Stage 3 and fit provenance; the untested screen
    limits; TOI-1130b's exposure boundaries; the `p7thresh` 60 test. Also from `errors_found.md` items 14 and
    18: the read-noise variance scaling, the background-row asymmetry and the stcal 1.22.1 fix; `.downloaded`
    set before `.staged`; the missing check of the point-to-point scatter; the phase guard's time scales.
    Sort each into a fix or a note.
