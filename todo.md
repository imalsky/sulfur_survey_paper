# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

1. **SOSS: one first pass per visit, or two?** No source gives the published first-pass settings. One first
   pass is in use (my recommendation): on HAT-P-12b it moves no depth by more than 0.13 sigma. A second one
   comes closer to the published first-pass files and costs 50 minutes and 21 GB a visit
   (`notes.md` "SOSS, both passes from raw data").
2. **MIRI: keep the first group of each ramp?** In use: kept, as in the published WASP-39b reduction (my
   recommendation, and an outside review's at medium confidence). Two papers on sample visits drop it.
   Dropping it moved depths by 42 ppm in the mean and up to 1 sigma in a bin (`notes.md` "MIRI pilot").
3. **NIRSpec: spatial profile from the first file of a visit (in use), or from all files?** In use: the
   first file (`nfiles 1`, from the BOWIE-ALIGN control files). On WASP-166b it moves our depths by 0 to 4 ppm.
   On the archive's Stage 1 of the same visit it adds 32 ppm at 4.0-4.6 um, and the cause is not known. The
   paper on that visit and 66 of 73 public control files use all files. All files (my recommendation, unless
   the WASP-15b pair now running shows nothing) means the 10 G395 visits are reduced again from raw data,
   about 2 days of queue time (`notes.md` "WASP-166b red excess: four arms").
4. **Planet mass: fixed (in use), or sampled?** The test an outside reviewer asked for is run. On WASP-39b
   (mass error 10.7 %) a 1 sigma mass error moves the CO2 band by 3 to 4 times its error, and S/O by roughly
   half its error bar; on HD 189733b (3.4 %) it does almost nothing. The chemistry's gravity also moves SO2,
   which the existing switch (radiative transfer only) cannot follow. An outside review recommends sampling
   the mass everywhere, with the published error as prior, for all 13 planets (medium confidence); I agree.
   It is one more parameter a fit and a code change in the retrieval (`notes.md` "Mass sensitivity test").

Decided, and written into `methods.md`: 13 planets (WASP-94Ab and Kepler-12b out); NIRSpec PRISM is not used;
limb darkening is interpolated to each host; the 700 K floor stays, with its limit stated; MIRI stays 5-10 um;
Kzz stays constant, as a limitation; no H-; no hierarchical model for now; the
limb-asymmetry limit is 300 K; the stellar UV rule stays as it is. The retrieval files of the removed
planets are deleted.

## Work

1. **G395H and G395M.** All 10 visits pass at Stage 1-3 revision 4 (WASP-94Ab only as a known-answer check).
   Left: limb darkening from MPS-ATLAS, interpolated and fixed, in the driver, with refits; check
   the WASP-166b and HAT-P-12b outlier bins; the ramp rule and the crossing masks in the white-light fit; the
   injection and seed-repeat tests at this recipe; a target for HAT-P-1b (it has no published table to compare
   with); the figure of ours against published.
2. **NIRCam (7 visits), MIRI (4), SOSS (5).** For each mode: reproduce its baseline record, close its
   choices, pass a known-answer visit and an injection test. MIRI enters a fit from 5 to 10 um only. The SOSS
   visits use exoTEDRF for Stages 1-3 (decided), with our light-curve fits.
   The choices for these modes are decided (`methods.md` "Data"). A draft recipe per mode is written and
   reviewed; the driver changes wait for the queue. Owed before the visits they touch:
   - the ramp rule in the driver (it is in `methods.md` and not coded; MIRI is 377 ppm high without it), and
     how the ramp is fitted per channel: left free in every channel, least squares does not pin it down
     (`notes.md` "PRISM baseline form"). It needs a rule and an outside review;
   - limb darkening from MPS-ATLAS set 1, interpolated to each host by ExoTiC-LD (`trilinear`), in the driver:
     a coefficient file per visit for Eureka!, a guard that refuses a bin with no grid row inside it, a review,
     and a refit of Stages 4-5 of every finished visit (`notes.md` "Limb-darkening grid");
   - MIRI: the WASP-39b pilot matches its baseline record (`notes.md` "MIRI pilot"). Owed: one arm with
     clipping and the first group dropped (it needs the raw data again); the bad-row rule in the driver,
     with its neighbour rows tested apart; the guard on files under 100 integrations; the templates;
   - the rule for a spot-crossing window where a paper gives none (WASP-80b MIRI);
   - SOSS: the baseline record is reproduced with both passes from raw data (`notes.md` "SOSS, both passes
     from raw data"); one first pass per visit is the rule. Owed: the SOSS path in the driver; a
     trace-width series and trace check per visit, since exoTEDRF Stages 1-3 give the width screen nothing
     to read;
   - an explicit review before accepting HD 189733b F322W2 and WASP-80b F444W;
   - NIRCam: the F322W2 pilot is done and its four choices are decided (`notes.md` "NIRCam pilot"). Owed: the
     F444W pilot, then the templates in the driver.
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
    first (own spectra, rebuilt spec, NAS run, cold check, report). Then the other 10. Hard planets need a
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
    limits; TOI-1130b's exposure boundaries; the `p7thresh` 60 test. Also from `errors_found.md` item 14 and
    `notes.md` "Defects found in our own work": the read-noise variance scaling, the background-row asymmetry
    and the stcal 1.22.1 fix; `.downloaded` set before `.staged`; the missing check of the point-to-point
    scatter; the phase guard's time scales. Sort each into a fix or a note.
16. **Bin width at the detector's own resolution** (`notes.md` "Outside reviews: survey design"): no offset at
    twice finer bins (`notes.md` "Bin width"); owed after the queue, one visit refitted at the detector's own
    resolution and binned down.
17. **`nfiles 1` in the NIRSpec driver:** on WASP-166b (G395M) it moves production depths by 0 to 4 ppm, but
    by 32 ppm at 4.0-4.6 um on the archive's Stage 1 (`notes.md` "WASP-166b red excess: four arms"). The
    same pair on WASP-15b (G395H) is running. The setting is a decision above.
18. **A slope trigger in the pass bar** (an outside review): a slope of ours minus published over 3 sigma, with
    the error scaled by the scatter, starts an investigation and does not fail the visit. After the queue.
19. **Injection into the raw ramps** (an outside review): a flat +200 ppm and a sloped spectrum with two
    features added to WASP-166b and WASP-15b, recovered within 10 ppm and 5 ppm/um. The tool passes its
    Stage 1 proof; a first full run is going.
