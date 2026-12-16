# todo

Open work for the sulfur survey, in order. Rules are in `docs/methods.md`, errors in `docs/errors_found.md`, methods tried
in `notes.md`, results in `records/reduction_checks/results.md`.

## Decisions for you

None open.

## Work

1. **G395H and G395M reruns.** The driver is at the baseline and the outside review's fixes are in
   (`RECIPE_USED.md`). WASP-15b from raw data passes the bar (0.28 sigma on both detectors). Next: the queue on
   the 8 visits; targets for NGTS-2b and WASP-94Ab (HAT-P-1b has no published table to compare with); the ramp
   rule and the crossing masks in the white-light fit; the WASP-166b and HAT-P-12b outlier bins; the figure of
   ours against published.
2. **NIRCam (7 visits), PRISM (3), MIRI (4), SOSS (6).** For each mode: reproduce its baseline record, close its
   choices, pass a known-answer visit and an injection test. MIRI enters a fit from 5 to 10 um only. The SOSS
   visits use exoTEDRF for Stages 1-3 (decided), with our light-curve fits.
3. **Build HAT-P-1b and WASP-80b:** system numbers, UV file, specs, starspot estimate.
4. **Starspot sensitivity test for every planet:** each final fit with and without a spot term, HD 189733b
   first. Owed first: the design (the term's settings; a second run or a reweighting of the posterior).
5. **Absorber screen** on every planet over its full band, with C2H4, on the final spectra. CS2 is now in every
   fit; the change in S/O without it is owed for WASP-80b.
6. **Before the first final run:** the NAS pins are 51 and 16 commits old; the final code path runs once end to
   end (about 1 h); the new cold check on a full batch is running on the saved WASP-39b posterior (NAS job
   141996, two draws). The spec builder is fixed and reviewed.
   Detail: `records/retrieval_method_checks/pre_final_review/findings.txt`.
7. **Cold check: a second solve of the lost rows** (decided). A row counts as lost only after a second cold
    solve at a higher step cap; the 15 % limit stays. Owed: the code in vulcan-retrieval, a review, and one test
    batch on the saved WASP-39b posterior (NAS). With it: the outside review's benchmark of cold, higher-cap
    solves of posterior rows and rejected draws.
8. **Injection tests of S/O** (three truths on WASP-39b, then a hot G395H-only and a cool methane-rich case),
    after the in-house spectra pass. One NAS job of about 46 h each.
    They also fix the thresholds of the S/O classes, before any final run.
9. **The review's should-fix list:** orbit and limb-darkening errors, a pass bar that knows the two reductions
    share photons, the S/H corner, UV and mass sensitivity, repeats at 3000 samples; and the report line for S/O
    without the Mie cloud.
    Detail: `records/reduction_recipe_notes/reviews/methods_pass_review.md`.
10. **Three pilots, then every planet.** WASP-39b, WASP-80b and WASP-15b go through the whole final path
    first (own spectra, rebuilt spec, NAS run, cold check, report). Then the other 12. Hard planets need a
    chained resume job.
11. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case.
12. **Old scratch:** one held folder in the JWST tool; the survey reports still to move.
