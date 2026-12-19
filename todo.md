# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

1. **Three NIRCam visits fail only the slope check; all trace mostly to limb darkening.** GJ 3470b F322W2 (8.0
   scaled errors against Beatty et al.): their Kurucz coefficients explain -42 of +67 ppm/um; +24 +- 8 is not
   explained (not the baseline form). GJ 3470b F444W (4.3): their coefficients alone remove -47 of +87 and pass
   (2.0); the rest is not significant. WASP-107b F322W2 (4.5 against Welbanks et al.): their ExoCTK ATLAS
   coefficients and their quadratic trend each explain about -30 of +54; their recipe passes on our light curves.
   Our data choose neither limb darkening on WASP-107b and prefer ours on GJ 3470b. MPS-ATLAS against the published
   grid is now the cause or co-cause on six visits (also WASP-166b, HAT-P-30b NRS2, WASP-80b F444W). Accept all
   three on the traced cause, keeping MPS-ATLAS for every planet (recommended), or leave them out? (`notes.md`
   "WASP-107b F322W2 slope trace", "GJ 3470b F322W2 slope trace", "GJ 3470b F444W slope trace")

2. **HD 209458b MIRI (a partial transit) holds a mid-transit time about 100 s early**: the catalogue ephemeris is
   stale (our two full NIRCam transits sit +94 s after it); every MIRI depth moves by +326 ppm (`bugs_found.md`).
   Which mid-transit should a partial transit hold: one propagated from our own full-transit fits of the same
   planet (recommended: measured, +94 s here), or a published current ephemeris? Its refit waits on this.

3. **HD 209458b F444W fails only the error-ratio check: our errors are 0.66 of Xue et al.'s (limit 0.7).** The
   other three checks pass widely (median 0.13, no bin beyond 2 sigma, slope 0.29). Our errors fit our scatter,
   which a second Eureka! reduction of the visit matches. Their stated free limb darkening, run on all 25 channels,
   brings the ratio to 0.75 (passes); a factor of about 1.34 stays unexplained, pointing to their fit (no light
   curves in their record). Accept on the traced cause (recommended), or leave the visit out? (`notes.md`
   "HD 209458b F444W error-ratio trace")

4. **HAT-P-1b NRS2 fails only the slope check (4.3 scaled errors) against Ashtari et al.'s Eureka! spectrum; NRS1
   passes.** No stated choice of theirs moves it (limb darkening, joint orbit, bins). Our NRS2 passes against their
   other two reductions of the same visit (FIREFLy 0.55, Tswift 0.54), and their Eureka! NRS2 tilts against those
   two (2.8-3.3), so the tilt sits in their Eureka! reduction, whose Stage 1-4 files are not public. Accept on
   agreement with their other reductions, as HD 189733b F444W with Fu et al. (recommended), or leave NRS2 out?
   (`notes.md` "HAT-P-1b NRS2 slope trace")

5. **WASP-107b SOSS, refitted without its bad integration, fails on limb darkening only.** Against Krishnamurthy
   et al.: order 1 median 0.52 (limit 0.5) and slope 6.4 scaled errors; order 2 median 0.52, slope 2.9. With their
   free limb darkening both orders pass (0.42 and 0.44; slopes 1.7 and 0.0); their orbit and detrending move it
   under 1 scaled error. The same cause as decision 1 and WASP-166b. Accept on it, keeping MPS-ATLAS fixed
   (recommended), or leave the visit out? (`notes.md` "SOSS pass-bar trace: WASP-107b")

6. **WASP-107b MIRI fails narrowly against Dyrek et al.'s Eureka! column**: median 0.52 (limit 0.5) and 2 of 34
   bins beyond 2 sigma; slope 0.54 and ratio 0.81 pass. Traced in part to the paper's own Stage 1 choices (its
   custom linearity file, made from this visit's ramps, and its cosmic-ray step), which no other visit can share;
   with all of them a +37 ppm/um tilt stays unexplained. The paper's own CASCADe and TEATRO reductions fail this
   bar against its Eureka! column too (0.60, 0.63). Accept on that traced cause (recommended), or leave the visit
   out? (`notes.md` "MIRI pass-bar traces: WASP-107b")

7. **WASP-107b G395H fails only the slope check on both detectors against Sing et al.'s FIREFLy table** (NRS1 3.65,
   NRS2 4.48 scaled errors, opposite signs). NRS1 traces to their stated Stagger limb darkening (+9 ppm/um with
   their recipe, passes). NRS2 is not explained: their recipe leaves +77 to +90 ppm/um; an additive flux difference
   at the red end or their group-level destriping are candidates that need Stages 1-3. Accept NRS1 on its traced
   cause and leave NRS2 out until TEATRO's spectrum or the authors settle it (recommended), accept both, or leave
   the visit out? (`notes.md` "WASP-107b G395H slope trace")

## Small decisions taken, for review

1. HD 209458b MIRI is fitted with a linear baseline, no exponential ramp: the compared branch of Chubb et al. fits
   a linear baseline only, and a free slow ramp trades with the slope on this partial transit (notes "MIRI:
   HD 209458b ramp").
2. HD 209458b MIRI takes the 10,000-integration cut of the compared spectrum, not 2,000: the paper's text labels
   its branches the other way round (errors_found.md item 29; notes "MIRI pass-bar traces: HD 209458b").
3. Download check: a raw file whose size differs from MAST's listing by at most one FITS block is kept when it is
   structurally whole (uncal files carry no checksums, so the earlier checksum test refused every one) (c02a19f).
4. The limb-darkening integration is repaired for every mode: each band whole, rows held over their intervals
   (91a095b).
5. The four register rows left open for NIRSpec PRISM are marked not used: PRISM is not in the survey.
6. WASP-80b F444W is accepted against Triantafillides et al.'s fiducial Pegasus spectrum (slope 1.9 scaled
   errors), as HD 189733b F444W was against Fu et al.: the failed slope against their Eureka! table is their shifted
   limb darkening and spot model (notes "WASP-80b F444W slope trace").
7. HAT-P-12b MIRI is accepted on the start-of-visit settling after its refit fails three checks against CASCADe 
   (median 0.55, 2 of 25 bins beyond 2 sigma, slope 3.4); rows in `accepted_comparisons.csv` (9601f16).
8. WASP-80b MIRI runs 12000 steps: one channel's depth chain stayed just under the 20-autocorrelation-time floor
   at 9000.
9. Any integration whose error collapses to near zero (under 0.5 of its channel's median) is removed for every
   visit, and more than 3 stop the visit (5105675, 8834282). Only WASP-107b SOSS integration 443 is affected: a
   whole-frame jump that biased bins by up to 4100 ppm (notes "SOSS pass-bar trace: WASP-107b").
10. WASP-80b F322W2 is accepted on its traced cause, as WASP-80b F444W was: the slope against the paper's Eureka!
    table (7.3 scaled errors) is their shifted limb darkening (with it, 1.1), and against their fiducial Pegasus
    spectrum it passes (2.6) (notes "WASP-80b F322W2 slope trace").


## Work

2. **Decided by the maintainer, to apply:** HAT-P-12b SOSS order 1 accepted on its assigned slope
   (`accepted_comparisons.csv`; its row gets the new commit after the rerun); HD 209458b NIRCam is compared with
   Xue et al.'s spectrum re-placed on our columns, and the comparison with the file as published is reported beside
   it when the visit runs.
3. **G395H and G395M.** Nine of ten visits accepted at revision 4 (two on assigned slopes,
   `data/inhouse_reductions/accepted_comparisons.csv`). Left: every visit reruns Stages 4-5 once for the
   per-visit ramp rule (no G395 visit takes a ramp) and the 6000-step chain (WASP-94Ab's refusal included), then
   the two accepted rows get the new commit (delete the `.done` markers first: the queue skips a target that has
   one); HAT-P-1b (new) runs once.
3b. **WASP-96b G395H light curves 0.8 % deep against both published reductions** (`notes.md` "WASP-96b G395H
   offsets"): rerun Stage 1-2 from raw data with the paper's settings one at a time (jump threshold 10, weighted-
   mean group background), when disk allows.
4. **WASP-107b and GJ 3470b (sulfur rule).** Visits proved (`records/planet_selection/visit_plan/visits.csv`);
   GJ 3470 takes GJ 15A as UV proxy. Screens done (WASP-107b breaks the spot rule; GJ 3470b mass, Teq,
   host); start values in
   `reduction_params.csv`. Left: reductions, specs (GJ 3470b needs a mass row).
5. **NIRCam (11 visits), MIRI (5), SOSS (6).** NIRCam and MIRI are in the driver; SOSS is being wired in. Left per
   mode: known-answer visit through the driver (NIRCam F322W2 and MIRI
   passed on WASP-39b), raw-ramp injection test, one outside review,
   its settings table (NIRCam written); MIRI's clipping arm; a SOSS trace check
   (`notes.md` "Current state"); for each MIRI planet, one retrieval with the cut at 9 um to show the result holds.
6. **Build HAT-P-1b and WASP-80b:** system numbers, UV file, specs, starspot estimate.
7. **Starspot sensitivity test for every planet:** each final fit with and without a spot term, HD 189733b
   first. Owed first: the design (the term's settings; a second run or a reweighting of the posterior).
8. **Absorber screen** on every planet over its full band, with C2H4, on the final spectra; the change in S/O
   without CS2 for WASP-80b.
9. **Before the first final run:** update the NAS pins; run the final code path once end to end (about 1 h).
   Detail: `records/retrieval_method_checks/pre_final_review/findings.txt`.
10. **Cold check, second solve of lost rows** (decided, built): one GPU batch of the 601 rows lost on WASP-39b
   (vulcan-retrieval `scratch/cold_check/second_cap.pbs`, about 2 h) before any rule changes.
11. **Injection tests of S/O** (three truths on WASP-39b, a hot G395H-only and a cool methane-rich case), after
   the in-house spectra pass; one NAS job of about 46 h each. They fix the S/O class thresholds first.
12. **The review's should-fix list** (`notes.md` "Outside reviews"): orbit and limb-darkening errors, the S/H
    corner, UV and mass sensitivity, S/O without the Mie cloud, the audits' extra pass-bar checks.
13. **Three pilots, then every planet.** WASP-39b, WASP-80b and WASP-15b through the whole final path first
    (own spectra, rebuilt spec, NAS run, cold check, report), then the rest; hard planets need a chained job.
14. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case.
15. **Old scratch:** one held folder in the JWST tool; the survey reports still to move.
16. **Code cleanup of the reduction driver** (lint findings), in one pass of its own, proved by the tests and a
    Stage 4 rerun with identical light curves; then install the pre-commit hooks.
17. **Driver hardening** (`notes.md` "Outside reviews"): core-count test of the cosmic-ray step on MIRI LRS, no raw delete
    after a failed lookup, `.done` checked against the revision, one queue at a time, seeded emcee moves, an end-to-
    end limb-darkening test with the model's origin saved. Until then each product is checked by hand.
18. **Review findings for the next Stage 1-3 change** (`notes.md` "Outside reviews: findings of our own work that
    are still open"): `p7thresh` 60 against smaller values, the stcal 1.22.1 jump fix, the one-row background
    asymmetry (`errors_found.md` item 14); with item 17, durable provenance.
19. **Injection into the raw ramps:** done for G395M and G395H (`notes.md` "Injection into the raw ramps");
    owed for each new mode (item 3).
20. **Sampled planet mass** (decided, coded): rebuild the specs of WASP-39b, HD 209458b, HD 189733b, HAT-P-30b
    and WASP-166b, which still fix it, when their spectra are accepted; paired fits that show the cost.
21. **Low priority, for later:** look at the limb-asymmetry cut again (published one-column biases do not
    follow the limb temperature difference); rerun the planet search with the temperature floor near 400 K.
22. **Visit-audit driver edits, what is left:** Stage 4-5 reruns of the changed visits (reviewed), running: the
    published masks (WASP-39b, WASP-107b, WASP-96b SOSS) and the limb-darkening repair (comparison grids of
    TOI-1130b, WASP-107b G395H and MIRI, WASP-127b, WASP-39b SOSS), each checking its masked columns; WASP-166b SOSS
    from raw data (first SUBSTRIP96 run), running. The TOI-1130b SOSS step stays at integration 217:
    the paper's MJD read as BMJD_TDB, as JWST light-curve times are; the white-light statistic there (3.1, peak
    at 237) is below the screen's 7 and cannot place it.
