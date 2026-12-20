# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

None open.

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

11. WASP-107b's Mie cloud is MgSiO3, the survey default: its paper (Dyrek et al. 2024) reports silicate clouds, and
    the material was not checked against it (the paper is not saved here).
12. GJ 3470b's mass prior is Fukui et al. 2013 (0.0444 +- 0.0041 MJ), the most precise Archive row, by the rule.
13. WASP-39b SOSS takes its own white-light mid-transit for the baseline window: the catalogue epoch is 21.2 min late
    there.
14. HD 189733b F322W2 is accepted as F444W was: it fails median and slope against Zhang et al. 2025, 21 ppm/um is
    their stated choices and the rest a +40 ppm step at 3.05 um in Zhang's spectrum only; ours minus Fu et al. 2024
    passes (notes.md "HD 189733b F322W2 slope trace").

## Work

2. **Decided by the maintainer, to apply:** HAT-P-12b SOSS order 1 accepted on its assigned slope
   (`accepted_comparisons.csv`, row on the refit `d95db28`); HD 209458b NIRCam is compared with
   Xue et al.'s spectrum re-placed on our columns, and the comparison with the file as published is reported beside
   it when the visit runs.
3b. **WASP-96b G395H light curves 0.8 % deep against both published reductions** (`notes.md` "WASP-96b G395H
   offsets"): rerun Stage 1-2 from raw data with the paper's settings one at a time (jump threshold 10, weighted-
   mean group background), when disk allows.
4. **Rebuild every spec in vulcan-retrieval** (`build_survey.py`, all 15 cases, then the methods.md
   wavelength column from the built bins): the cases now read our own SOSS and MIRI spectra, WASP-107b and
   GJ 3470b have cases, GJ 3470b has its mass row. Waits for the four refits running (HD 189733b F322W2,
   WASP-96b and WASP-39b SOSS, TOI-1130b SOSS; WASP-80b MIRI is done). Closes items 6 and 20 with it.
5. **NIRCam (11 visits), MIRI (5), SOSS (6).** All reduced and passed or accepted on a traced cause, except
   HD 189733b F322W2 (refit at 26000 steps running); raw-ramp injection done for each mode. Left: one outside
   review per mode (running), MIRI's clipping arm, a SOSS trace check (`notes.md` "Current state"); for each
   MIRI planet, one retrieval with the cut at 9 um to show the result holds.
6. **HAT-P-1b and WASP-80b:** specs come with item 4; a starspot estimate for each is left.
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
17. **Driver hardening** (`notes.md` "Outside reviews"): core-count test of the cosmic-ray step on MIRI LRS, no raw
    delete after a failed lookup, `.done` checked against the revision, one queue at a time, the source of the Stage
    5 repeat difference, an end-to- end limb-darkening test with the model's origin saved; the guard gaps in
    `bugs_found.md`. Until then each product is checked by hand.
18. **Review findings for the next Stage 1-3 change** (`notes.md` "Outside reviews: findings of our own work that
    are still open"): `p7thresh` 60 against smaller values, the stcal 1.22.1 jump fix, the one-row background
    asymmetry (`errors_found.md` item 14); with item 17, durable provenance.
20. **Sampled planet mass** (decided, coded): rebuild the specs of WASP-39b, HD 209458b, HD 189733b, HAT-P-30b
    and WASP-166b, which still fix it, when their spectra are accepted; paired fits that show the cost.
21. **Low priority, for later:** look at the limb-asymmetry cut again (published one-column biases do not
    follow the limb temperature difference); rerun the planet search with the temperature floor near 400 K.
22. **Visit-audit driver edits, what is left:** the Stage 4-5 reruns are done (each passes or is accepted);
    left, a check that each masked visit's product lacks exactly its masked columns (a data audit is running).
23. **NIRCam common-mode arm** (`notes.md` "Outside reviews: reductions"): one Stage 5 refit of GJ 3470b F322W2
    with Eureka!'s `common_mode` term; if the spectrum moves by a real fraction of its errors, every NIRCam visit.
