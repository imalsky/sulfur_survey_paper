# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

1. S/O class thresholds: `methods.md` fixes them from injection runs before any final run, but no GPU job over an
   hour runs before the full suite. Recommended: freeze the class rule now, run the injection specs in a second
   wave after the 15 (15 + 9 runs exceed the 16 GPUs a user may hold), and read no real-data class before the
   thresholds are set. Not ready: the WASP-39b S/O 1 truth is rejected by the run's own evaluator (step cap),
   six truths are unchecked (`notes.md` "Pre-final review of the whole survey"). Or: thresholds from the forward
   screen alone.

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
11. WASP-107b's Mie cloud is MgSiO3, the survey default: Dyrek et al. 2024 (saved, `records/planet_papers/pdf/`)
    prefer every silicate cloud they tried, MgSiO3 alone over a parametrised cloud at 6.6 sigma (their SI Table 3).
12. GJ 3470b's mass prior is Fukui et al. 2013 (0.0444 +- 0.0041 MJ), the most precise Archive row, by the rule.
13. WASP-39b SOSS takes its own white-light mid-transit for the baseline window: the catalogue epoch is 21.2 min late
    there.
14. HD 189733b F322W2 is accepted as F444W was: it fails median and slope against Zhang et al. 2025, 21 ppm/um is
    their stated choices and the rest a +40 ppm step at 3.05 um in Zhang's spectrum only; ours minus Fu et al. 2024
    passes (notes.md "HD 189733b F322W2 slope trace").
15. WASP-80b SOSS 5924/3 stays out: its team published only the morning and evening limb spectra (Fu et al. 2025),
    not the transit spectrum the survey would fit, and it covers no sulfur band.
16. NIRCam keeps no common-mode term: on GJ 3470b F322W2 it moves no depth (at most 3.9 ppm, 0.07 of an error) and
    only shrinks the errors to 0.76-0.85, so our errors stay conservative; no rerun (notes "Outside reviews:
    reductions").
17. A kept bin may be partly masked, as in the published reductions: up to 91 % of a WASP-107b SOSS bin near 1.10 um
    and 80 % of a WASP-39b bin near 2.54 um; its depth samples part of the bin (`extensive_methods.md` "Limitations
    to state in the paper").

## Work

3b. **WASP-96b G395H light curves 0.8 % deep against both published reductions** (`notes.md` "WASP-96b G395H
   offsets"): rerun Stage 1-2 from raw data with the paper's settings one at a time (jump threshold 10,
   weighted-mean group background), when disk allows.
5. **NIRCam (11 visits), MIRI (5), SOSS (6).** All reduced and passed or accepted on a traced cause; raw-ramp injection
   done for each mode; the outside review of the three modes is done (`notes.md` "Outside reviews: reductions"). Left:
   a SOSS trace check; for each MIRI planet, one retrieval with the cut at 9 um to show the result
   holds.
6. **HAT-P-1b and WASP-80b:** a starspot estimate for each is left (their specs are built).
7. **Starspot sensitivity test for every planet:** each final fit with and without a spot term, HD 189733b
   first. Owed first: the design (the term's settings; a second run or a reweighting of the posterior).
8. **Gates on shared settings, running on daw CPU:** the absorber screen with C2H4 on all 15, the RT ladders on
   HAT-P-1b, WASP-80b, WASP-107b and GJ 3470b, the full test tier at the current pins. Then the change in S/O
   without CS2 for WASP-80b (after the suite).
9. **Before the first final run (blocks the suite):** freeze the three checkouts from the NAS pull to the last
   resume; run the final code path once end to end on one GH200 at that commit, under an hour (a MIRI spec with a
   small n_live, n_eff and step cap, so the second build, second solve and certificate run). NAS commands go to you.
10. **Cold check, second solve of lost rows** (decided, built): runs inside the full suite, not as its own job
   (no GPU job over about an hour before the suite, the maintainer's rule).
11. **Injection tests of S/O:** no separate GPU campaign (the maintainer's rule). The forward screen and the nine
   truth specs (WASP-39b, WASP-15b, WASP-80b at S/O 0.02, 1, 50 x solar) are prepared on daw; see the decision above.
12. **The review's should-fix list** (`notes.md` "Outside reviews"): orbit and limb-darkening errors, the S/H
    corner, UV and mass sensitivity, S/O without the Mie cloud, the audits' extra pass-bar checks.
13. **The full suite:** two jobs, 8 and 7 nodes, one spec a node (46 h + 8 h); move the old `wasp39b_all` and
    `hd189733b_all` NAS folders aside first. A result is copied only when finished, n_eff >= 3000 and the cold
    check done with no warning (the governor can exit 0 unfinished). Hard planets need a chained job.
14. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case.
15. **Old scratch:** one held folder in the JWST tool; the survey reports still to move.
16. **Code cleanup of the reduction driver:** format, comments and docstrings are done (syntax trees equal). Left,
    in one pass proved by the tests and a Stage 4 rerun with identical light curves: the 88 Ruff findings whose fix
    changes code, `reduce.py` at 967 lines (limit 800), mypy's missing-import settings; then install the hooks.
17. **Driver hardening** (`notes.md` "Outside reviews"): no raw
    delete after a failed lookup, `.done` checked against the revision, one queue at a time, the source of the Stage
    5 repeat difference, an end-to-end limb-darkening test with the model's origin saved; the guard gaps in
    `bugs_found.md`. Until then each product is checked by hand.
18. **Review findings for the next Stage 1-3 change** (`notes.md` "Outside reviews: findings of our own work that
    are still open"): `p7thresh` 60 against smaller values, the stcal 1.22.1 jump fix, the one-row background
    asymmetry (`errors_found.md` item 14); with item 17, durable provenance.
20. **Sampled planet mass** (decided, coded, in every rebuilt spec): its cost is read from the suite's runs; no
    separate paired fits.
21. **Low priority, for later:** look at the limb-asymmetry cut again (published one-column biases do not
    follow the limb temperature difference); rerun the planet search with the temperature floor near 400 K.
