# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in `errors_found.md`, methods tried,
results and review findings in `notes.md`.

## Decisions for you

None open.

## Small decisions taken, for review

None open. Every small decision taken while unattended has been reviewed and confirmed, and each is recorded in
`methods.md`, `extensive_methods.md` or `notes.md`; git history holds the list.

## Work

3b. **WASP-96b G395H light curves 0.8 % deep against both published reductions** (`notes.md` "WASP-96b G395H
   offsets"): a default archive reduction agrees with ours within 20 ppm, so the paper's curves are the outlier;
   their PCA step is ruled out (-8 and -1 ppm). Cause unknown; only the authors' Stage 1-3 products could settle it.
   The maintainer decided it must be explained, not accepted: trace the gap to a demonstrated cause. With it,
   compare every in-house visit with its published spectrum (offset, slope, scatter) and explain each significant
   difference, ranked by its effect on C/O, S/O and metallicity. No author is contacted.
5. **NIRCam (11 visits), MIRI (5), SOSS (6).** All reduced and passed or accepted on a traced cause; raw-ramp injection
   done for each mode; the outside review of the three modes is done (`notes.md` "Outside reviews: reductions"). Left:
   a SOSS trace check; for each MIRI planet, one retrieval with the cut at 9 um to show the result
   holds.
8. **After the suite:** the change in S/O without CS2 for WASP-80b (the pre-launch gates all pass: notes
   "Pre-final review of the whole survey").
12. **The review's should-fix list** (`notes.md` "Outside reviews"): orbit and limb-darkening errors, the S/H
    corner, UV and mass sensitivity, S/O without the Mie cloud, the audits' extra pass-bar checks.
13. **The full suite:** one planet at a time, each its own job on one GPU (46 h + 8 h), read before the next
    starts, HD 189733b first as the end-to-end test of the final path; a code fix after it lands before the next
    planet, and no checkout changes while a planet runs or waits to resume. A result is copied only when
    finished, n_eff >= 3000 and the cold check (with its second solve of lost rows) done with no warning (the
    governor can exit 0 unfinished). Hard planets need a chained job. Read the sampled mass's cost from the runs.
14. **Docs:** move the survey sections out of the retrieval notes; retire the old WASP-39b case. After the suite (the
    maintainer's choice): trim this notes.md (about 3900 lines) and the retrieval notes (about 2200) under 2000.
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
21. **Low priority, for later:** look at the limb-asymmetry cut again (published one-column biases do not
    follow the limb temperature difference); rerun the planet search with the temperature floor near 400 K.
22. **Later, not to be built yet: average over radius and cloud after each chemistry solve.** The likelihood would
    integrate the radius and the two power-law cloud numbers on a grid of spectra per solved column, so the sampler
    has 9 dimensions in place of 12.
    - Expected gain: about 1.5x in GPU time [E]. On a stand-in likelihood fitted to the WASP-15b spectra (no rejected
      draws in it) the batches fall from 44-45 to 26, with means within 0.03 sigma and log Z within about 0.01 [M].
    - Fits the 10 planets with the power-law cloud alone. The 5 with a Mie cloud (HAT-P-12b, HD 209458b, WASP-107b,
      WASP-39b, WASP-80b) have two more cloud numbers to integrate and stay on the current method at first.
    - Tried before: not this. The nearest is the integral over the offsets and noise factors, in use (retrieval notes
      "Sampler": 158k to 121k calls on a stand-in).
    - Needs: the radius and cloud posteriors drawn back after the run, the end-of-run checks and report changed to
      match, and one WASP-15b run (about 10 h on one GPU [E], the maintainer's go-ahead first) compared with the
      finished one.
