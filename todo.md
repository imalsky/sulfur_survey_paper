# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in published work in `errors_found.md`,
our own bugs in `bugs_found.md`, methods tried, results and review findings in `notes.md`.

## Decisions for you

None open.

## Small decisions taken, for review

None open. Every small decision taken while unattended has been reviewed and confirmed, and each is recorded in
`methods.md`, `extensive_methods.md` or `notes.md`; git history holds the list.

## Work

3b. **WASP-96b G395H light curves 0.8 % deep against both published reductions** (`notes.md` "WASP-96b G395H
   offsets"): a default archive reduction agrees with ours within 20 ppm, so the paper's curves are the outlier;
   their PCA step is ruled out (-8 and -1 ppm). Most of the gap is now shown: exoTEDRF 2.3.0's Stage 3 clip
   (`errors_found.md` item 34). The paper's Eureka! points equal ours minus a flat shift, most
   likely made in plotting. Left: +24/+55 ppm at the reset artifact (localised to the jump step, release not settled). The other visits: `notes.md`, each trace entry.
   The maintainer decided it must be explained, not accepted: trace the gap to a demonstrated cause. With it,
   compare every in-house visit with its published spectrum (offset, slope, scatter) and explain each significant
   difference, ranked by its effect on C/O, S/O and metallicity. No author is contacted.
12. **The review's should-fix list** (`notes.md` "Outside reviews"). Settled on the finished runs: the S/H corner, UV and
    mass sensitivity (`notes.md` "Starspots and stellar UV", "Clouds, mass and extreme sulfur in the finished runs"),
    orbit, limb darkening and the pass-bar checks. Open: all of these on the runs not finished, WASP-39b's mass, and S/O
    without the Mie cloud on HAT-P-12b, WASP-80b and WASP-107b.
13. **The full suite:** one planet at a time, each its own job on one GPU (16 h governor + 8 h, resumed until
    finished), read before the next starts, HD 189733b first as the end-to-end test of the final path; a code fix
    after it lands before the next planet, and no checkout changes while a planet runs or waits to resume. A result is copied only when
    finished, n_eff >= 3000 and the cold check (with its second solve of lost rows) done with no warning (the
    governor can exit 0 unfinished). Hard planets need a chained job. Read the sampled mass's cost from the runs.
23. **Cloud slope prior (0-6) cuts off WASP-96b's posterior:** decide on a rerun with the slope up to 12. No other finished run piles up at 6
    (`notes.md` "Clouds, mass and extreme sulfur in the finished runs"). When WASP-39b, WASP-107b, HAT-P-12b and the
    others finish, run the same reweighting check; rerun only those that pile up at 6.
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
