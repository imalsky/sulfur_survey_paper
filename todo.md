# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in published work in `errors_found.md`,
our own bugs in `bugs_found.md`, methods tried, results and review findings in `notes.md`.

Item numbers are kept because other files cite them.

## Decisions for you

- **23. WASP-96b's cloud slope limit.** Its posterior piles up at the limit of 6; with a limit of 12, O/H moves by +0.29 and S/O by -0.25
  sigma, and no run prefers the wider prior. Rerun with 12, or keep 6 and state the shift? (`notes.md` "Pile-up at the cloud-slope
  limit of 6"; no other finished run piles up.)
- **30. Accept five new spectra that fail the pass bar** (item 24; each cause in `notes.md` "MIRI sky light under the trace"). WASP-39b, WASP-80b,
  HAT-P-12b and WASP-107b MIRI, and WASP-107b SOSS order 1. Recommended: accept all five. The spec builder refuses them until then.
- **26. A star-spot term.** Recommended: none in the main fits, and a second fit with one for HD 189733b and WASP-107b. Tests on
  HD 189733b, WASP-39b, HAT-P-12b and WASP-107b are running or waiting for the new spectra; refits are not approved (`notes.md` "Starspots and stellar UV").
- **27. Row-by-row noise on NIRCam.** Tested and safe; slope errors fall by 9 and 17 %. Recommended: add it only if the 11 NIRCam visits are
  rerun for another reason (`notes.md` "NIRCam row-by-row 1/f subtraction").

## Work

24. **New MIRI and SOSS spectra** (`bugs_found.md` "Reductions"). In place and checked: all five MIRI visits and the SOSS of WASP-39b and
    WASP-107b (old ones beside them as `*_rev1.csv`). Being fitted: SOSS of WASP-96b, WASP-166b, TOI-1130b and HAT-P-12b. Then rebuild the specs.
25. **Correct or rerun every retrieval** (approved; `notes.md` "What the corrected code and spectra do to the runs"). For the gas overlap,
    the NIRCam error and item 24: reweight each finished run, and fit again only one that fails the rule there. WASP-107b is a rerun.
    - The photolysis grid is settled: 0.1 nm to 360 nm, in every case file (vulcan-retrieval `notes.md` "Physics assumptions and
      limitations"). A correction of a run on the old grid is labelled so.
    - [decision] UV cross sections at each layer's temperature, or at room temperature as now? Shifts per planet: the same section. No rerun
      starts before the answer.
    - Then redraw the posteriors and the comparison figure.
13. **The full suite.** Finished: TOI-1130b, WASP-15b, WASP-96b, HAT-P-26b, WASP-166b, HD 189733b. Not finished when last recorded: the other
    nine (GJ 3470b, HAT-P-30b, NGTS-2b, HAT-P-1b, HD 209458b, WASP-39b, HAT-P-12b, WASP-80b, WASP-107b). No checkout changes while a planet runs or
    waits to resume. A result is copied only when finished, n_eff >= 3000 and the cold check (with its second solve of lost rows) done with no
    warning (the governor can exit 0 unfinished).
12. **The review's should-fix list** (`notes.md` "Outside reviews"), on each run as it finishes: the S/H corner, UV and mass sensitivity, the
    pile-up at the cloud slope limit, WASP-39b's mass, and S/O without the Mie cloud on HAT-P-12b, WASP-80b and WASP-107b.
3b. **Differences from published spectra with no shown cause.** Blocked on files that are not public: HAT-P-1b NRS2 (a 51 ppm step at 4.65 um),
    WASP-107b NRS2 (left out of the fit), WASP-39b SOSS order 2, and +24 and +55 ppm of WASP-96b G395H's offset. The same holds for the HD 209458b Eureka! error
    bars of Xue et al. 2024 (1.17 to 1.19 times ours). The WASP-39b MIRI drop past 10 um (not fitted) needs a second visit. Each is in `notes.md`.
28. **Clear the test files in `scratch/`, and the injection tests in `data/inhouse_reductions/*_inj/` (4.7 GB),** (approved) once all tests are done and nothing running reads them. Raw data, current
    reductions and published spectra stay.
29. **Time K2-18b for the vulcan3 paper** when no survey job runs on the workstation. Kept here because it waits for items 24 and 25.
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
