# todo

Open work for the sulfur survey, in order. Rules are in `methods.md`, errors in published work in `errors_found.md`,
our own bugs in `bugs_found.md`, methods tried, results and review findings in `notes.md`.

Item numbers are kept because other files cite them.

## Decisions for you

- **30. HAT-P-12b MIRI's published CASCADe bins sit on the wrong wavelength map** (`bugs_found.md`). Yours to decide: putting them on the right one. The spectrum itself is accepted: its gap to CASCADe is mostly the model of the start of the visit, and it passes against TEATRO.
- **34. MIRI reads transits too shallow in the first 1-2 s after each detector reset**, and our spectra leave out only the first reading. Leaving out the whole first second moves WASP-80b's MIRI offset
  from -184 to -125 ppm, and two seconds to -51 ppm (rough), raises its 5.0-5.5 um depths by 100-250 ppm, and moves C/O by up to +0.2, O/H by up to -0.35 and S/O by up to -0.5 of their error bars.
  WASP-107b shows a smaller effect, WASP-39b none. Yours to decide: refit the affected MIRI planets without those readings, or state it as a known limitation.

## Work

25. **Correct or rerun every retrieval** (approved; `notes.md` "What the corrected code and spectra do to the runs"). All 15 are
    being fitted again on the spectra of the full rerun, started 2026-12-24. The current status is in the
    vulcan-retrieval `notes.md` ("Current state"). Until a planet's new run finishes, its earlier run is quoted with its correction, which used the spectra before it.
    - The photolysis grid is settled: 0.1 nm to 360 nm, in every case file (vulcan-retrieval `notes.md` "Physics assumptions and
      limitations"). A correction of a run on the old grid is labelled so.
    - The UV cross sections stay at room temperature for every gas (decided; `methods.md` "Atmospheric model and retrieval").
    - Then redraw the posteriors and the comparison figure.
13. **The full suite.** Finished, on the spectra before the full rerun: TOI-1130b, WASP-15b, WASP-96b, HAT-P-26b, WASP-166b, HD 189733b, GJ 3470b, HAT-P-30b, NGTS-2b, HAT-P-1b, and WASP-80b (to be
    fitted again). Not finished: HD 209458b, WASP-39b and HAT-P-12b (time limit reached twice), and WASP-107b (stopped, to be rerun). No checkout changes while a planet runs or
    waits to resume. A result is copied only when finished, n_eff >= 3000 and the cold check (with its second solve of lost rows) done with no
    warning (the governor can exit 0 unfinished).
12. **The review's should-fix list** (`notes.md` "Outside reviews"), on each run as it finishes: the S/H corner, UV and mass sensitivity, the
    pile-up at the cloud slope limit, WASP-39b's mass, and S/O without the Mie cloud on HAT-P-12b, WASP-80b and WASP-107b.
32. **Limb-darkening systematic for each planet, after the retrievals finish** (decided; nothing to run before then). Reweight each finished
    posterior with the spectrum made from a second stellar grid, and quote the shift as that planet's systematic (`extensive_methods.md`
    "Light curves"). No second set of retrievals. GJ 3470b has no second grid that covers its star, so its shift cannot be measured this way.
33. **Test the missing HSO reactions, after the retrievals finish** (decided: the network stays as it is for these runs). The 2025 network has few ways
    to destroy HSO, so it may make too little SO2. Measure what the missing reactions do to S/O (`extensive_methods.md` "Limitations to state in the paper").
3b. **Differences from published spectra with no shown cause.** Blocked on files that are not public: HAT-P-1b NRS2 (a 51 ppm step at 4.65 um; kept with the cause unknown),
    WASP-107b NRS2 (left out of the fit), and +24 and +55 ppm of WASP-96b G395H's offset. The same holds for the HD 209458b Eureka! error
    bars of Xue et al. 2024 (about 1.7 times ours in F444W, of which a factor of about 1.17 is unexplained; kept). The WASP-39b MIRI drop past 10 um (not fitted) needs a second visit. Each is in `notes.md`.
28. **Clear the last test files in `scratch/`** (approved; about 10 GB). The rest and the injection tests are gone; their scripts and logs are in
    `scratch/_archive/`. What is left is behind item 30: clear it when that is decided. The MIRI error term is decided: not used (`notes.md` "MIRI neighbour rows of the static-flag rule").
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
31. **Later, maybe: published Hubble spectra** (not now). Tested on the finished fits: little gain in O/H, C/O or S/O, except perhaps on WASP-80b
    (`notes.md` "Adding the Hubble WFC3 spectra of Tsiaras et al. 2018"). Dubey et al. 2026 add Hubble data where they exist.
