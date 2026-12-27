# Notes: methods tried

The methods tried in the survey, so that none is tried twice. One entry per method, grouped by topic. Each entry
says what was tried, the result, the verdict and why, and where the record is. The rules are in `methods.md`; their
detail is in `extensive_methods.md`, named here by heading. Numbers are tagged [M] measured, [E] estimated or [I]
inferred. Retrieval entries that rest on vulcan-retrieval name its `notes.md` heading ("VR notes").

## Current state

- The full rerun of the reductions is done for all 33 visits (commits `d5ed2f0b` and, for HD 189733b F322W2 with 52000-step chains, `bc6b859f`; code `5ef6a79f`, and `dae2318f` for HD 189733b). Unless an entry says otherwise, the spectra, comparisons and fits described in this file are from before it.
  - 18 of the 33 visits pass every check, HD 189733b F444W, WASP-80b F444W and MIRI and WASP-107b MIRI now among them. Fifteen fail a check and are accepted (`accepted_comparisons.csv`). Eleven have a known cause
    (GJ 3470b F444W, WASP-107b F322W2, NRS1 and SOSS, WASP-80b F322W2, HAT-P-30b NRS2, HAT-P-12b SOSS, HD 209458b F322W2, HD 189733b F322W2), WASP-39b MIRI, and HAT-P-12b MIRI, which passes against TEATRO and whose gap to CASCADe is mostly the start-of-visit model ("MIRI pass-bar traces: WASP-80b and HAT-P-12b").
  - Four are accepted with the cause open: HAT-P-1b NRS2 (slope 4.4 scaled errors, cause not known), GJ 3470b F322W2 (slope, about half explained), WASP-166b NRS1 (slope, on the limit once the causes are out) and HD 209458b F444W (error ratio 0.58, a factor of about 1.17 unknown).
- Sample: 15 planets (`methods.md` "The 13 planets that pass the cuts"; WASP-107b and GJ 3470b are in by the
  sulfur rule). Every visit of every mode (NIRSpec G395H and G395M, NIRCam F322W2 and F444W, MIRI LRS, NIRISS SOSS)
  is reduced in house and passes its comparison or is accepted (above), except WASP-107b NRS2
  (left out). HD 189733b F322W2 fails the bar against Zhang et al. 2025 and is accepted
  (confirmed by the maintainer) on agreement with Fu et al. 2024 and on a traced cause: their pipeline run end to end and
  its ramp sampling reproduce their table to 5 ppm rms ("HD 189733b F322W2 slope trace").
  WASP-94Ab and Kepler-12b left the sample for limb asymmetry ("Sample selection").
- Reductions, G395H and G395M: at Stage 3 revision 4, with the MPS-ATLAS limb darkening, the four-check bar and
  6000-step chains ("Refit with the MPS-ATLAS limb darkening"): WASP-15b, HAT-P-12b, WASP-39b, HAT-P-26b,
  TOI-1130b, WASP-96b (offsets of +91 and +119 ppm against the paper's Eureka! spectrum, cause not shown: "WASP-96b G395H offsets") and NGTS-2b pass, and HAT-P-1b NRS1. WASP-166b,
  HAT-P-30b NRS2, HAT-P-1b NRS2 and WASP-107b NRS1 fail only the slope check; each slope is
  assigned to a stated cause except HAT-P-1b NRS2, where the published column is the outlier of five for no known cause; WASP-107b NRS2 is left out (`not_compared`, "WASP-107b G395H slope trace").
- WASP-39b SOSS (3b6951e) and WASP-96b SOSS pass in both orders.
- Reductions, other modes, on the full rerun: which visits pass, are accepted or are not is in the first entry of this section, with the numbers in each `compare.json` and the cause of each
  accepted check in `accepted_comparisons.csv`. The difference of every visit, its cause and what is left are in one table, `records/reduction_checks/paper_differences/all_visits/`.
  TOI-1130b SOSS order 2 has no published spectrum with enough bins. WASP-107b G395H NRS2 is left out (`not_compared`; free limb darkening is
  strongly supported as the cause, not demonstrated). HD 209458b MIRI holds the mid-transit of our NIRCam fits (decided) and passes: offset -52.7 ppm, median 0.46, error ratio 1.37, slope 1.6 scaled errors.
  PRISM is dropped ("PRISM baseline form and why PRISM was left out").
- The G395H baseline (WASP-15b): the published Stage 1 images reproduce the published spectrum. From raw data, NRS2
  is 72-76 ppm below it, traced to unflagged cosmic rays in the published Stage 1; it still passes the bar, which
  removes a constant offset. The cause is the jwst cosmic-ray step at threshold 15: what it flags depends on the
  length of each file (`errors_found.md` item 8). The survey takes threshold 6 ("Cosmic rays").
- Errors found in published reductions, public software and the archives are listed in `errors_found.md`;
  what each does to our spectra is under "What the published errors do to our spectra"; mismatches with no shown cause are under "Mismatches not shown to be
  errors".
- Retrieval: all 15 run files are on the spectra of the full rerun (vulcan-retrieval `adfe894`, `0a8a4ff`, `9da86e1`, `79bfa4f`). The 15 new fits started on the NAS on 2026-12-24, 13:17 PT, one job per planet: HAT-P-12b
  and WASP-107b on `gpu_long` (72 h, so to about 13:20 on Dec 27), the other 13 on `gpu_normal` (24 h, to about 13:20 on Dec 25). The GPU solver test passed first, and so did one-batch tests of the five largest models
  (the MIRI planets); the other ten planets had no test of their own. All 15 have finished and passed the end check; WASP-80b's and HD 209458b's new fits with the shared MIRI errors have finished and passed too, WASP-107b's is running, and the results are provisional until it is in. The current status is in the vulcan-retrieval notes "Current state", the values in
  "Survey: the fits on the full-rerun spectra" there. Every other finished or corrected posterior
  is from our spectra before it (`649e0d2`). Earlier, on interim
  specs of published spectra, the HD 189733b fit finished; the WASP-39b fit stopped unfinished and
  failed its cold check. On that saved WASP-39b posterior the full-batch cold check passes its shift limit and
  fails its lost-rows limit (19-21 % against 15 %) with one cold solve. The second cold
  solve of the lost rows is built and has run on a GPU inside the runs on our own spectra. Eleven of the fifteen finished and passed the cold
  check (VR notes "Runs"); ten of them are kept with corrected posteriors and WASP-80b is to be fitted again ("What the corrected code and spectra do to the runs").
  HD 209458b, WASP-39b and HAT-P-12b reached their time limits unfinished, HD 209458b also failing the cold check, and WASP-107b is to be rerun without its NIRISS spectrum ("WASP-107b without its NIRISS spectrum";
  "Clouds, mass and extreme sulfur in the finished runs"). WASP-39b is not yet tested with the second solve. That solve now also loosens the floor for trace gases, which would cut HD 209458b's loss from 19.3 % to about 1 % [E, from tests on its rows; the check is not run again] (same entry). The Kzz prior stays 1e7-1e12 (decided).

## Sample selection

- **Ranking by expected sulfur information.** The planets that pass the cuts were ranked by one scale height against
  the bin error near 4 um, mass precision, coverage and population spread. It gave a sample of 20.
  Superseded, not failed: the later rule "no unpublished data" moved five of the 20 to "Planets that could still be
  added" and left 15. Record: `extensive_methods.md` "Ranking"; `records/planet_selection/`.
- **A cut on limb asymmetry.** Added after the sample of 15 was fixed, on an outside reviewer's advice: a planet
  is left out when its own JWST paper measures a strong temperature difference between the limbs, since the model
  is one column. WASP-94Ab (449 +- 83 K, two limbs preferred at 6 sigma; Mukherjee et al. 2026) and Kepler-12b
  (650 K; Holmberg et al. 2026) left the sample, which was then 13 planets (15 since the sulfur rule, next entry) [I, the saved texts of both papers]. The
  rule is on the size of the difference, not its significance. A screen of the 15 planets' papers
  (`records/planet_selection/limb_asymmetry/limb.csv`, 51 rows read by hand) found a temperature difference for
  four: HD 209458b about 40 K, WASP-39b 177 +65/-57 K, WASP-94Ab, Kepler-12b. The limit is set at 300 K; any
  value from 200 to 400 K removes the same two. Verdict: WORKED as a rule that removes no third planet, and
  the maintainer confirmed the 300 K limit. Its weaknesses stay stated: six planets are untested, the
  published one-column biases do not follow the temperature difference, and a rule on significance or on Fu
  et al. 2025's index would remove WASP-39b (`extensive_methods.md` "Cuts"). WASP-94Ab's G395H visit stays as a
  reduction check; Kepler-12b's PRISM visits are not reduced; PRISM was then one visit and was dropped. Record:
  `methods.md` "Cuts", `extensive_methods.md` "Cuts".
- **A sulfur rule: every planet with a published JWST SO2 detection is in, since tightened (below).** Asked by an outside review, since the
  cuts removed two of the four clear SO2 detections of Crossfield et al. 2025. Decided by the maintainer: such a
  planet is in whatever cut it breaks, each broken cut is stated as a limitation, and every result is given with and
  without these planets. The threshold is a published SO2 detection: it adds WASP-107b (spot rule failed at 5.2
  sigma) and GJ 3470b (host 3600 K, 0.044 MJ, 681 K, Archive composite; Beatty et al. 2024); WASP-39b, HAT-P-26b,
  TOI-1130b and WASP-15b are already in. A claim of H2S alone does not count, so TOI-5205b and Kepler-12b stay out
  (a choice of threshold, not clear cut; "Kzz prior range, sulfur detections and unpublished MIRI visits"). The
  sample is 15. Each new visit is proved a transit in the manifest, is public (`query_mast.py` takes only MAST's
  public files) and has a published spectrum, and both planets went through the screens of the 13
  (`extensive_methods.md` "Added by the sulfur rule"). The reductions, UV files and specs are done
  (vulcan-retrieval `649e0d2`). Record:
  `methods.md` "Cuts", "Added by the sulfur rule".
  - **Tightened: the detection must hold when the binning changes** (decided by the maintainer). V1298 Tau b would have been in by the rule as first
    written: 4 sigma in 10-pixel bins, not found in 20-pixel bins (Barat et al. 2025). It was missed at first because the search looked only at planets
    that pass the mass and Teq cuts. The change came after the first fits of ten planets had been seen, and the methods say so.
  - Checked in the papers: WASP-39b and HAT-P-26b hold; WASP-107b holds across three instruments; GJ 3470b and TOI-1130b were never tested in
    other bins. TOI-1130b passes the cuts without the rule; GJ 3470b does not.
  - **GJ 3470b's SO2 with wider bins** [M, `records/retrieval_method_checks/gj3470b_so2_binning/`]: just short of the mark, and no weaker in wider bins. The
    published NIRCam spectrum (Beatty et al. 2024) was fitted with and without SO2 (petitRADTRANS, free abundances, one temperature, one seed a fit).
    The mark, set before the fits, was 3 sigma at both widths. In 0.015 um bins SO2 is preferred at 2.8 sigma (ln B 2.56), in 0.03 um bins at 2.95 sigma (ln B 3.01);
    3 sigma needs 3.14. Log SO2 is the same, -4.33 (-4.98 to -3.84) and -4.31 (-4.88 to -3.86). The paper's 4.0 sigma also uses Hubble and
    Spitzer data and another model, so the two are not directly comparable. Decided by the
    maintainer after seeing this: it stays in as a stated exception, and the mark stays at 3 sigma. Lowering the mark to 2.5 or 2 sigma was
    considered and not adopted, since the result was already known.
  - V1298 Tau b was looked at again and stays out (decided by the maintainer). It would also need a curved baseline and a flare model that no other planet has.
  - No other planet was found with a claimed SO2 detection in transmission [I, arXiv abstracts to December 2026]. Weaker claims, not counted: WASP-96b
    (about 2.8 sigma, in by the cuts), TOI-421b (1.7 and 2.4), the rocky L 98-59b (2.2 to 2.4; its 3.6 sigma is against a flat line) and L 98-59d (about 2),
    HIP 67522b (1.8), WASP-166b (1.5) and WASP-15b. 2.5 sigma would add no planet; 2 sigma would add L 98-59b and perhaps TOI-421b and L 98-59d. Table:
    `extensive_methods.md` "Added by the sulfur rule".
- **Lowering the 700 K floor to bracket the SO2 shoreline.** Asked by an outside review. Crossfield et al. 2025
  put the temperature edge of SO2 near 600 K; the sample starts at 824 K. Not adopted (decided by the
  maintainer): the limit is stated in the paper. Which planets a lower floor would add was not searched (the
  candidate table starts at 700 K). On the warm side
  the shoreline is a metallicity limit; by the paper's own mass-metallicity axis 3 planets are above it, 1 on
  it and 9 below [I, `records/planet_selection/so2_shoreline/`: `trace_shoreline.py` and its log,
  `placement.py`, `placement.csv`]. Record: `extensive_methods.md` "Literature across planets".
- **A cut on mass precision.** Considered at 15 %. Not adopted: it would remove NGTS-2b. Record:
  `extensive_methods.md` "Cuts".
- **Reducing unpublished 4 um visits ourselves.** The first sample counted any public NIRSpec or NIRCam transit,
  published or not. Not adopted: data with no paper by their own team are not used, and no author is emailed.
  Record: `extensive_methods.md` "Unpublished data, not used".
- **A sample of planets with both NIRISS SOSS and G395.** An earlier design (seven planets) required water bands
  below 2.8 um. Replaced by the 4 um rule, with every published spectrum of each planet in the fit (SOSS and MIRI
  where they exist). Record: VR notes "Design records" (the sulfur census).
- **H- only where the planet's own paper detects it.** Tried in the earlier design (WASP-17b, NIRISS below 1.6 um).
  Dropped with the H- continuum; WASP-17b left the sample. Record: VR notes "Design records" (the survey model after
  the prior review).
- **Masses.** The Archive composite mass is used for the cut and the most precise published mass for the fit. Both
  values pass the cut for every planet with a row [M]. Three fitted masses sit 2.7-4.1 sigma from the composite
  (WASP-15b, HD 209458b, HAT-P-30b) [M]. Worked. Record: `records/planet_parameters/mass_most_precise.csv`.
- **Transit check by catalogue phase.** A visit counts when its midpoint is within 0.1 in phase of mid-transit.
  Inconclusive alone: TOI-1130b's catalogue ephemeris put its transit at phase 0.45, 44 h off [M]; the visit's own
  light curve settled it. Record: `records/reduction_checks/ephem_check/`, `data/inhouse_reductions/manifest.csv`.

## Reduction: detector processing

- **The HAT-P-30b paper's recipe, then the four settings all published files share.** The first templates
  followed the HAT-P-30b paper (Claringbold et al. 2026). The four shared settings (wavelength correction on, window
  end 2040, least-squares tolerance 1e-6, Normal priors) moved bins by 1.6 ppm median, 0.13 errors at most, the size
  of chain noise [M]. Worked as measured; superseded by the baseline rule (`extensive_methods.md` "Where a setting
  comes from"). Commit `bbabd0e`. Record: `notes.md` "Reduction checks: results" "The four settings adopted".
- **One-setting runs on HAT-P-30b from raw data** (register test set 1). Ten single changes (background method,
  trace mask 8, gain repair alone, `ignore_low`, `minmu`, Stage 1 `p3thresh`, saturation step, slit rows, y window,
  `median_thresh` 3; meanings from the arm labels [I]). Largest bin change 51.5 ppm (y window, NRS2, 0.47 errors);
  largest in errors 0.67 (background spread, NRS2); all pass [M]. The slit-row change moves nothing. Inconclusive for
  the choices here; they were then measured on the WASP-15b files ("Setting steps on WASP-15b"). Record:
  `records/reduction_checks/register_set1/set1_table.log`.
- **The WASP-15b baseline, rung 0.** The record's Stage 1 images through its Stage 2-5 files reproduce the published
  spectrum to +3.7 +- 10.4 ppm (NRS1) and +0.3 +- 9.6 ppm (NRS2) [M]. It needs a 3 sigma binned clip (box 5) and no
  NRS2 unbinned clip, which the record's files do not hold. Worked. Record: `notes.md` "Reduction checks: results"
  "WASP-15b baseline, first rung"; `records/reduction_checks/baseline_w15/`.
- **The WASP-15b baseline, rung 1 (raw data), NRS2.** Our jump step flags 0.39 % of pixels across the whole visit;
  the published Stage 1 flags none after integration 519. Our depths are 72-76 ppm below the published table [M].
  With the jump step skipped on the last file, -11.5 ppm [M]. Verdict: the difference is found; the published NRS2
  spectrum is about 70 ppm too deep [I]. In the pass bar's form (one offset removed, both errors) ours passes: offset
  -60.9 ppm, median 0.31 against the 0.5 limit [M]. Commit `77c40e0`. Record:
  `notes.md` "Reduction checks: results" "WASP-15b baseline, second rung".
- **Pinned versions against the papers' versions.** A HAT-P-30b rerun under jwst 1.12.2 moved two bins (3.1 and 1.0
  sigma) from a hot pixel per detector that the older reference files leave unflagged [M]. Verdict: keep jwst 2.0.1
  and `jwst_1535.pmap` pinned. Record: VR notes "Design records" (the in-house HAT-P-30b check);
  `notes.md` "Reduction checks: results" "HAT-P-30b also has an earlier known-answer reduction" (which says "a
  newer pipeline").
- **Stage 2 wavelength correction.** It moves wavelengths by 0.012 nm at most against bins 28-52 nm wide, bit for bit
  the same HAT-P-30b spectrum [M]. Adopted to match the files; changes nothing. Record:
  `records/reduction_recipe_notes/public_control_files/wavecorr_size.log`.

## Reduction: extraction and bad pixels

- **Eureka! 1.4's gain-map cut, repaired.** The shipped cut is one row and one column off. At zero offset 393-437 of
  518-594 bad-gain pixels sit on flagged pixels; at Eureka!'s offset 227-249 [M]. Worked: adopted. Commit `52e4f29`.
  Record: `records/reduction_checks/outlier_bins/gain_offset_test.log`.
- **The median-frame outlier test, repaired.** As shipped it changes no pixel (row statistics are NaN). Repaired, it
  removes the HAT-P-12b hot pixel (bin from -3.8 sigma to within the bar) and two WASP-15b hot-pixel columns [M].
  Alone, on the misplaced gain map, it made columns 23-39 % noisier [M]. Verdict: both repairs together; worked.
  Record: `extensive_methods.md` "Two repairs of Eureka! 1.4"; `records/reduction_checks/outlier_bins/repair_grid.log`.
- **One clip pass instead of five.** Missed the HAT-P-12b hot pixel [M]. Failed. Same record.
- **`bg_deg` -1 (the WASP-15b NRS2 file).** Eureka! 1.4 returns a NaN background for any `bg_deg` below 0 [M]. The
  baseline driver restores the intended call; the survey driver uses 0. Record:
  `notes.md` "Reduction checks: results" "WASP-15b baseline, first rung".
- **Bad columns: Eureka!'s column test at 15 sigma, box 20.** Meant to stand for the HAT-P-30b paper's count test.
  On WASP-166b it masks 3 of 1274 columns and none in the outlier bin [M]. Failed.
- **Bad columns: 10 columns by hand (Mayo et al. 2025).** Fixes the WASP-166b bin (2874 +- 52 ppm against 2857 +- 56)
  [M]. Not adopted: no hand masks.
- **Bad columns: the automatic rule** (7 sigma, box 21, plus columns beside a permanently flagged pixel). WASP-166b
  bin 2861 +- 49 ppm; HAT-P-30b still passes [M]. Worked: adopted. Record: `records/reduction_checks/outlier_bins/
  column_rule.log`.
- **A check of every planet's literature for an eccentric orbit** (asked by an outside review). TOI-1130b is the
  only planet with a measured eccentricity (0.052); HAT-P-26b has an unclaimed hint (0.124 +- 0.060); the other
  eleven are circular or have upper limits [M, `records/reduction_checks/eccentricity/ecc.csv`]. A circular fit
  of a noise-free eccentric transit changes the depth by at most 0.30 ppm over every published value and
  orientation; the eccentricity goes into a/R* and the inclination [M, `ecc_bias.log`, rerun with the same
  table]. The test has no noise, baseline or free limb darkening. Worked: circular orbits stay. Record:
  `extensive_methods.md` "Orbit".
- **A trace-position and width baseline on WASP-166b** (as Mayo et al. 2025 fit). Changed one channel by 0.46 sigma,
  most much less [M, outside review]. Not adopted: a line in time is the baseline's model. Record:
  `notes.md` "Outside reviews: reductions" "G395H and G395M recipe".
- **Trace-position and width terms, the G395 field audit's own fits** (least squares on the earlier reductions;
  median depth change NRS1/NRS2, spread across bins in brackets): WASP-96b -2/+3 ppm (28/3), HAT-P-12b -1.1 (9.7),
  WASP-166b -0.8 (5.1), WASP-127b -15/+71 (22/33) [M, outside review]. Not adopted, as above. Record:
  `git show 580ea58^:docs/reviews/field_audit_g395.md`, "My numerical eccentricity and exposure checks".

## Reduction: light curves and fits

- **One orbit per planet.** Decided by the maintainer: one a/R* and inclination from all of a planet's visits, a mid-transit time per detector. In the spectra since the full rerun. In NIRCam 10 of 12
  papers share one orbit across visits [P].
  - Which rule gives truer depths [M, `records/reduction_checks/shared_orbit_position_terms/one_orbit_per_planet/`, `table.log`]: known planets in the real white-light noise of the 10 planets with several visits, 40 noise shifts each, the star's limb darkening
    set to what each curve prefers when it is free, ours held fixed, bins refitted at each orbit. Against one orbit per visit, one per planet cuts the rms error of a spectrum's slope by 18 % (95 % 11-27, planets resampled; 15 of 27 spectra
    better by over 10 %, 2 worse) and of its mean depth by 8 % (0-19, a tie). With the limb darkening right it cuts both by 35 %. Worse in slope: WASP-39b SOSS order 1 (27 to 31 ppm/um) and WASP-96b SOSS order 1 (22 to 27). MIRI is not in the test.
    An outside review agrees and found the first version too favourable (24 and 14 %): it took the bins as linear in the impact parameter. These numbers refit them.
  - The test assumes that a planet has one orbit, and that the free limb darkening is the star's; part of it can be slow noise [I].
  - The comparisons with published spectra at the shared orbit, on the light curves before the full rerun [M, least squares, detectors without a ramp]: only TOI-1130b SOSS order 1 changes, from pass to fail. Its errors are 1.40 times the published ones where 1.4
    is the limit, against 1.39 before; the shape agrees as well as before (slope -5.7 +- 6.6 ppm/um, median 0.28 sigma). So it is a margin already used up, not a disagreement of the spectra. On the full rerun it passes, at 1.399.
  - WASP-39b: a/R* 11.433 +- 0.014, b 0.438 +- 0.002; one orbit raises chi-square by 16.4 for 8 fewer parameters.
  - Do the visits disagree? The rise of chi-square from separate orbits to one, against the same on known planets with one orbit [M, `visit_disagreement/`]: WASP-107b 132.8, reached by 20 % of the fakes; HAT-P-12b 32.6, by 24 %; the other eight by 33 %
    or more. An earlier p of 1e-5 for WASP-107b left out the error of the fixed limb darkening. With limb darkening free WASP-107b (57.8, fakes' 95 % 40.9) and HAT-P-12b (20.6, 10.1) still disagree by more than one orbit and slow noise give (under
    1 %). WASP-107b's transit lasts 9903 s on NRS2 and 9939 s on SOSS order 1.
  - What makes the rest [M, `visit_disagreement/cause/`, `table.log`]. **WASP-107b: the bump at third contact in the SOSS visit**, a brightening of 0.04-0.05 % over 10-20 minutes in both orders. Masking 20 minutes there takes the free-limb-darkening
    disagreement from 57.8 to 14.4, which 65 % of the fakes reach. A blind scan finds it: adding one bump drops chi-square by 154, against at most 33 outside transit. Murphy et al. 2025 (arXiv:2505.13602, section IV.2.2) list a potential spot crossing
    at that place, and others at second contact in SOSS and near mid-transit and third contact in G395H, none in NIRCam. That it is a spot is likely, not proven [I]: they too say correlated noise could make such bumps.
    With our fixed limb darkening the visits still disagree after the mask (161.6, 3 % of the fakes), so the limb darkening is a second part.
  - Masking it changes little under one orbit: at most 0.8 of an error on a SOSS bin and 0.06 on the other detectors. Masking all three crossings near the contacts moves SOSS by up to 1.7 errors and its order 2 by -30 ppm in the mean. Verdict: no reason to
    reopen the decision to keep every integration ("SOSS white-light screen").
  - **HAT-P-12b: about 10 minutes of the SOSS visit**, mostly order 1. Without third contact and egress of SOSS the disagreement falls from 20.6 to 5.3 (38 % of the fakes). A bump is not singled out: the best one (at -35 min) drops chi-square by 27, the best outside
    transit by 18, and Heinke et al. 2026 disfavour a second spot. So slow noise of that visit is the likely cause [I].
  - Effect on finished fits, by reweighting: at most 0.11 sigma on 11 runs, 0.16 on WASP-39b (S/O; 401 effective rows, below the rule) and 0.10 on HAT-P-12b (S/O). WASP-107b cannot be reweighted (five effective rows): a linear estimate gives O/H +0.43, C/O +0.22, S/O +0.23
    sigma [E], so only its new fit will tell. HD 209458b is not measured.
- **One orbit shared by the two detectors.** Superseded by "One orbit per planet", which includes it. Decided earlier by the maintainer for NIRSpec, which reversed the earlier choice of
  fitting each detector alone. The spectra before the full rerun have each detector alone.
  - Why: 17 of 36 papers with both detectors adopt one orbit, 10 more use it in one of several reductions, 9 never do [P, read at the source].
  - Size, least-squares refits of the Stage 4 light curves [M, `records/reduction_checks/shared_orbit_position_terms/`]: each detector moves by at most
    20 ppm in the mean (WASP-96b NRS2) and 2.4 ppm/um in slope. The NRS2 to NRS1 step against the published spectra falls from 27 to 15 ppm rms
    over 8 planets, but grows on HAT-P-30b (6 to -18) and WASP-39b (4 to 13). By reweighting the finished runs, O/H, C/O, S/O and Kzz move by at most
    0.03 sigma on all seven planets with both detectors and a finished run.
  - Weak point: with our fixed limb darkening the two detectors agree on one orbit only at p 0.002 summed over nine planets, mostly HAT-P-1b; with free
    limb darkening p is 0.65 [M].
  - Open: whether the detectors also share the mid-transit time. The time stamps of NRS1 and NRS2 differ by a constant -2.7 to +9.3 s by visit, and on TOI-1130b by -8.1 s in the
    first exposure and +2.7 s after it. Our nine G395H visits fit a mid-transit difference equal to the stamp offset (chi-square 17.2) better than none (27.6), a weak sign that the
    detectors read together and the stamps are off. Sharing a/R* and the inclination, with one time per detector, avoids the question [M,
    `records/reduction_checks/mode_and_detector_agreement/detector_times.log`]. Size: holding the time 4.65 s
    wrong (half the largest stamp offset, 9.3 s) moves a detector's mean depth by 0.2-9 ppm, which the free offset between detectors takes up, and its tilt by at most 0.8 ppm across the band
    [M, `records/reduction_checks/shared_orbit_position_terms/t0_offset.log`]. Hence one mid-transit time per detector.
  - The first six reductions used a shared orbit; dropping it moved WASP-39b by 0.36 sigma median on NRS1, 0.72 at most [M].
- **Light of neighbouring stars on the SOSS trace.** Decided by the maintainer: one check for every visit and one correction. In the spectra since the full rerun (`soss_field_stars.py`). Every Gaia DR3 star whose dispersed trace can reach the
  box is modelled as the target's own trace, moved by the star's offset and scaled by a PHOENIX flux ratio, with its position and brightness fitted in the deep frame (after Holmberg & Madhusudhan 2023,
  arXiv:2306.04676); it is subtracted where it could move a fitted parameter by more than 0.25 sigma: on WASP-39b and WASP-96b, and not on TOI-1130b, WASP-166b, WASP-107b or HAT-P-12b. 5 of the 7 papers with a star known to lie on the trace subtract it [P].
  - In the frames [M, `records/reduction_checks/soss_field_stars/`, `posfit.py`, `pf*.log`]: WASP-39b's star (Gaia DR3 3643098772089343104) fits at (-965, -52.5) px with 1.05 of the brightness Gaia predicts, and
    accounts for 87 % of the squared residuals beside the trace; WASP-96b's (4990044874536787328) at (-529, -20.6) px with 1.045. The header geometry alone misses by about 20 px along the trace, so the position must be fitted.
    TOI-1130b's stars are not constrained by the frame.
  - The driver's fit [M]: WASP-39b (-964.4 +- 1.3, -52.22 +- 0.09) px with 0.974 +- 0.024 of Gaia's brightness, peak 197 ppm; WASP-96b (-528.3 +- 2.3, -20.58 +- 0.06) px with 1.037 +- 0.012, peak 105 ppm. Against the first fit above the depth change differs by
    4.7 ppm rms and 18 at most (0.10 of a bin's error) on WASP-39b, 0.4 and 1.2 on WASP-96b. The first fit used medians over 64 columns, which put a synthetic star up to 18 px off along the trace; the driver's 8 columns put it within 0.2 px and 0.3 %.
  - The 1/f step and the star [M, `one_over_f.py`, `one_over_f_*.csv`]. exoTEDRF subtracts from each integration the column median of (frame - deep frame x white light curve). A star of constant light s leaves s x (1 - light curve) there in transit,
    which is taken from the whole column, so the transit comes out too deep. A star subtracted after both 1/f steps, as the driver first did, leaves up to +85 ppm on WASP-39b (mean 13 over order 1) and +90 on WASP-96b (mean 32). Subtracted after the first and before
    the second step it leaves under 0.1 ppm, since the second step also corrects what the first did; the driver does this. The spectra before the full rerun hold the star in every step: -177 to +78 ppm on WASP-39b, -104 to +80 on WASP-96b.
    The same term from TOI-1130b's stars, which are left in, is at most 12 ppm.
  - Uncertainty of the correction [M]: 200 K in the star's Teff moves the depth by up to 26-35 ppm at WASP-39b's red end (2-3 ppm on WASP-96b), more than the 4.7 ppm between the two fits above.
  - Largest depth change: WASP-39b 213 ppm at 2.52 um, WASP-96b 100 at 1.50, TOI-1130b 78 at 2.78; WASP-166b 4, WASP-107b and HAT-P-12b under 1.
  - Against published spectra: WASP-39b minus PRISM (2.40-2.70 less 2.10-2.33 um) goes from -166 +- 87 to -31 +- 87 ppm. WASP-96b, chi2 over 67 bins: better against Wang et al. 2026 (77 to 60), worse against
    Radica et al. 2026, the pass-bar reference (30 to 38).
  - The rule applied to every fitted parameter [M, `parameter_shifts/` in the same folder]. By reweighting, TOI-1130b moves by at most 0.08 sigma (O/H +0.03, C/O +0.03, S/O +0.04). On WASP-96b a quarter of the correction
    already moves the cloud slope by -0.24 (O/H +0.04, S/O +0.03) and the full one fails the reweighting rule. WASP-39b also fails it (400 effective rows) and shows shifts of up to 0.8.
  - A linear approximation of the finished fits, which needs no overlap, agrees on which visits to correct: WASP-39b cloud slope -0.64 (S/O -0.23), WASP-96b O/H +0.70 and C/O -0.51, WASP-166b at most 0.03. It overstates WASP-96b, by about
    4 in O/H at a quarter of the correction, and gives TOI-1130b's radius +0.53 where reweighting gives +0.04 (its other parameters at most 0.14); reweighting decides where it passes.
  - The correction comes from the fit in the frames, never from Gaia's brightness alone, and its errors are saved with the spectra (`STAGE3_COMPLETE`). They are not added to the depth errors: 2.4 % of the largest correction is 5 ppm, against a bin's error of about 60-180. An outside check with its own code finds 0.98 and 1.04 of Gaia's brightness, and
    peaks of 216 ppm (WASP-39b, 2.54 um) and 109 ppm (WASP-96b, 1.59 um).
  - Gaia's RP magnitude is wrong for a faint star close to a bright one (TOI-1130b's at 3.6 arcsec is 0.03 of the prediction), so the brightness has to be fitted too.
  - NIRSpec, NIRCam and MIRI visits: no Gaia star found that needs a correction. A G 16.8 star lies in the HD 189733b F322W2 box (at most 52 ppm); no trace of it is clear in the frame.
- **Two background scales on NIRISS SOSS, one on each side of the background's step.** Decided by the maintainer; in the spectra since the full rerun (exoTEDRF's `BackgroundStep: differential: True` on SUBSTRIP256; one scale on SUBSTRIP96, WASP-166b, where starlight
  fills the area past the step and exoTEDRF refuses two). Of the 32 SOSS papers 14 use two scales, 11 one, 1 another way and 6 do not say; on SUBSTRIP256 14 of the 21 that say [P]. Record: `records/reduction_checks/soss_two_part_background/`.
  - The two scales [M]: WASP-107b 0.847 and 0.788, so one scale takes 5 % too much sky past the step; WASP-39b 0.894 and 0.887, TOI-1130b 0.784 and 0.765, WASP-96b equal.
  - Depths, two less one, run from raw data to Stage 3 with the control equal to production bit for bit [M]: a smooth dip ending at 2.13 um, at most 6.5 ppm on WASP-107b and 18 on WASP-96b, 0.33 and 0.13 of a bin's error; the HAT-P-12b
    record's own two fits differ by up to 13 ppm. The light left over follows the star's transit, since the 1/f step scales each column by the white light curve [I], so the error stays small.
  - Finished fits by reweighting: WASP-96b at most 0.05 sigma, TOI-1130b with a borrowed change at most 0.09. Not worth a rerun alone.
  - Open: WASP-96b changes the most though its two scales agree; the change seems to enter at the group level [I], and which arm is nearer the truth there is not shown.
- **One exponential ramp on every NIRCam visit, as on MIRI.** Not adopted (decided by the maintainer): NIRCam stays with a line, plus a ramp only where the visit's paper fits one (HD 189733b, both filters). Of 12 NIRCam papers 9 fit no ramp, 2 fit one, both on HD 189733b,
  and 1 is split between its reductions [P]. Test: every bin of the 11 visits by least squares with a line and with a line plus a ramp, its rate from the white light inside the MIRI rule's 5-100 per day
  [M, `records/reduction_checks/nircam_ramp_rule/`].
  - HD 189733b needs it: white-light BIC better by 99 (F322W2) and 35 (F444W). Without it the fit moves by about 0.8 sigma in O/H and 0.65 in S/O, too far for reweighting to be trusted. HD 209458b prefers it slightly (11 and 5) and its
    spectrum hardly changes (slope +0.1 and +1.1 ppm/um against 7.8 and 16.7 quoted).
  - Six of the other seven visits are fitted worse with it (BIC by 4 to 14); WASP-39b is undecided (+1.5). The ramp then trades with the depth: errors grow by 1.35 on WASP-39b, 1.24 on WASP-107b F444W and 1.03-1.09 on the other five.
  - Finished fits by reweighting, a ramp added: GJ 3470b S/O +0.32 and O/H +0.21, WASP-80b C/O -0.21 and O/H -0.19.
- **One automatic mask for zeroth orders of other stars on the SOSS trace.** Not adopted: the papers' masks stay (WASP-39b, WASP-96b, WASP-107b; the other three visits' papers give none). A search of the deep frames, the same for
  every visit [M, `records/reduction_checks/soss_field_stars/zero.log`], finds four that change an R = 100 bin by at least half its error: WASP-39b 2.003 um and WASP-96b 2.052 um (masked now), and WASP-39b 1.268 um (0.64) and HAT-P-12b
  1.275 um (0.51), not masked. It finds none on WASP-107b, where the paper masks four ranges.
  - Masking only what the search finds, 15 columns each [M, `mask_rule/` in the same folder]: it lets back WASP-39b columns that read shallow (2.019 um +202 ppm, 1.4 of its error; "Published masks" in the methods) and moves its 2.541 um bin
    by -566 ppm (1.9), so the search misses bad columns the paper caught. WASP-96b does not change; HAT-P-12b loses one bin; WASP-107b bins move by up to 1.2 of an error.
  - Fits, linear approximation: WASP-39b C/O +0.13 and cloud terms up to 0.31 sigma, WASP-107b at most 0.09.
  - WASP-39b order 1 near 0.98 um, outside the fit (which starts at 1.02 um) and left out of figures [M, `records/reduction_checks/soss_field_stars/light_at_098um/`]. The bin at 0.983 um is 304 +- 53 ppm shallower than a line through
    its neighbours, those at 0.973 and 0.993 um 112 and 135. Extra light lies on one side of the trace, over about 12 columns (near column 1897) and 20 rows. It is 1.15 % of the box in the 0.983 um bin, which predicts -239 ppm, so it explains most
    of the dip. Carter et al. 2024's spectrum has the dip too: its 0.985 um bin is about 190 ppm below its neighbours. The search above missed it because it starts at 1.0 um; taken down to 0.86 um it finds
    this one and no other on the six visits. The compact shape is that of a zeroth order of another star [I]; no Gaia star could be tied to it. Decided by the maintainer: figures leave out 0.973-0.990 um. A figure
    reads `SOSS_ORDER1_R100_for_plots.csv` beside the spectrum (`mask_for_plots.py`), which lacks the three bins that touch the range (0.968-0.997 um). The spectrum itself, the reduction settings and the run files are unchanged.
- **Trace position and width terms in the NIRSpec, NIRCam and SOSS light-curve fits.** Not used: proposed to stay so (MIRI has its own entry). In the main reduction 13 of 38 NIRSpec, 4 of 15 NIRCam and 12 of 32
  SOSS papers use them [P]. With y and y-width added, the median bin's BIC gets worse by 8 to 15 on every NIRSpec and NIRCam detector. By reweighting the 11 finished runs
  the largest shifts are C/O -0.31 sigma (HD 189733b) and O/H -0.23 (WASP-96b); the rest are at most 0.17 [M, same folder; SOSS position terms not tested]. The clearest case
  for them is HD 189733b F322W2: 13 of 47 bins prefer them and the slope moves by -17.6 +- 3.5 ppm/um.
- **Gaussian process outside MIRI, and the fake-transit test.** Open. In the main fit 1 of 38 NIRSpec, 1 of 12 NIRCam and 11 of 32 SOSS
  papers use one [P, `records/reduction_recipe_notes/paper_counts/`]. Test: an extra transit-shaped dip fitted at up to 14 places in every bin of 42 light-curve sets
  [M, `records/reduction_checks/fake_transits_nirspec_nircam_soss/`, `tilt/` for the slopes].
  - Scatter of the dips over their quoted errors, less the part all bins share: outside the 99 % limit for white noise on HD 209458b F322W2 (1.20) and, barely, WASP-39b SOSS order 1 (1.07).
    An earlier reading listed 7 sets: its simulated noise was drawn anew for each dip place, which made the limit too tight.
  - That score misses a tilt of the whole spectrum. The slope of the dips with wavelength is beyond the 99 % limit (about 1.8 of the quoted slope error, rms over the places) on HD 189733b F322W2 (2.9)
    and F444W (2.2), WASP-80b F322W2 (2.0), WASP-107b (3.2) and WASP-96b (2.2) SOSS order 1 and WASP-166b G395M (2.3); on HD 209458b F322W2 the curvature is (4.8). All other
    NIRSpec sets pass.
  - Size: a tilt of the excess (33-94 ppm across the band) moves C/O by 0.3-0.6 sigma on HD 189733b, WASP-80b and WASP-96b and 0.8 on WASP-166b (`tilt/tilt_shift.log`).
  - Causes. Noise shared between bins (next entry) accounts for the NIRCam and SOSS tilts except part of HD 189733b F322W2 (2.1 left) and WASP-107b (2.0 left, a residual inside the transit that free limb
    darkening removes, 1.4). WASP-166b G395M (2.2 left) and HD 209458b F322W2 (curve, 4.1 left) carry slow drifts that a quadratic baseline removes (1.1, 0.9), but BIC in white light rejects it on both.
    HD 209458b's are 15-60 min wiggles of about 100 ppm, nearly the same in all colours and in both NIRCam visits: the star's surface [I].
  - Tried and not enough: a Gaussian process in each bin (Matern-3/2) cures 1 of the 7 (HD 189733b F444W); trace position and width, and the white-light residual as a term, cure none.
- **Error matrix from the light-curve residuals (Holmberg & Madhusudhan 2023).** Decided by the maintainer for the new fits, every planet and detector by one rule. In the code: `shared_noise.py` measures it, the spec builder writes it and
  the likelihood reads it. It replaces the decision under "Noise shared between wavelength bins". Bins i and j of one detector or order get the error matrix C_ij = R_ij s_i s_j, with s the quoted light-curve errors and R the smoothed correlation of the light-curve residuals.
  Added errors (the NIRCam column error, the MIRI sky error) go on the diagonal only [I]; most of the
  MIRI one is in truth shared (`extensive_methods.md` "Errors added to the fit's"). Published for SOSS: Holmberg & Madhusudhan 2023 (MNRAS 524, 377, section 6.3), and in the retrievals of Constantinou & Madhusudhan 2024
  (arXiv:2403.04825, eq. 2) and the TOI-270 d SOSS paper (arXiv:2511.13830, eq. 2). A minority: the papers found are few, and no count over all papers was made.
  - Smoothing: R_ij = a + b exp(-|i-j|/L) off the diagonal, 1 on it, a and b at least 0 by least squares over all pairs, L the best of 1, 2, 4, 8, 16 and 32 bins. The raw matrix's own noise moves results (HAT-P-26b C/O by
    -0.35 sigma, the smooth one +0.02). Fitting a smooth function to a measured spectral correlation is published for direct imaging (Greco & Brandt 2016, ApJ 833, 134, eq. 8: two Gaussian terms and an independent one); the
    exponential form is ours, and the exact combination was not found in a JWST paper.
  - Shared correlation: 0.13-0.34 plus a local part on NIRCam, 0.00-0.03 on NIRSpec and SOSS [M, `tilt/matrix_smooth.log`]. The slope error grows by 1.13-1.45 on NIRCam, 1.3-1.6 on SOSS order 1 and at most 1.06 on NIRSpec.
  - Test on known answers, with the pass rule written first [M, `known_answer/`: `rule.txt`, `all.log`]. Fake dips fitted where there is no transit serve as real noise on a known spectrum, and each finished fit (linear approximation,
    15 planets) recovers the parameters. All four conditions hold. Error over quoted error (1 is honest), rms of O/H, C/O, S/O and Kzz: NIRCam planets 1.27 to 1.09 and SOSS planets 1.14 to 1.07 with the matrix, C/O alone 1.39 to 1.15 over
    the ten; NIRSpec 0.99 both ways. The recovered values are 9 % closer to the truth, with the same quoted errors. ln probability of a fake dip's spectrum: +1.6 on NIRCam, +0.8 on SOSS (95 % -0.1 to +2.1), 0.0 on NIRSpec.
    - The same with dips clear of the transit only (1.18 to 1.08, `far.log`). With white noise in place of the dips both give 1.02-1.03 (`null.log`), so the test itself is honest.
    - Alternatives: the raw matrix 1.15 (SOSS ln probability -2.6); shrunk to the identity (Schafer & Strimmer 2005) 1.11, also passing, but it leaves SOSS order 1 slopes at 1.70 of their error where the smooth one gives 1.29 and independent
      bins 1.89 (`slopes.log`); all errors x1.2 gives 1.08 with ln probability -0.9 to -1.6 and values only 2 % closer to the truth.
  - An outside review with its own code on the same light curves (558 fake dips) strongly recommends a matrix. False slopes over their errors: NIRCam 1.55 with independent bins, 1.06 shrunk and 1.16 smooth; SOSS order 1 1.25, 1.15 and 0.88;
    NIRSpec 1.09, 1.08 and 1.05. It first proposed shrinkage, then preferred the smooth form modestly after testing both (0.13 in ln probability per spectrum, 95 % -0.05 to +0.34).
  - Finished fits by reweighting, all inside the rule [M, `tilt/matrix_shift.log`]: HAT-P-26b, TOI-1130b and WASP-96b at most 0.08 sigma, WASP-166b C/O +0.13, GJ 3470b at most 0.19, HD 189733b S/O -0.41,
    WASP-80b S/O +0.45 and C/O +0.34. Widths change by 0.85 to 1.14.
  - The smooth form is a little too small on NIRCam F322W2: with the raw matrix the slope error is 5-8 % larger on all five visits, and 0-5 % smaller on F444W [M, independent review of the code]. The rest of the pattern is the
    amplifier structure below. On SOSS order 1 the scatter about the smooth form is sampling noise.
  - What it does not mend: drifts slower than the residuals show (HD 209458b F322W2, WASP-166b), a misfit inside the transit (WASP-107b SOSS), and the stronger correlation inside one NIRCam amplifier (+0.07 [M, outside review]).
  - Repeated on the light curves of the full redo (NIRCam with the row step, same scripts and same rule, all 42 sets) [M, `known_answer/redo/`]: all four conditions hold again, and the matrix now matters more. Error over
    quoted error, rms of the four parameters: NIRCam planets 1.46 with independent bins and 1.10 with the matrix (C/O alone 1.93 and 1.13), SOSS planets 1.18 and 1.09, NIRSpec 0.99 both ways. The recovered values are 21 % closer to the truth on
    the NIRCam planets. ln probability of a fake dip's spectrum: +1.4 on NIRCam (95 % +0.7 to +2.3), +0.8 on SOSS, 0.0 on NIRSpec. The row step made each bin's error smaller and left part of the noise the bins share [I], so independent bins
    are now worse than before it (1.27 then). False slopes over their errors on NIRCam: 1.80 independent, 1.26 with the matrix. Still high: HD 209458b (1.28 with the matrix), from the curve its drifts put on F322W2 (5.1 sigma, 4.8 before).
  - MIRI, whose light curves have a Gaussian process: the slow noise is not counted twice, so the rule is the same [M, `miri/miri_gp.log`, five visits fitted with the process]. It is 0.26-0.57 of a depth's variance (median bin) and
    stays in each bin's own error, which the matrix does not touch. Its series are hardly shared between bins (mean correlation -0.01 to +0.08), and the matrix is the same with the process in or out of the residuals. The matrix is
    small on MIRI: slope errors grow by 1.02-1.04, against 1.00-1.07 with the slow noise given its own correlation.
  - On the spectra of the full redo [M, `spectrum/*_correlation.csv`]: a, the part shared at any distance, is 0.03-0.16 on NIRCam and at most 0.03 elsewhere; b, the part shared by neighbours, is 0.07-0.30 on
    NIRCam and at most 0.07 elsewhere (0.12 over one bin on WASP-96b SOSS order 2). In the 15 run files built on them, with the added errors on the diagonal, the slope error of a detector grows by 1.01-1.56 on NIRCam, 1.27-1.34 on SOSS
    order 1, 1.01-1.06 on NIRSpec and 1.02-1.04 on MIRI.
  - The redo barely changes the spectra a fit reads [M, new minus old in 12 planets' files, without HAT-P-1b, HD 189733b and HD 209458b, bins matched by wavelength]: the shape about a detector's median moves by at most 0.05 of its error on NIRSpec, 0.24 on NIRCam, 0.48 on SOSS
    and 0.51 on MIRI (rms over the bins). The median itself, which the offsets take up, moves by at most 39 ppm, and by 80 ppm on HAT-P-12b MIRI. The errors of MIRI bins are 1.15-1.31 times the old ones, those of NIRCam 0.87-0.97.
- **An automatic step search on the white-light residuals.** A jump over 10 "sigma" was added as a step. Injected
  jumps of 100-2500 ppm escaped and biased depths by +49 to +169 ppm, and by -207 ppm on WASP-96b, whose
  searchable window was 6 integrations [M, outside review]. Failed: replaced by steps only where a paper names the
  event, with two screens
  that only stop a visit. Record: `notes.md` "Outside reviews".
- **Steps at TOI-1130b's exposure boundaries.** Fitted as a test in the review of the superseded step search, on
  the old reductions: median depths moved by -104 ppm (NRS1) and -3 ppm (NRS2) [M, outside review]. Not adopted: no
  paper names an event there. Record: `notes.md` "Outside reviews: reductions" "Automatic step search on
  white-light residuals"; `records/reduction_checks/ephem_check/`.
  - On the current reductions [M, `records/reduction_checks/TOI-1130b_checks/gap_steps.py`, a log per
    detector]: a step at each boundary is fitted by linear least squares about the production fit, with a
    change of depth and a line. White light: -18 +- 26 and +62 +- 28 ppm (NRS1), -38 +- 32 and -34 +- 34 ppm
    (NRS2). Over the 30 science bins of a detector the mean steps are -21 +- 19 and +61 +- 21 ppm (NRS1) and
    -44 +- 27 and -32 +- 29 ppm (NRS2); the bins scatter about the mean as their errors allow (chi-square 28
    to 40 for 29), no bin is beyond 2.6 sigma, and the largest trend with wavelength is -154 +- 76 ppm across
    NRS1 at the second boundary. The errors are for white noise; the NRS1 white light curve has beta 1.74
    (`white_beta.log`), so its +62 ppm step is about 1.3 sigma.
  - Why the earlier test moved the depths: the boundaries are at points 891 and 1782 and the transit covers
    points 918 to 1781, so the three exposures are the baseline before, the transit and the baseline after.
    Two free steps are then close to a change of depth: they raise the white depth error from 8.5 to 25 ppm
    (NRS1) and from 10.5 to 30 ppm (NRS2), and a bin's from 34 to 99 and from 51 to 148 ppm (medians). The
    depth moves by -41 ppm (NRS1 white; bins: median -66, sd 116) and -1 ppm (NRS2; -5, sd 134), inside
    those errors.
  - Verdict: INCONCLUSIVE, not significant. The largest step, at the boundary at last contact on NRS1, is 1.3
    to 2.2 sigma; the white light curve and the bins are one signal seen twice, since the bins share the
    white light curve's correlated noise. No step is fitted (the rule: a step only where a paper identifies
    an event). Stated limit: an offset between this visit's exposures of up to about 30 ppm (60 ppm on NRS1)
    cannot be told from depth. Its constant part goes into the detector's fitted offset in the retrieval; a
    part that changes with wavelength would tilt the NRS1 spectrum (the trend above is 2.0 sigma). Decided by
    the maintainer: no step, and the limit is stated (`methods.md` "Limitations").
- **Removing one integration of the WASP-39b tilt event.** The first six reductions removed only 270. Changed to
  three (270-272), as Alderson et al. 2023; the bin scatter against the shared-orbit run rose from 0.10 to 0.19
  sigma [M]. Commit `7ed5379`. Record: `notes.md` "Reduction checks: results" (WASP-39b).
- **Clipping the unbinned light curves.** On HAT-P-30b: NRS2 -12 ppm, bins up to 31.5 ppm, white-light error
  multipliers 1.59 and 1.45 to 1.69 and 1.72 [M]. Not adopted. Record: `notes.md` "Reduction checks: results" "The
  four settings adopted".
- **A 3 sigma binned clip for every visit.** It reproduces the published WASP-15b light curves, but the published
  HAT-P-30b ones mask 1 point of 56,425, as 5 sigma does [M]. Not adopted: 5 sigma for every visit. Record:
  `records/reduction_checks/baseline_w15/published_mask_counts.log`.
- **Inflating errors by the correlated-noise ratio, and stopping a visit above 1.5.** Proposed by an outside
  review; WASP-166b's white-light ratio is 1.67 and would stop [M]. Not adopted: the ratio is listed only, as in the
  papers the recipe follows. Record: `records/reduction_checks/red_noise/white_beta.log`;
  `register/outside_choices.csv`.
- **Noise shared between wavelength bins (HD 189733b, NIRCam).** Superseded for the new fits by "Error matrix from the light-curve residuals". The likelihood of the earlier runs treats bins as independent. A joint block
  bootstrap of the light curves (5 min blocks) gives neighbouring bins a correlation of 0.51 (F322W2) and 0.60 (F444W), and
  a slope error, with slow drifts added from transit-shaped dips fitted elsewhere in the visit, of 35 and 47 ppm/um where
  the quoted errors give 12 and 18 [M]; the drift part is uncertain by about 2, from about 3 independent dips [E].
  - The finished posterior reweighted to the full matrix, in its own sigma (width ratio): C/O +0.69 (1.38), O/H -0.16
    (1.19), S/H -0.69 (1.25), S/O -0.64 (1.27), sampling error about 0.10 [M, effective draws 201; the simplest form
    of the estimate was repeated independently]. Half or twice the drift moves C/O by +0.31 or +0.93.
  - These include an independent 20 ppm per bin in F322W2: the depths scatter more than the matrix allows (chi-square
    84 for 45 against the mean model spectrum), and the pattern is the same in both halves of the transit. Limb darkening
    does not explain it, and spots remove at most 8 of the 84 [M]. Cause: the detector, next entry.
  - This matrix, with its added drift and 20 ppm terms, is not the one adopted. A full retrieval (about 19.5 h on one GPU [E]) would add the tails and
    any solution outside the finished posterior; the maintainer decided not to run it on the spectra of that time. Record:
    `records/retrieval_method_checks/shared_noise/`.
- **NIRCam depth errors of single detector columns.** A depth fitted to each column scatters by about 0.4 % of the depth
  beyond its noise: 98 +- 4 ppm on HD 189733b F322W2, 56 +- 3 on HD 209458b F322W2, 91 and 56 in F444W [M, two separate
  codes, `records/retrieval_method_checks/shared_noise/column_excess/` and `column_excess_check/`].
  - It is the pixels, not light from the planet or star. Even and odd rows of one column do not share it (covariance
    -0.07 +- 0.02 %^2, +0.15 expected for light); it grows from the first to the last group; HD 189733b and
    HD 209458b share about 40 % of it on the same columns only (6.2 sigma). Fake dips do not show it.
  - Measured again on the spectra of the full rerun, with the row-by-row noise step [M, `records/retrieval_method_checks/shared_noise/column_excess_rerun/`]: 0.400 +- 0.011 % on these four spectra
    (0.396 +- 0.011 without the step, same method) and 0.389 +- 0.010 % over all 11 NIRCam visits. The 0.39 % that `extra_errors.py` adds stays; its files were written from the new spectra.
    The step lowers a bin's fit error by 3 to 13 % and leaves this excess, which columns do not share. WASP-80b F322W2 alone reads lower, 0.29 +- 0.04 %, worth 3 to 4 % of its bin errors.
  - Lines of H2O, CO and CO2 at R = 1e6 are seen at the expected strength but carry 2-3 % (HD 189733b) and 8-10 %
    (HD 209458b) of the variance.
  - Pixel-to-pixel noise in the linearity reference file (`jwst_nircam_linearity_0052`) makes about 20-25 %. The
    mechanism of the rest is OPEN (another nonlinearity is likely [I]; charge migration not tested). No correction was found.
  - Size in an R = 100 bin, by the square root of its columns: 17 and 14 ppm (HD 189733b F322W2 and F444W), 9-10 (HD 209458b),
    12-16 (WASP-80b, WASP-107b), against bin errors of 21-58 ppm in F322W2 [E]. It accounts for the F322W2 misfit above:
    chi-square 84.1 to 49.9 for 45.
  - Effect: 17 and 14 ppm added to the quoted errors move HD 189733b's C/O by +0.18 sigma and O/H, S/H and S/O by at most
    0.09, and widen them by 13-23 % [M, `column_excess/fixed_term.log`]. Adopted: the next
    fits use it, and the earlier runs lack it ("What the corrected code and spectra do to the runs").
- **No error multiplier.** The HAT-P-30b run without one; adding a free multiplier gave 0.25 and 0.32 sigma from the
  published bins [M]. Worked: a multiplier on every light curve. Record: `records/reduction_checks/HAT-P-30b_checks/`.
- **Chain length 50 x 3000.** Kept chains are 26-31 autocorrelation times (white light) and at least 36 (channels)
  [M]. Worked; superseded by 50 x 6000, longer (9000-26000) where a chain missed the floor. Record: `extensive_methods.md`
  "Light curves".
- **Chain floor on every parameter, replaced by a floor on the depth and orbit only.** The floor of 20
  autocorrelation times read the slowest free parameter. On WASP-39b MIRI at 6000 steps it refused 14 of 40
  channels (whole chain down to 12.5, set by an ungated parameter) whose Rp/R* chains were all at least 20.2;
  on the 16 channels rerun at 34,000 steps the depths were stable, moving at most 0.10 sigma. Verdict: FAILED as
  a gate (it stops visits whose depths are stable), replaced (decided): the floor gates Rp/R* per channel and
  Rp/R*, t0, a/R* and i in white light; every chain's length is recorded. Open limitation: stability is shown
  on full transits only; on a partial transit a short ramp chain could hide a second depth solution [I].
  Record: `records/reduction_checks/ramp_rule/` (`miri_depth_convergence.log`, `hd189_ttv_chain.log`); code
  `reduce.py` `CHAIN_GATED`.
- **The G395 field audit's other fits** (least squares on the earlier reductions): removing the first five
  HAT-P-12b integrations (as the CASCADe reduction does) moved the median depth +1.9 ppm, spread 3.3 ppm; a model
  integrated over each exposure moved depths about 4 ppm on WASP-96b and under 1 ppm on WASP-39b [M, outside
  review]. Kept: no NIRSpec start trim, a model at mid-exposure. A supersampling check on long integrations,
  asked by the audit, is not done. Record: `git show 580ea58^:docs/reviews/field_audit_g395.md`, "My numerical
  eccentricity and exposure checks".

- **Stagger limb darkening at the nearest grid node, for every host.** The node is 357 K from WASP-80 and
  140 K from TOI-1130, and the grid has no node above [M/H] 0; against a grid that covers the star the bias
  reaches 2.4 bin errors (WASP-80b NIRCam) and 1.8 (HAT-P-12b SOSS order 2) [M]. Failed for the cool and
  metal-rich hosts: MPS-ATLAS set 1 for every planet. Record: "Reduction checks: results", "Limb-darkening
  grid"; `records/reduction_checks/ld_grids/`.
- **Eureka! 1.4's limb-darkening bands, repaired.** `generate_LD.exotic_ld` builds each bin's band from
  its lower edge to the next bin's lower edge, and only the last bin to its own upper edge (`generate_LD.py` lines
  69-74) [M, code read; a synthetic test with a u1 step crossed by the band]. A bin before a gap gets coefficients
  for the bin and the gap; a bin that overlaps the next gets a band narrower than itself.
  - Size on the published comparison grids [M, a noiseless transit fitted with the shipped coefficients, WASP-39
    MPS-ATLAS model, SOSS order-1 throughput]: on the WASP-39b SOSS grid of Carter et al. 10 order-1 bins have
    the wrong band (1.04 to 2.50 times the bin) and move by -2.8 to +4.7 ppm, against depth errors of about
    100 ppm. Other grids with bands off by more than rounding: TOI-1130b G395H (0.95-1.08 times; an outside
    review measured at most 0.43 ppm), WASP-107b G395H (up to 2.0 times, 4 bins), WASP-107b MIRI (1 bin),
    WASP-127b (overlaps, down to 0.65). No published result is known to be affected.
  - Worked: `repair_ld_bands` (now in `ld_repairs.py`; every Stage 4; commit `cf32f25`) computes each bin as its
    own grid; an outside review found the six coefficient arrays bit-identical on sampled contiguous SOSS and
    G395H grids.
    Science grids were contiguous before (the driver refused a gap), so no science spectrum changes; the
    comparison spectra of the grids above move by a few ppm when rerun. Test: `tests/test_limb_darkening.py`
    `test_limb_darkening_of_a_bin_before_a_gap_is_its_own`.

## Reduction: comparison with published spectra

- **Published bins by least squares.** Decided by the maintainer: the bins that only check a spectrum are fitted by least squares instead of the sampler, on every detector without an exponential ramp. Worked; in the driver
  (`least_squares_fit.py`). It saves about 1,000 of 1,109 CPU-hours of a full rerun, about 16 hours on 80 threads [E]. Record: `records/reduction_checks/quick_pass_bar/`, `table.log`.
  - Against the sampled fits on disk [M]: no channel of the 41 science spectra without a ramp moves by more than 0.09 of its error, nor of the 39 published ones by more than 0.19; error ratios 0.977-1.039 and 0.974-1.069. The slope of the
    differences is at most 0.10 and 0.12 of its own error. All 45 comparisons of the 33 visits keep each of their four checks, and the science files are byte-identical. An outside review recomputed the same.
  - With a ramp it does not work: leaving the ramp out moves channels by up to 5 errors, and fitting it by least squares still differs by up to 1.35 errors on MIRI [M]. So the MIRI visits and both HD 189733b NIRCam visits keep the sampler.
  - What the change loses: the published bins no longer test the sampler. The review tilted the sampled radii by +-0.15 of an error across the band, which failed the old check on three detectors and passed the new one, with no single channel over the
    limit. The science spectrum is therefore also tested for a slope against its least-squares fits, which refuses that case.
- **NIRISS SOSS with Eureka! 1.4 alone (pilot on WASP-39b and WASP-96b).** Two of seven comparisons pass clear of
  the bar, five sit within chain noise of it or fail, and WASP-96b order 1 is 163 +- 32 ppm too deep past 1.7 um
  for a reason not found [M]. Eureka! 1.4 has no group-level 1/f correction for SOSS, no scaled background model
  and no order decontamination [I]. Failed as the SOSS pipeline: Stages 1-3 go to exoTEDRF. Record:
  `records/reduction_checks/soss_pilot/`, `notes.md` "Reduction checks: results" "SOSS pilot".
- **WASP-96b SOSS field-star dilution (Radica et al. 2023 sec. 2.2.4).** Looked for a reproducible form: none in
  exoTEDRF (2.0.0, 2.5.0, GitHub main) or supreme-SPOON; Zenodo 17065171 has only corrected spectra; the order-0 columns
  and the contaminant model are not published [M]. Failed to reproduce: the zeroth order is masked (columns 783-797;
  one of the two R=300 reference bins it covers leaves the pass bar; the other is compared with 86 % of its columns
  masked) and the first-order field star was left in (at most about
  100 ppm, under 0.75 of the errors) [E], commit `cf32f25`; it is subtracted since the full rerun ("Light of neighbouring stars on the SOSS trace").
- **TOI-1130b against the tabulated errors.** Failed the error ratio (1.40 and 1.49). The tabulated errors carry no
  inflation; with the paper's own factor (about 1.38) it passes, 0.46 and 0.44 sigma [M]. The common-mode method and
  native-then-bin fitting are ruled out as causes [M]. Record: `records/reduction_checks/TOI-1130b_checks/`.
- **WASP-96b G395H offsets** [M, `records/reduction_checks/WASP-96b_checks/offsets_trace/`; the record's own
  exoTEDRF light curves (Zenodo 17065171) and ours refitted with one model; bin errors 209 and 303 ppm]. Our
  depths sit +63.5 (NRS1) and +119.9 ppm (NRS2) above the paper's Eureka! spectrum (its figure data), and +69.6 and
  +118.3 above its exoTEDRF spectrum (+91.2 and +119.2 above the Eureka! one since the full rerun; the trace is not repeated); against the Zenodo NRS1 table, which carries the 70 ppm offset of
  `errors_found.md` item 25, NRS1 is -0.4 [M, `out/compare_now.log`].
  Verdict: the exoTEDRF gap is mostly explained.
  - Cause, demonstrated: exoTEDRF 2.3.0's Stage 3 light-curve clip (`errors_found.md` item 34) makes the record's
    transits about 96 (NRS1) and 83 ppm (NRS2) shallower; exoTEDRF 2.3.0 run from raw data and clipped leaves +24
    and +58 ppm. Ruled out: the reset artifact entering the group-level 1/f estimate (masking it there moves the
    clipped NRS1 depth +2.5 ppm and window A not at all), integration-level 1/f masks (within 3 ppm) and their PCA
    component (-3 ppm). Left: +24 and +55 ppm inside the integrations where the reset artifact crosses the box
    (about 26-53), where the record is 78 and 157 ppm lower than the clipped rerun; masking those pixels takes the
    rerun to -1.6 +- 4.4 and -2.9 +- 5.7 ppm of the record. They sit with how the time-domain jump step treats
    the artifact (below); the release that did it is not settled, and the paper's Stage 1-2
    intermediates would settle it [M, `records/reduction_checks/WASP-96b_checks/exotedrf_clip/out/`]. The paper's Eureka! spectrum, which agrees with its exoTEDRF one,
    is not explained by this clip.
  - Our light curves give deeper transits under one fit: +112.8 +- 12.7 and +123.4 +- 18.3 ppm (0.80 and 0.87 %
    of the depth, 0.54 and 0.41 of an error), transit-shaped and achromatic. Not the file-boundary step (+1 +- 48
    ppm fitted jointly), an additive term (no 1/flux trend), nonlinearity (no trend with peak counts 7.5k-66k
    e-), extraction (box minus optimal +1.8 and -18 ppm) or the baseline. The paper's Eureka! and exoTEDRF agree
    (+8, +4 ppm); a third, default reduction of the archive agrees with ours within 20 ppm (below), so theirs are
    the outlier.
  - NRS1 rerun from raw data, one Stage 1 change at a time (least squares, paper's orbit and limb darkening, mean
    of 75 bins, minus our run) [M, `records/reduction_checks/WASP-96b_checks/stage1_rerun/` `out/measure_all.txt`]:
    jump threshold 10 -0.4 +- 0.4 ppm; jump step off +28.5 +- 25.9; group background off +33.0 +- 3.4 (the wrong
    way); superbias scaling off +4.9; dark off +1.9; CRDS 1293 superbias and mask +5.0; Eureka! 1.0, jwst 1.12.2,
    stcal 1.4.4 +4.3. None moves our depth toward the paper's. The excess is already in the Stage 2 pixels (+111
    of +122 ppm in white light, summed over the aperture before Stage 3); a flat field moves it at most 1.7 ppm.
    Untested: ramp weighting (the options do nothing in 1.4, `errors_found.md` item 14), linearity (one reference
    file in every context). The paper's exoTEDRF steps and NRS2 were tested later
    (`records/reduction_checks/WASP-96b_checks/exotedrf_clip/`, first bullet).
  - Our per-detector orbit against the paper's: -44.2 and -10.3 ppm; limb darkening -3.3 and +2.4 ppm.
  - The paper's Eureka! points (its R300 figure; no table is deposited) are ours minus a flat offset [M,
    `records/reduction_checks/paper_differences/wasp96b/`; recomputed by an outside review,
    `records/reduction_checks/cause_reviews/review_w96_eureka.txt`]. With the paper's Table 1 orbit and limb
    darkening on our curves: figure minus ours -110.4 +- 6.3 (NRS1) and -127.8 +- 10.7 ppm (NRS2), correlation
    0.98 and 0.97, slopes -5 +- 27 and +30 +- 28 ppm/um. Their stated Eureka! settings, one at a time from raw data
    (optimal-extraction rejection 5 and 10, profile rejection 5, jump threshold 10, the Stage 4 mask, stock Eureka!
    without our two repairs), move the mean by at most 36 ppm, and by at most 14 with their Stage 4 mask on.
    Reading, strongly supported and not demonstrated: the points were moved when plotted. The figure's exoTEDRF NRS1
    points sit exactly 70.02 ppm below their own table (item 25), and the two pipelines' detector means agree in the figure to
    +10.6 and -0.3 ppm, although the clip made one of them about 91 and 101 ppm shallower. Against it: the caption
    states no shift. An orbit after Hellier et al. 2014 matches the means (+3 and -20 ppm) but not the bin pattern
    (coefficient -1.1 +- 0.6 where it predicts 1, 3.4 sigma), and the paper states Table 1. Missing: the Eureka! depth table or
    the plotting script. A flat offset per detector is free in the retrieval, so it moves no abundance.
  - The +24 and +55 ppm left in the exoTEDRF curves sit only where the reset-artifact band crosses the box (cells
    with the band outside it: -4.2 +- 3.4 and -6.6 +- 6.9 ppm) [M, `paper_differences/wasp96b/out/`]. So the
    cause is how the time-domain jump step treats the artifact; which exoTEDRF version did it is not settled. Record
    minus rerun inside the window, 0 a match: release 2.2.0 and later (artifact masked) -76 (NRS1) and -157 ppm (NRS2);
    the 2.1 releases (a detector-name bug puts the NRS1 mask 4 rows off) +179 +- 64 and -158 +- 65; no mask with jwst 1.12.5
    +179 +- 64 and +190 +- 94; 2.3.0 without the mask -68 +- 29 and +41 +- 15. The record sits between masked and unmasked on both
    detectors. About 26 configurations tried; the other settings (thresholds, box width, bad-pixel step, reference pixels,
    up-the-ramp jumps) move it by under 35 ppm. Missing: the exact
    exoTEDRF commit and the Stage 1-2 files.
  - The Zenodo NRS1 tables sit 70.0 ppm above the paper's figure and 62 +- 16 ppm above the record's own NRS1
    light curves (`errors_found.md` item 25); NRS2 agrees.
  - A third, default reduction sides with ours [M, `records/reduction_checks/WASP-96b_checks/mast_default/`]:
    STScI's archive `rateints` (jwst 3.0.0, CRDS 1584; no group background, superbias scaling or jump change),
    summed over rows +-4 on our columns and fitted as ours, give white depths 14242 (NRS1) and 14271 ppm (NRS2);
    ours 14262 and 14289, the paper's exoTEDRF 14141 and 14159. So our Stage 1 settings, the jwst version and the
    newer reference files are ruled out, NRS2 included; the paper's light curves are the outlier.
  - No dilution: the paper's 8-row box flux over the archive's same box is 0.9996 on both detectors, flat across
    flux quartiles [M]. Flagged pixels move NRS2 by about 10 ppm, and a 10-integration pre-ingress dip seen only in
    the paper's curves (integrations 41-50) moves the gap by about -17 ppm [M].
  - The paper's PCA step is not the cause [M, `pca_remove.py`, `pca_remove.log`]. Its exoTEDRF reduction removes one
    component, the y drift, from the cube before extraction (arXiv:2604.05049 section II.1; its Eureka! has no PCA).
    Emulated with exoTEDRF's own routine on the archive cube, removing the y-drift component (NRS1 PC6, r(y) -0.83;
    NRS2 PC3, -0.74) moves the depth -8 and -1 ppm. The -69 and -109 ppm once read from NRS1 PC2 and PC3 were one
    integration's NaN-filled DO_NOT_USE pixels (97-99 % of their power); with that integration masked they move the
    depth -2.6 and -3.4 ppm, and exoTEDRF's full-frame PCA gives y drift (NRS1 PC2, PC3) and trace width (NRS2 PC2),
    each moving the depth at most 8 ppm [M, `records/reduction_checks/WASP-96b_checks/gap_windows/`
    `pca_spike_check.log`, `pca_remove_full_*`]. An earlier rank-k reconstruction that kept k components is withdrawn.
  - Half the gap sits in two out-of-transit windows where the paper's curves fall below ours, the archive's and a
    from-raw exoTEDRF-like rerun: integrations about 38-53, which track the NIRSpec reset artifact crossing the
    trace row by row, and 140-151 after egress, which the record's Stage 3 clip makes. Dropping both leaves +61 +- 26 (NRS1) and +62 +- 26 ppm
    (NRS2) from +128 and +124 [M, `gap_windows/` `ratio_masked.log`, `artifact_track.log`]. No single
    exoTEDRF Stage 1-2 step, the background level (0.004-0.04 % of the box), saturation or the baseline form moves
    the depth more than about 11 ppm toward the paper [M].
- **WASP-96b against the exoTEDRF table.** Failed (error ratios 1.48 and 1.59). Against the paper's Eureka! spectrum
  it passes, 0.08 and 0.39 sigma [M]. The paper's own two reductions fail against each other. An offset of 48 and 124
  ppm remained with the earlier limb darkening; traced in "WASP-96b G395H offsets". Record:
  `records/reduction_checks/WASP-96b_checks/`.
- **WASP-166b against Mayo et al. 2025.** Passes the three checks on single bins (0.26 sigma, offset +29 ppm) and
  fails the slope check (+23.1 +- 3.9 ppm/um at 6000 steps) [M]. Offset and slope are the limb-darkening rule, the
  published estimator and three small stated choices ("WASP-166b offset ladder", "WASP-166b red excess"). Used on
  the assigned slope (decided). Record: `records/reduction_checks/baseline_w166/`,
  `data/inhouse_reductions/WASP-166b/`.
- **HAT-P-30b known answer.** With the published reduction's stellar model (Stagger) it passes from raw data, 0.10
  and 0.10 sigma, offsets +15 and +16 ppm, slopes within 1.1 scaled errors [M]. With the survey's MPS-ATLAS model
  the offsets are +49 and +57 ppm and NRS2 fails the slope check (-35.8 +- 8.7 ppm/um at 6000 steps); the change is
  the stellar model [M, "Refit with the MPS-ATLAS limb darkening"]. Worked as a known answer of Stages 1-3; used on
  the assigned slope (decided). Record: `records/reduction_checks/rerun_4d06b6b/`,
  `records/reduction_checks/ld_grids/refit_change/`.

- **Reductions on the NAS Arm nodes: prepared, not adopted.** The Eureka! 1.4 environment installs on the
  aarch64 front end with the same 222 pinned versions as the workstation; batman 2.5.3 has no Arm wheel and no
  source release on PyPI, so it is built from its `v2.5.3` git tag, and Eureka! needs its version passed by hand
  when its source has no git history. A test transit agrees with the workstation to 8 digits. One node-hour costs
  18.3 SBU of a GPU allocation [M, one job], and only GPU queues exist there. Verdict: stay on the workstation.
  CPU time is not what limits the work, a second architecture would need its own known-answer pass, and the
  driver holds nine machine paths. No reduction was run there.

## Retrieval: model and priors

- **Where planets are treated differently, checked setting by setting** [M: every key of `targets.toml`, of the 15 run files and of the 15 chemistry files; no planet is named in the code of the driver or the builder]. One rule for all is the aim.
  - Run files: the values that differ are each planet's own numbers by one rule (radii, mass and its error, Tirr range from Teq, orbit, starting profile, UV file), the data it has, and what follows from the data: the bluest group as offset
    reference, and with MIRI the window to 10 um and a Mie cloud. The 147 other chemistry settings, the gases, the other priors, the offsets and the sampler are equal.
  - Mie cloud only on the five MIRI planets, which adds two parameters. On WASP-39b (older run) leaving it out moves S/O by +0.19 and O/H by -0.15 sigma; HD 209458b's MIRI data need it (ln B 82). Its mineral is enstatite on all
    five (decided; HD 209458b had forsterite in the earlier runs).
  - Errors: the run files read the NIRCam and MIRI errors with the added terms on every planet. Of the earlier runs only HD 189733b's and GJ 3470b's had the
    NIRCam term, and none the MIRI one.
  - WASP-107b's NIRISS spectrum is reduced and not fitted (decided; "WASP-107b without its NIRISS spectrum"). It is the one spectrum left out for its fit.
  - SOSS order 2 enters no fit: it ends at 0.85 um and every fit starts at 1.02 um. So WASP-166b's missing order 2 and TOI-1130b's uncompared one change no result.
  - Stellar UV: HAT-P-26 and HAT-P-12 have their own MUSCLES spectrum, the other 13 the star nearest in Teff, by one rule.
  - Reductions: spots, tilts and removed integrations, light-spot masks and the NIRCam ramp follow the visit's paper; WASP-166b SOSS has one background scale; HD 209458b MIRI keeps a fixed orbit (part of a transit); WASP-107b G395H NRS2 is left out.
    The MIRI visits share one trim, ramp and noise process since the full rerun. Chain lengths and starting mid-transit times differ too and set no result.

- **WASP-107b without its NIRISS spectrum.** Decided by the maintainer: visit 1201/8 is reduced with the others, since it helps to set the planet's one orbit, and is not
  fitted. Record: `records/retrieval_method_checks/wasp107b_niriss/` (`run.sh`; a log beside each script). The rows are those of the stopped run, on the final spectra
  (`refit_eval.log`) or with the Gaussian-process test spectrum of MIRI (`without_niriss.log`).
  - Why [M]. The best row misses the spectrum by chi-square 656 for 177 bins, 382 of it on NIRISS's 86. The NIRISS spectrum is the cause, not only the unfinished search: free-gas
    models of NIRISS alone (eight gases, a temperature gradient, a power-law cloud and a grey deck, no star term) end at 265-291 for 80 bins from 26 random starts, and at 182
    on the spectrum of Krishnamurthy et al. 2026.
  - What it takes to fit it [M]: 89-93 for 86 bins, with three changes together: free limb darkening (errors 1.4 times larger), the brightening at third contact masked, and 5 % of the
    star at another temperature. The first two alone give 125, a star term alone 141 for 80. The fit prefers a bright area at the edge of its range (5300 K), the paper a dark one, so which it is
    stays open. No fit has a star term ("Starspots and stellar UV").
  - The light curves reject the model limb darkening on this visit: chi-square rises by 612 where 176 is expected, against 146-237 on WASP-39b, WASP-96b, WASP-166b and
    TOI-1130b, whose star is as cool (4360 K), and 323 on HAT-P-12b [M, `ld_by_star.log`]. Stagger's limb darkening does no better.
  - Not enough by itself: free limb darkening on every near-infrared detector (656 to 577, or 392 with its larger errors), one orbit (676), the third contact masked too (709),
    the MIRI test spectrum (618).
  - What is lost: 1.02-2.43 um, so the water bands there and most of the leverage on the cloud slope [I]. No SO2 band is lost: eight F444W bins cover 3.89-4.21 um (errors 44-52 ppm) and MIRI
    covers 7-9.25 um. 91 bins stay, 2.45-10 um. The offset reference becomes F322W2, by the rule of the bluest group; the best row's offsets against it are +86 (NRS1), -171 (F444W) and
    -420 ppm (MIRI), inside the +-600 prior. On the spectra of the full rerun the 1,304 saved rows give MIRI -387 to +220 ppm against F322W2, median -151
    [M, `records/retrieval_method_checks/reweighting/scripts/w107_miri_offset.py`]; those rows are not a settled posterior. The unfinished fit on those spectra gives -413 +- 45 ppm, and -514 +- 54 with MIRI's two shared errors; limits of +-1200 would move no parameter by more than 0.03 widths, so +-600 stays
    [M, `results/miri_shared_early_wasp107b.log` there]. The reference radius moves by -0.07 %. No prior changes.
  - What is left [M]: the best row then has 175 for 91, with no single culprit: each instrument alone is fitted (7/16, 36/30, 26/25, 29/20) and leaving out any one more does not mend the rest.
    The largest misses are at 6.5-7.0 um (+344 ppm), 4.3-4.5 (-100) and 4.5-4.7 (+91); the 4.0-4.12 um SO2 bins fit (3.6 for 3). The run searched where NIRISS led it, so a new fit should do better [I].
  - The composition depends on the choice [M, 30 best rows, 16-84 %, not a posterior]: O/H 13 [6, 19] x solar with NIRISS and 86 [21, 154] without; S/O 0.60 [0.25, 1.65] and 0.19 [0.08, 0.46].

- **A grey cloud deck.** Eight fits ran under it. On WASP-39b the deck gave S/O 0.17 x solar against 2.70 under the
  power-law cloud, with a best log-likelihood 18.1 lower [M]. Failed: all eight fits withdrawn; the power-law cloud
  for every planet. Record: VR notes "Survey: wasp39b_soss_powerlaw", "Survey: the grey-deck fits (withdrawn)".
- **A 10 bar chemistry bottom.** Moved the WASP-39b spectrum by 43-583 ppm against 100 bar at Tint 100-300 K [M].
  Failed: the bottom is 100 bar. 1000 bar was rejected as too deep. Record:
  `records/retrieval_method_checks/grid/deep_bottom/`.
- **Tint floor 200 K, then 100 K.** At 200 K the WASP-39b fit sat on the floor; its likelihood is flat to 100 K [M].
  The 200 K floor did not protect the NIRSpec band from the bottom error [M]. Adopted: 100 K. Commit `92cc521`.
  Record: `extensive_methods.md` "The Tint floor".
- **T at 1 bar in place of Tint.** Sampled in the first campaign's specs, whose runs were stopped before any finished.
  Kept 13-27 % of the T-P box against 62-77 % with Tint [M]. Dropped: every survey spec since samples Tint. Record:
  VR notes "Design records" (second campaign).
- **A floor at log10 kappa_IR -3.** Would cut the cold share to 1.6-9.4 % but has no published reason [E]. Not
  adopted: -4 (Line et al. 2013). Record: VR notes "Design records" (the chemistry bottom).
- **A floor on T(100 bar) against start dependence.** Two cool TOI-1130b draws differ by 1.7 and 9.9 ppm between
  start routes [M]. Not adopted: no new rejection rule. Record: `records/retrieval_method_checks/starts/
  start_dependence/`.
- **Step cap 5000.** Rejected 45-56 % of the lowest-Kzz draws on three planets [M]. Failed: cap 10000. Record: VR notes
  "Design records" (the chemistry bottom).
- **Per-instrument noise inflation.** Used in earlier designs. Not adopted: published errors as they are, as Dubey et
  al. 2026. Record: VR notes "Design records" (the maximalist survey).
- **An isothermal profile.** Beat Guillot on evidence in Dubey et al. 2026. Not adopted: Kzz rests on the deep
  temperature. Record: same.
- **A split fit (1.0-5.3 um and MIRI apart), and a common 2.8-5.2 um window.** Not adopted: one fit on every
  published spectrum with one offset per group. Record: same.
- **Dropping outlier bins in the spec builder.** Not adopted: the builder lists a bin 5 of its errors from the
  median of its six neighbours and keeps it, as `methods.md` says [M, code]. Record:
  `code/retrieval_spec_builder/build_survey.py` (`_list_outliers`).
- **Absorber screen.** Leave-one-out on six planets: H2CO and CS passed the gate on one planet each [M]. Adopted:
  both in every spec. The full-band screen of all 15 final specs is done (11 omitted species, C2H4 among them; no
  absorber added; "Outside reviews: retrieval", gates on shared settings). Record: VR notes "Design records" (absorber screen).
- **RT layers and model top.** 100 against 150 layers: 8.94 ppm at most; top one decade higher: 19.44 ppm at most;
  all 14 pass the 25 ppm gate [M]. Adopted: 100 layers. Record: VR notes "Design records".
- **Network row `N + CS -> S + CN` against upstream's reverse.** A tail of draws moves, up to 10.3 sigma in one bin on
  WASP-107b [M]. Kept, with an HCN caveat. Record: VR notes "Design records" (second campaign, two choices).

- **Sampling the planet mass** (asked by an outside review). What 43 published JWST free retrievals do: 22 fix
  it (10 stated, 12 implied), 14 sample the mass or gravity in at least one code, 7 do not say; where sampled,
  the common form is a Gaussian prior at the published value and error, on log g (6 papers) or on the mass (3)
  [M, `records/retrieval_method_checks/mass_treatment/`]. Verdict: INCONCLUSIVE as a count (fixed leads 22
  to 14 overall, sampling leads 14 to 10 among papers that state it). The count alone left the mass fixed;
  the measurement in "Mass sensitivity test" then decided for sampling it. One finding on a published prior:
  Fairman et al. 2026's N(2.858, 0.026) on log g for NGTS-2b matches the radius error alone; with the 17 % mass
  error it would be about 0.078 dex [I].
- **Mass sensitivity test: what a 1 sigma mass error does to a fit** (asked by an outside review) [M,
  `records/retrieval_method_checks/mass_treatment/fisher_test/`: `report.txt`, `scripts/`, `logs/`, `results/`; the
  saved columns stay in vulcan-retrieval `scratch/mass_fisher/`]. Forward models (a cold chemistry solve, then
  the radiative transfer) at one posterior row of the WASP-39b and HD 189733b interim fits, with finite
  differences in every parameter and a Fisher matrix.
  - **WASP-39b (mass error 10.7 %), mass in the radiative transfer only:** at fixed parameters a 1 sigma mass
    error changes chi-square by 29 to 37 for 180 bins and moves the CO2 band by 107 to 131 ppm (3.2 to 3.9
    times the band's error); the SO2 band moves under 5 ppm. Two rows agree (cosine 0.97).
  - **The other parameters absorb most of it:** 95 % in the linear refit; 79 % with the full model at the
    predicted point, for a lighter true mass (chi-square 32.4 to 6.8).
  - **Where the parameters go is an order of magnitude only.** Linear estimate for a 1 sigma heavier true
    mass: S/O x1.24 to x1.44 (0.4 to 0.6 posterior sd), C/O x0.78 to x0.84 (0.6 to 0.9 sd), Tirr -31 to -71 K;
    metallicity under 0.6 sd with no stable sign. With the mass sampled under its published error the S/O
    error grows by 11 to 19 %. The test's own validity check fails here: the SO2 band is one-sided in S/O
    (+319 ppm at +0.25 sd, -15 ppm at -0.25 sd), and the predicted point for a heavier mass does not converge.
  - **Mass in the chemistry too:** at that row the chemistry's gravity moves the SO2 band by -142 ppm per +1
    sigma (linear, within 0.375 sigma), and by +222 ppm at -1 sigma (exact). The T-P part is the same
    as a change of kappa, so a fit absorbs it.
  - **HD 189733b (3.4 %):** chi-square 2.6 at fixed parameters, CO2 band 7 ppm; S/O moves by 0.13 to 0.16
    posterior sd; errors grow by at most 1 % (S/O) and 8 % (Kzz). Linear, and the chemistry part is negligible.
  - Not covered: the 48 % of the WASP-39b posterior in the hot, low-Kzz zone (the best row could not be
    differentiated there); HAT-P-26b (11.9 %) and NGTS-2b (16.9 %), not run.
  - Verdict: WORKED as a measure of size. By the reviewer's criterion the fixed mass fails on WASP-39b and
    passes on HD 189733b. Decided: the mass is sampled for every planet in the sample, with a normal prior at the
    published value and error. The code now does this in the chemistry and the radiative transfer
    (vulcan-retrieval `9f0cad4`, reviewed; its notes "Design records"), and all 15 specs sample it.
    The review of the test is in "Outside reviews: retrieval".

- **How far a limb-darkening slope moves the composition (WASP-15b).** The finished WASP-15b posterior (G395H,
  free NRS2 offset) reweighted by exp(dlogL) for a depth change added to the data; each row's spectrum recomputed
  from its certified anchor reproduces the stored log L to 1.1e-7. All 23,040 finite rows (all of the weight); shifts
  of the weighted median in units of half the 16-84 % width, with bootstrap errors of 0.01-0.06 [M,
  `records/retrieval_method_checks/ld_composition/result_23040.txt`]. A flat change on the detector tied to the radius needs the radius to move, which
  reweighting cannot do, so those cases also carry each row's radius moved by d mu / d lnR0 (finite difference on
  the 3000 highest-weight rows, 54 % of the weight) [M, `records/retrieval_method_checks/ld_composition/result_full.txt`, the rows marked T].
  - A flat +100 ppm on NRS2 moves nothing (the offset takes it); on both detectors, with the radius moved, every
    parameter moves by at most 0.05 sigma (ESS fraction 0.96). The radius absorbs a flat shift.
  - A linear slope moves O/H and C/O in opposite directions by about 0.008 sigma per ppm/um: +-20 ppm/um gives
    0.14-0.22 sigma, +-40 gives 0.24-0.45, +-60 gives 0.28-0.66 (ESS fraction 0.11-0.17 there, at the edge of
    validity). S/O moves by at most 0.09 sigma and Kzz by 0.06-0.41 sigma. A positive slope (deeper to the red)
    raises C/O and lowers O/H.
  - The limb darkening measured for this planet, Kirk et al.'s against ours refit on our light curves (NRS1 +44
    ppm and -11 ppm/um, NRS2 -9 ppm/um), moves every parameter by at most 0.17 sigma, flat part included with the
    radius moved. WASP-80b's F322W2 grid shape (-55 ppm/um) stretched onto G395H moves O/H +0.32, C/O -0.45, Kzz
    +0.22 and S/O 0.03 sigma.
  - Verdict: WORKED. The grid systematic on a cool host is a 0.3-0.65 sigma shift in O/H and C/O and under 0.1 in
    S/O on this planet; the maintainer decided to quote it per planet (`extensive_methods.md`, limb-darkening grid).
    One planet with G395H only; SOSS and MIRI lever arms are not tested.

## Retrieval: sampler and warm starts

- **Sampler choice.** On stand-ins, nautilus had lnZ error at most 0.03 and posterior bias at most 0.01 sd [M]. SMC
  with MALA failed a funnel (lnZ error 2.02); pocoMC missed its width; NUTS found one mode [M]. Adopted: nautilus.
  Record: VR notes "Sampler".
- **A forked nautilus with spreading.** the stock package needs 62 % more calls, but the fork biases lnZ about 0.02
  low and overstates n_eff [M]. Not
  adopted: the stock package. Record: same.
  - The same idea replayed from the saved points of three finished runs, 400 replays each, one shell a batch against
    three (WASP-15b, HD 189733b, WASP-39b) [M]: batches 27 to 15, 33 to 12, 77 to 47; lnZ bias -0.007 to -0.016,
    -0.001 to -0.006, -0.019 to -0.028; true n_eff 2356 to 2072, 4874 to 2702, 2952 to 2865, with about 3000
    reported. Fewer batches, but more bias and a lower true n_eff, as with the fork. Not pursued.
- **Live points 1000, 2000, 3000.** A narrow peak under about 1 % of a prior width was missed at all three [M]. 1000
  adopted. Record: `extensive_methods.md` "Sampler and warm starts".
- **n_eff 5000.** Interim specs. Final runs stop at 3000, the low edge of 142 published posteriors [M]. Commit
  `d39eba8`. Record: VR notes "Sampler".
- **Cold runs.** 4-5 times the wall time of warm runs [M]. Not adopted: warm starts. Record: VR notes "Warm starts".
- **Warm start from the nearest column.** 6.0-6.8 % of draws had no physical start from it [M]. Replaced by the
  nearest physical anchor. Record: same.
- **A post-run warm-against-cold check, then 200 rows at the run's end.** At 200 rows the WASP-39b check failed on one
  two-state row; its own sampling error is 0.22 sigma against the 0.1 limit [M]. Replaced by a full batch of rows
  (about 1484) with a 15 % lost-weight limit, judged on the shift of the mean at 0.125 sigma. Run twice on the
  saved WASP-39b posterior (two cold batches): the mean shift passes both times (worst Kzz +0.077 and +0.091
  sigma; S/O -0.039 and -0.050), and 21.3 % and 19.2 % of the rows do not certify cold, over the 15 % limit [M].
  The lost rows, and the 7 % of rows that fit more than 3 worse cold, sit low in Kzz; the same row gives the same
  cold result in both batches (157 of 159 shared rows). Counting the lost rows as wrong would move Kzz by +0.2
  sigma and S/O by -0.08. Verdict: the shift limit works; one cold solve is too few for the lost-rows
  limit. A row now counts as lost only after a second cold solve at a higher step cap, which all eleven finished runs passed
  (VR notes "Runs") and HD 209458b's unfinished run failed. With a looser floor for trace gases in that solve HD 209458b would lose about 1 % ("Clouds, mass and
  extreme sulfur in the finished runs"), and the code now uses it; WASP-39b is not yet tested with it. Record:
  `records/retrieval_method_checks/starts/cold_check/` and `cold_rows/`; VR notes "Runs" and "Warm starts".
- **Solving every rejected draw cold.** Moved percentiles by up to 0.52 sigma on HD 189733b, mostly the lower Kzz
  edge; lnZ, C/O and S/O by 0.07 or less [M]. Not adopted per run: the rejected draws are a stated limit. Record: VR
  notes "Warm starts".
- **A restart from equilibrium after an unphysical start.** Rescued 2 of 11 cases and made the likelihood depend on
  the route [M]. Dropped. Record: `extensive_methods.md` "Chemistry, radiative transfer, temperature".

## Starspots and stellar UV

- **The papers' composite UV spectra** (Tsai et al. 2023 for WASP-39, Moses et al. 2011 for HD 189733). Not adopted:
  they are proxies too; one MUSCLES rule for every host. On HD 189733b the Moses file moved S/O by -0.01 sigma and a
  binned depth by 0.36 sigma at most [M]. Record: `records/retrieval_method_checks/model/uv_sensitivity/`.
- **Solar UV scaled by Teff for Sun-like hosts.** Used in an earlier design. Measured HST flux is 1.8-3.0 x that file
  at 125-300 nm; depth change up to 18.1 ppm on HD 209458b [M]. Replaced by the MUSCLES rule. Record: VR notes
  "Design records" (second campaign).
- **Unocculted-spot residual estimate.** At mean coverage the SO2 band moves under half its error on every planet;
  HD 189733b's H2S band moves -20 ppm against a 6 ppm error [M]. Kept HD 189733b with the shift stated. Not yet made
  for HAT-P-1b and WASP-80b. Record: `records/retrieval_method_checks/spots/starspots/`.
- **Unocculted spots put on the posteriors, with the cloud free.** Each row's spectrum is multiplied by the stellar factor
  (Rackham et al. 2018 eq. 1, PHOENIX); radius, offsets and power-law cloud adjust, with no new fit. "Typical" has a
  half-normal cover at the +1 sigma value of Rackham et al. 2019 for the spectral type and their spot temperature. "Broad"
  has a uniform cover of 0-50 % and a spot at 0.5-1.2 Teff. Shifts in posterior sigma [M,
  `records/retrieval_method_checks/reweighting/`; (u) unfinished run; +- where the error is above 0.1]:

  | Planet | S/O typical | C/O typical | O/H typical | ln B typical | S/O broad | ln B broad |
  |---|---|---|---|---|---|---|
  | WASP-15b | +0.01 | 0.00 | 0.00 | 0.0 | +0.03 | -0.9 |
  | HAT-P-30b (u) | +0.01 | -0.01 | +0.02 | 0.0 | -0.08 | -0.6 |
  | NGTS-2b (u) | 0.00 | -0.01 | 0.00 | 0.0 | 0.00 | -0.3 |
  | HAT-P-1b (u) | -0.03 | -0.04 | +0.06 | 0.0 | +0.33 | +0.4 |
  | WASP-166b | 0.00 | +0.09 | +0.06 | +0.1 | +0.02 | -1.8 |
  | TOI-1130b | +0.04 | +0.20 | +0.15 | -0.3 | -0.02 | -1.4 |
  | HAT-P-26b | +0.09 | +0.30 | +0.02 | -0.2 | +0.07 | -1.0 |
  | HD 209458b (u) | -0.05 | -0.20 | +0.25 | -0.3 | -0.82+-0.17 | -0.9 |
  | WASP-96b | -0.07 | +0.23 | +0.32 | -0.2 | -0.02 | -1.8 |
  | GJ 3470b | +0.16 | +0.17 | +0.07 | -0.6 | +0.17 | -2.6 |

  - HD 209458b's broad case is not resolved (too few rows fit once spots are added). WASP-96b with 5 % spots at 3900 K (Radica et
    al. 2026): O/H +1.4+-0.3, C/O +0.8, S/O -0.7+-0.5.
- **Spots on the four exposed planets, larger samples** (7,300 to 23,500 rows each, exact gas mixing, corrected or estimated spectra) [M,
  `spotcube.py`, `spotprior.py`, `spotsplit.py` in the same record]. "Own" is a cover set by the host's measured variability, with
  the amplitude-cover relation of Rackham et al. 2019.
  - **HD 189733b: spots are real, S/O holds, C/O moves by up to 0.7 sigma either way.** Fu et al. 2024 estimate that unocculted spots
    dim the star by about 2.7 and 1 percent at the two visits. Our fitted F444W offset, +69 [54, 85] ppm, has the sign and about the
    size their covers predict (+73 to +172 ppm). The run's rows do not
    reach the spotted solution (2 effective rows with typical spots), so 3408 new points were drawn around it, each with its own chemistry
    [M, `pmc.py`, `pmc_shift.py`, `hd189733b_spot_samples.txt`; three rounds, the last two agree within 0.02 in every median C/O]:

    | Spots | ln B | Effective points | C/O | O/H, x solar | S/O, x solar | Shift in sigma: C/O, O/H, S/O, Tirr |
    |---|---|---|---|---|---|---|
    | none | 0 | 265 | 0.19 [0.12, 0.28] | 4.7 [3.5, 7.1] | 4.2 [1.8, 8.1] | - |
    | typical of its type | -0.5 | 247 | 0.27 [0.16, 0.45] | 4.4 [3.1, 9.5] | 5.1 [1.8, 9.7] | +0.74, +0.15, +0.08, -0.56 |
    | broad (0-40 %, any temperature) | -2.1 | 370 | 0.21 [0.12, 0.31] | 5.1 [3.6, 8.2] | 4.2 [1.7, 8.2] | +0.16, +0.24, -0.06, -0.13 |
    | the covers of Fu et al. | -1.0 | 133 | 0.16 [0.09, 0.26] | 5.4 [3.8, 10.5] | 3.6 [1.2, 8.1] | -0.43, +0.54, -0.28, -0.62 |

    The errors of the shifts are 0.03-0.12. The data do not prefer any of the spot models. Verdict: no parameter moves by 1 sigma, the 84 % point of C/O stays
    at or below 0.45 in every case, and the paper states C/O with this range.
  - **WASP-107b: a star term may be needed** [I]; stated as a caveat, not fitted (next entries). Krishnamurthy et al. 2026 find a cover of 4.7 % at 980 K below the photosphere, 5.2 sigma, on the
    NIRISS visit we fit. No row of our stopped run, which was still searching, fits the corrected spectra (best chi-square 704 for 178
    bins). Those rows were drawn with no spots in the model, yet the best chi-square falls by 101 with that cover and temperature on
    every visit. The rows do not tell spots from bright regions: 4.3 % at 3125 K gains 114, 12 % at 4525 K (100 K above the star) 92 and
    4.3 % at 4825 K 104. The paper finds that adding faculae is disfavoured (delta ln Z -5.55). The rows are too few for a posterior with a star term. Part of the misfit left is the
    helium line (next entry) and a dip at 2-2.4 um that the paper also sees and calls possibly instrumental.
    - Least squares with new chemistry, from the 8 best rows of each case, without the helium bin (177 bins) [M, `bestfit.py`; one
      iteration, so not converged; the estimated spectra, close to the final ones]. Best chi-square, with NIRISS's 86 bins in brackets: 616 (389) without a
      star term, 482 (277) with cool spots at 3140 K, 352 (164) with bright regions at 5149 K (the star: 4425 K). The covers differ by visit, 0-17 %. The
      rows alone gave 625, 488 and 372, so new chemistry does not close the gap near them; a fit elsewhere in the prior is not excluded.
    - So the plain fit misses the NIRISS spectrum, which is now left out of the fit ("WASP-107b without its NIRISS spectrum"). Bright regions fit better than spots here, against the paper. Why is not
      known [I: the star's true spots and faculae, a model error in the water bands, or the reduction].
  - **WASP-39b (run unfinished): no spot term needed.** The host is quiet (0.06 % rms in NGTS, Ahrer et al. 2023). With its own cover S/O
    moves by -0.22+-0.05, C/O by +0.17 and O/H by +0.25 sigma. The spots typical of its
    spectral type are not resolved (3 effective rows). No cover improves the best chi-square by more than 2.
  - **HAT-P-12b (run unfinished): S/O holds, C/O does not.** With typical or own spots S/O moves by +0.1+-0.1 sigma and C/O by
    +0.9+-0.1 (0.37 to 0.57). The data do not ask for spots (ln B -0.8 and -1.7), so this is a limit on what C/O can be quoted to.
- **The helium line at 1.0833 um is in the NIRISS spectra and not in the model.** The bin 1.0806-1.0914 um against the
  posterior mean of each fit [M, `helium.py` in the same record]:

  | Planet | Data minus model, ppm | Sigma | Largest shift without the bin, sigma |
  |---|---|---|---|
  | WASP-107b | +238 +- 33 | +7.1 | not known: its rows do not fit |
  | HAT-P-12b (u) | +164 +- 66 | +2.5 | 0.06 |
  | WASP-39b (u) | +125 +- 55 | +2.3 | 0.06 |
  | WASP-166b | +48 +- 23 | +2.1 | 0.14 (O/H) |
  | WASP-96b | +148 +- 79 | +1.9 | 0.08 (Tirr) |
  | TOI-1130b | +19 +- 46 | +0.4 | 0.02 |

  - The four bins beside it average no excess. WASP-107b's escaping helium is published (2.395 % at the line, 36 sigma, Krishnamurthy et
    al. 2026). Barat et al. 2026 find none on TOI-1130b, as here. The excess on the other four is a hint each, not a detection.
  - Practice differs between papers: `extensive_methods.md` "Building the fit input" quotes them.
  - Decided by the maintainer: this one bin is left out of every fit. No finished run needs a rerun for it. The corrections of WASP-96b,
    WASP-166b and TOI-1130b leave it out by reweighting, tested on 2767 rows of WASP-166b (O/H +0.12 sigma, best chi-square 158.5 for
    159 bins to 153.7 for 158) [M, `correct.py`]. The five specs that fit NIRISS leave the bin out.
- **Faculae and the spot prior, on the samples of the table above.**
  - Faculae with the spots are disfavoured on GJ 3470b (ln B -3.6), WASP-39b (-4.3) and HD 189733b (-23).
- **A star term: decided by the maintainer.** No term in any fit, and no change to the reductions. A second fit with one for WASP-107b
  alone was proposed and not adopted: it would treat one planet unlike the other 14. The docs and the paper state that WASP-107b may
  need one (`extensive_methods.md` "Starspots").
  - Reductions: spot crossings are already masked in five light curves, and every other visit is screened. Unocculted
    spots leave no mark in a light curve.
  - No term, the size stated in the paper: WASP-15b, HAT-P-30b, NGTS-2b, WASP-166b, HD 209458b, TOI-1130b, HAT-P-26b,
    WASP-96b and HAT-P-1b (S/O within 0.1 sigma, C/O and O/H within about 0.3), GJ 3470b (S/O +0.16), WASP-39b (0.25), HAT-P-12b
    (S/O 0.1, C/O 0.9) and WASP-80b (typical spots: S/O +0.01, C/O +0.36, O/H -0.03, ln B -2.6; its paper: "virtually no impact").
  - Caveat stated instead: WASP-107b (above), whose NIRISS spectrum, the one that asks for a star term, is not fitted. For HD 189733b the paper states the size: C/O -0.4 to +0.7 sigma, O/H up to +0.6, Tirr -0.6, S/O -0.3.
  - If it is taken up again: about 16-27 GPU-hours a fit [E, from the main runs]. The spec keys exist (`stellar_contamination`).
  - Published practice: no JWST population study fits a spot term. Single-planet papers that tested one on our sample found
    no need for it on HAT-P-26b, HAT-P-30b, WASP-80b and GJ 3470b (`extensive_methods.md` "Starspots").
- **Another stellar UV spectrum on the posteriors.** 1056 rows per planet (5982 on HD 209458b, 13002 on WASP-39b) solved
  again with other MUSCLES stars, the published composites, and the UV raised or lowered (10 x below 122 nm, 3 x to 170,
  2.5 x to 230, 1.5 x to 320 nm). Shifts in posterior sigma [M, `records/retrieval_method_checks/reweighting/`]:
  - S/O: at most 0.16 on HD 189733b, WASP-15b, HAT-P-26b, WASP-96b, TOI-1130b, HAT-P-30b, WASP-166b, HD 209458b and
    NGTS-2b. Kzz: at most 0.3.
  - O/H: -0.36 on WASP-15b, -0.22 on HAT-P-30b and +0.22 on NGTS-2b between HD 149026 and WASP-17, a near tie in Teff;
    -0.19 to +0.37 on HD 209458b.
  - GJ 3470b (unfinished), with GJ 649 or GJ 176 in place of GJ 15A: S/O +0.13 and +0.21, Kzz -0.23 and -0.42, O/H +0.16.
  - WASP-39b (older run): S/O +0.29+-0.10 with WASP-77A, +0.28+-0.13 with the Tsai et al. 2023 composite, 0.0 with the UV
    raised and -0.85+-0.08 with it lowered (ln B -1.9); Tirr up to +0.7. At fixed parameters SO2 falls by 0.7-1.0 dex,
    and the fit makes up for it.
  - HAT-P-12b (unfinished, placeholder): S/O about +0.25 with HD 40307 or a lowered UV.
  - Cold and warm solves of the changed UV agree (ln L within 0.03). 2-10 % of the weight does not certify under a
    raised UV, and 30 % on HAT-P-12b.
  - Verdict: the rule stands and no run is repeated for the UV. State about 0.3 sigma on WASP-39b's S/O and 0.2 on
    GJ 3470b's. HAT-P-1b: S/O at most 0.08, O/H up to +0.19, Kzz 0.18. Not tested yet: WASP-80b, WASP-107b.
- **A HAT-P-26 companion correction.** Not adopted: the candidate is unconfirmed and no paper corrects for it. Stated
  as a limitation. Record: `extensive_methods.md` "Notes on single visits".

## Clouds, mass and extreme sulfur in the finished runs

- **Fixing the mass in the finished runs.** Each posterior is cut to the published mass [M,
  `records/retrieval_method_checks/reweighting/`]. O/H, C/O, S/O and Kzz move by at most 0.14 sigma and their widths by
  at most 12 % on WASP-96b, HD 189733b, WASP-15b, HAT-P-26b, TOI-1130b, WASP-166b and GJ 3470b, and on the unfinished
  HAT-P-1b, HAT-P-30b and NGTS-2b. Verdict: the sampled mass costs
  little and settles the mass question there. WASP-39b, the planet the Fisher test flags, waits for its final run (the
  older one has a fixed mass).
- **Weight at extreme sulfur.** S/H above 300 x solar holds at most 0.2 % of the weight on WASP-96b, HD 189733b,
  WASP-15b, WASP-166b, HAT-P-26b and WASP-39b, and none is above 1000 x [M]. TOI-1130b has 12 % above 300 x and 4 % above
  1000 x, because its S/O fills the whole prior: it is not a measurement. Its middle layer is at least 60 % H2 in 97 % of
  the weight. GJ 3470b has 18 % above 300 x and 4 % above 1000 x: its metallicity piles up at the 300 x prior top (42 % of the
  weight in the last 5 % of the prior), and its S/O is 0.05-2.2 x solar (68 %). Unfinished runs: HAT-P-12b 7 %, HAT-P-30b
  1.5 %, the others under 1 % above 300 x. Verdict: only TOI-1130b and GJ 3470b reach that corner.
- **GJ 3470b's metallicity pile-up: a real signal, but a soft lower limit** (its rows before the end check) [M,
  `records/retrieval_method_checks/reweighting/`, `gj3470b_fakes.py`]. O/H is 166 [66, 250] x solar, above 21 x at 95 %, with 7.2 times
  the prior's weight at the 300 x top. The finished run, corrected, gives 169 [69, 253] x and total metals above 25 x (95 %).
  - Signal: a flat line per detector gives chi-square 105 for 71 bins, the best model 44 (TOI-1130b: 174 against 153).
  - The best ln L falls by only 1.6 at 5.5-15 x solar and by 2.8 at 0.7-2 x.
  - Fakes: a true O/H of 10 x piles up as strongly as the data in 10 % of the draws, 41 x in 15 %, 72 x in 41 % and 261 x in 81 %.
    With a true 10 x, the 95 % lower bound comes out above 21 x in 6 of 30. The 16-84 % range holds the truth in 69 % of 195 usable fakes.
  - Verdict: quote it as "probably above about 20 x solar", never as a value.
- **Pile-up at the cloud-slope limit of 6.** Weight above 5: WASP-96b 0.60, HD 189733b 0.20, WASP-15b 0.18, HAT-P-26b
  0.14, TOI-1130b 0.09, WASP-39b (older run) 0.001; unfinished: NGTS-2b 0.21, HAT-P-30b 0.16, HD 209458b 0.15, WASP-166b
  0.05 [M]. A flat posterior gives 0.17, so only WASP-96b piles up.
- **All priors checked before the new fits.** The 15 run files have the same priors, and no change is recommended. Weight at the prior edges in the ten corrected posteriors [M,
  vulcan-retrieval `output/survey/*_corrected/run/nautilus_posterior.npz`]:
  - O/H above 150 x solar holds 6.7 times the prior's weight on GJ 3470b and 3.6 on TOI-1130b, and less than the prior's on the other eight. Both are lower limits at most (entries on each planet in this section).
  - C/O below 0.1 holds 5.2 times the prior's weight on HAT-P-30b and 2.9 on TOI-1130b, so upper limits; at most 1.9 on the others. A check reports the same for HD 209458b, from its unfinished run [I].
  - To look at in the new fits: HD 209458b's Kzz at the 1e7 floor. WASP-107b's MIRI offset is looked at: its 600 ppm limit does not matter ("WASP-107b without its NIRISS spectrum"). An upper limit on S/O is quoted with the prior's lower edge (0.01 x solar), since it depends on it.
- **A slope limit of 12, with the cloud integrated over.** S/O moves by at most 0.1 sigma on HD 189733b, WASP-15b,
  HAT-P-26b, TOI-1130b, WASP-166b, WASP-39b (older run), and the unfinished HD 209458b and GJ 3470b [M,
  `records/retrieval_method_checks/reweighting/`]. WASP-96b: O/H +0.29, S/O -0.25. Unfinished HAT-P-1b: S/O +0.26, C/O +0.17;
  NGTS-2b: S/O +0.19, C/O +0.17; HAT-P-30b: not resolved (10 effective rows). ln B is -0.7 to +0.9, so no run prefers the
  wider prior. Verdict: state WASP-96b's shifts, and about 0.2 sigma on the G395H-only planets.
  - WASP-96b's shifts checked against the saved output [M, `wasp96b_all_nautilus_cloud_spots.json`, 259 effective rows]: O/H +0.288+-0.060,
    S/O -0.245+-0.047, Tirr -0.251+-0.039, C/O -0.083+-0.043, Kzz -0.041+-0.028. They are on its old NIRISS spectrum. On the new one it still
    piles up: 0.56 of the weight is above 5, against 0.60 [M, its corrected posterior].
  - Decided by the maintainer: every planet has the same priors, 12 for all 15 in the full rerun, with no rerun of WASP-96b for it alone. All
    15 run files hold 12, and a launch is refused while any of them differs (vulcan-retrieval `tools/submit.py`, `SURVEY_CLOUD`).
  - A finished run can be moved to 12 without new chemistry: the cloud enters only the spectrum, so each saved column's spectrum is computed at slopes
    up to 12 and its weight is the integral over them. What it cannot add is a chemistry state that fits only with a steep cloud: the effective
    rows show that. Effective rows before and after, at 1056 drawn rows or fewer [M, `*_cloud_spots.json`, "slope to 12"]:
    WASP-15b 365, 360; HAT-P-26b 356, 332; HD 189733b 386, 373; WASP-166b 388, 387; TOI-1130b 345, 320; GJ 3470b 345, 351; WASP-96b 396, 259; HAT-P-1b
    (unfinished rows) 181, 125; NGTS-2b 338, 139; HAT-P-30b 349, 10. So eight finished runs can be moved, NGTS-2b at a loss, and HAT-P-30b
    needs more rows or a new fit. WASP-80b is not tested; it is fitted again anyway. Together with the other corrections the loss is larger [E].
  - Cost of the current runs [M, the queue's wall times, GPU-hours, both jobs]: TOI-1130b 16.0, WASP-96b 17.7, GJ 3470b 18.2, HD 189733b 19.3,
    HAT-P-30b 19.7, HAT-P-1b 20.0, WASP-15b 20.3, NGTS-2b 20.6, HAT-P-26b 21.0, WASP-166b 21.0, WASP-80b 25.7: 219.5 for eleven. HD 209458b
    (34.4), WASP-39b (32.4) and HAT-P-12b (32.4) reached their time limits twice, unfinished, with 499, 7 and 20 of 3000 effective samples. All three had
    ended exploration; HD 209458b had filled all 48 shells again, WASP-39b 35 of 53 and HAT-P-12b 31 of 47 [M, the checkpoints], and the last two
    wrote no posterior. To finish each from its saved state [E, from the shells' weights and the hours a batch took]: 13-25, 10-50 and 20-60.
  - HD 209458b's cold check at the end failed: 19.3 % of the posterior weight did not certify from a cold start, against a limit of 15 % and at most
    5.3 % on the eleven finished runs [M, `spot_check.json`]. So it is not reportable as it stands. Cause: a cold start is too slow for these rows,
    and the run's own columns hold. The lost rows sit low in Kzz (median 1.3e7 cm2/s, 99 % below 3e7; the prior starts at 1e7). There, trace gases
    near the layer where photochemistry sets in keep the solver's step short, so a cold start uses up its steps before it is steady. Evidence [M,
    `records/retrieval_method_checks/starts/hd209458b_end_check/`]: 12 of the check's rows (5 lost, 4 certified away from the run's
    value, 3 at it), started cold and solved for 20,000 steps with convergence limits at least ten times stricter, were still changing (`long_cold.log`), with ln L
    3 to 31 below the run's own column in 11 of 12. Continued with the solver's absolute error floor raised to 1e4 cm-3, so that trace gases no
    longer set the step, all 12 came to within 0.32 in ln L of the run's own column (`own.log`). Started cold with
    that floor, all 24 rows tried certified, 16 lost ones among them (`cold_atol.log`).
  - Test of that floor for the check's second solve only (30,000 steps, cold starts, ln L against the run's own column) [M, `big.log`, `two.log` in the same folder]:

    | Planet | Rows the check had lost, now certified | Rows certified in its second solve, certified again | Mean ln L difference of both | Largest |
    | --- | --- | --- | --- | --- |
    | HD 209458b | 83 of 84 | 17 of 18 | -0.09 | 0.90 |
    | HAT-P-1b | 30 of 30 | 8 of 8 | +0.05 | 0.65 |
    | WASP-15b | 10 of 10 | 8 of 8 | +0.01 | 0.17 |

    No trend toward low Kzz: on HD 209458b the mean is -0.06 in the lowest quarter in Kzz and -0.17 in the highest. Its check would lose about 1 % of the weight in place of
    19.3 %, with a judged shift near 0.03 sigma against the limit of 0.125 [E, `judged_shift.log`]. The floor does not belong in the first solve or in a run: of 18 rows
    of HD 209458b that certify without it, 4 moved by 1.1 to 2.5 in ln L. Adopted for the second solve alone (the maintainer decided; VR notes "Warm starts").
  - A certified cold row can also stop too early: 29 of the 1064 rows certified by the check's first solve and 36 of the 133 certified by its second are more
    than 1 in ln L from the run's own value, all but one below it, and 9 in 10 of them at Kzz below 4e7 cm2/s [M, the check's saved rows]. The three such
    rows tried with the raised floor came back to the run's value, within the offset between the two machines (`cold_atol.log`) [M].
  - All 15 again, UV cross sections at room temperature: 400-520 [E: the 219.5 above, and 45-75 for each of the four not finished], up to a tenth more for
    the finer photolysis grid (a guess, not timed). With hot cross sections it would be 440-700 (all eight gases take 1.26 times the CPU time a row [M]).
    The 11 NIRCam visits were to be reduced again with the row median first, estimated at 48.5 h one after another (Stage 5 with up to 32 fits at a time), 9 h of it
    Stages 1-4 and 39.5 h Stage 5 (17.5 h survey grid, 22 h published grid) [M, the last wall time of each step in their `stage_log.jsonl`; the
    downloads and white-light fits come on top].
- **TOI-1130b's pile-ups at the prior edges: not an error, too little signal.** O/H piles up at the 300 x solar ceiling
  (weight above 150 x is 3.3 times the prior's), C/O at the 0.025 floor (below 0.1: 3.2 times), and S/O and Kzz are nearly flat
  [M, `records/retrieval_method_checks/reweighting/`, `toi1130b_fakes.py`; the run's saved rows, reweighted].
  - Signal: a flat line per detector gives chi-square 174 for 159 bins, the best model 153; WASP-166b's flat line gives 820
    against 157. The best ln L in eight equal steps of log O/H from 0.1 to 300 x solar differs by at most 1.4.
  - Fakes: spectra of known rows with the real errors, 60 noise draws each. True O/H of 1.1, 3.6 and 10.8 x solar piles up at
    the ceiling at least as strongly as the data in 43-49 % of the usable draws; 32 and 57 x solar in 9 and 22 %. Over 261 of 400
    random fakes with an effective sample above 25 the 16-84 % O/H range holds the truth in 67 %. The C/O pile-up of the data is
    matched in 9-12 % of fakes with true C/O 0.3-0.6 (two seeds), so it is a hint at most. The fakes and the fit share one forward
    model, so an error in it would not show.
  - Causes: the high-O/H side fits under almost any cloud, the low side only with the right haze (pile-up 5.2 with a weak
    cloud, 1.2 with a strong one). The 4.3 um CO2 bump (58 +- 23 ppm) with no clear CO drives both edges: without 4.2-5.1 um
    they fall to 1.5 and 1.4 (effective sample 87). No single bin does, nor the offsets (held at 0: 5.2 and 2.4).
  - SO2: Barat et al. 2026 claim 3.6 sigma (their delta chi-square 14). Depth at 3.98-4.12 um over its sides: 41 +- 27 ppm ours,
    40 +- 25 theirs with their inflated errors. In our model SO2 at 1e-4 gains 2 d ln L of 1.5 on our spectrum, 2.8 on theirs with
    inflated errors and 5.3 without, over 200 rows (a lower bound on the best fit). No conflict with our low S/O; how they reach 3.6 is
    not reproduced.
  - Their fit: H2O and CO2 "pushed towards their upper bounds" in the free retrieval and C/O piles up low (their Figure C11). Their
    metallicity is narrower, 63 [32, 158] x solar; they also fit data below 1.02 um and a haze slope to about 12 [I: the reason].
  - Decided: keep the run, no refit and no wider metallicity prior. Report C/O below about 0.8 (95 %) and O/H, S/O and Kzz as
    unconstrained (the drawing rule: `extensive_methods.md` "Reporting"). The 95 % lower bound on O/H is 0.9 x solar, set by the prior as much as by the data.
- **S/O without the Mie cloud, power-law cloud free.** WASP-39b (older run): S/O +0.19+-0.05, O/H -0.15, ln B -0.1, so its
  sulfur does not rest on the Mie cloud [M]. HD 209458b (unfinished run): ln B -82, so the MIRI data need the Mie cloud
  and it has no answer without one.
- **The Mie cloud's mineral.** Mg2SiO4 against MgSiO3 on 400 saved models per planet, at fixed chemistry, temperature and power-law cloud, with the Mie
  cloud's amount and size, the radius and the offsets free. Decided: MgSiO3 for all five MIRI planets. The table of shifts is in `extensive_methods.md` "Clouds"
  [M, `records/retrieval_method_checks/cloud_mineral/`].
  - Only HD 209458b cares: MgSiO3 fits it better (ln B 4.9) and moves C/O by -0.56 and S/O by -0.50+-0.14 sigma, on 89 effective samples of an unfinished run. The depth
    rises by 85-127 ppm (up to 2 sigma) at 8.1-9.1 um.
  - The published MIRI spectrum of Chubb et al. 2026 out to 12 um in place of ours gives the same preference (ln B 4.0), so it comes from neither our reduction nor our 10 um
    cut. Their fit to all data prefers Mg2SiO4; it differs from ours in the HST data, free chemistry, the cloud's height and the optical constants, and which of these matters
    is not tested.
  - WASP-107b: no answer, its saved models are not a settled posterior (best chi-square 705 for 178 bins).
- **The MIRI sky bias alone, cloud free** ("MIRI sky light under the trace"), in sigma [E,
  `records/retrieval_method_checks/reweighting/`]: WASP-39b (older run, published MIRI depths) S/O +0.09, C/O +0.36, O/H
  +0.14, Kzz +0.23, and ln L rises by 7; HAT-P-12b (unfinished) S/O +0.31, C/O +0.22, ln L falls by 1.7; HD 209458b at most
  0.13; WASP-80b (cloud fixed) S/O +0.28, O/H -0.26. With the other corrections: "What the corrected code and spectra do to
  the runs". Until the rebuilt spectra are fitted, the MIRI planets' results are provisional.
- **The MIRI 6.75-7.00 um bin with only the bad row masked.** S/O moves by -0.26 sigma on HD 209458b (1.6 to
  1.2 x solar), 0.00 on WASP-39b (older run), and under 0.1 on HAT-P-12b and WASP-80b; WASP-107b about -0.2, a linear
  estimate [M/E, unfinished runs]. Verdict: no rerun for this bin alone.

- **Adding the Hubble WFC3 spectra of Tsiaras et al. 2018** (1.11-1.64 um, 17 or 18 bins, one pipeline) to the six planets without NIRISS data
  that have one, with a free +-600 ppm offset. A test only: no run file has them. The saved rows are reweighted, with the spectrum of each on the WFC3 bins [M,
  `records/retrieval_method_checks/hubble_wfc3/`: `result.txt`, scripts, and the spectra as the authors give them].

  | Planet | O/H | C/O | S/O | Kzz | Width O/H, C/O, S/O | Effective rows |
  |---|---|---|---|---|---|---|
  | HAT-P-1b | +0.47 | -0.39 | -0.33 | +0.02 | x1.49, x1.15, x1.13 | 1948, 572 |
  | GJ 3470b | +0.07 | +0.06 | +0.40 | +0.09 | x0.93, x0.96, x0.98 | 1098, 629 |
  | HAT-P-26b | -0.37 | -0.51 | +0.07 | +0.14 | x1.03, x0.90, x1.04 | 1262, 123 |
  | HD 189733b | +0.36 | -0.47 | -0.28 | +0.15 | x1.90, x1.51, x0.91 | 1139, 57 |
  | WASP-80b (to be fitted again) | +0.38 | +0.49 | -0.03 | +0.20 | x0.92, x0.57, x0.77 | 906, 36 |
  | HD 209458b (unfinished) | -0.34 | +1.15 | -0.28 | -0.17 | x0.84, x1.07, x1.59 | 515, 21 |

  - Shifts are in posterior sigma. Only HAT-P-1b and GJ 3470b keep the 500 effective rows of the rule below; the other four need a fit for a number.
  - Expected gain, from WFC3 data simulated with the published errors: median widths of O/H, C/O and S/O x0.88 to x1.08, except WASP-80b (C/O x0.73, S/O x0.80).
    Simulations left with under 50 effective rows are not counted, so this is a little too mild where Hubble pulls hard.
  - No conflict: the WFC3 chi-square under the JWST posterior is as expected on all six (20-82 % of simulations are above it).
  - Verdict: little gain, not added.
- **WASP-107b's three high MIRI bins** [M, `records/retrieval_method_checks/extra_gases/`; a log beside each script]. The survey fit's certificate warns of its MIRI chi-square, 50.8 for
  20 bins (p 1.7e-4). The bins at 6.62, 7.62 and 7.88 um lie 390, 181 and 241 ppm above the best row, 2.6 to 3.6 errors.
  - Verdict: the 6.62 um bin has the shape and strength of CS2, though the chemistry makes far too little of it. The 7.62 and 7.88 um bins are not settled. A top to the silicate cloud near 0.1 mbar, one more parameter, is the only possible change found that helps, and it leaves about 200 ppm in each,
    which noise makes in 1 to 3 % of cases. A second MIRI LRS transit is what is missing: there is one. Proposed, not decided: the common model stays as it is for all five MIRI planets, and the shift below is stated as this planet's systematic. The new fit will carry the same warning [I].
  - *Not the reduction.* The three reductions of Dyrek et al. 2024 and that of Welbanks et al. 2024 have the same bins high, by 357 to 437, 217 to 372 and 190 to 253 ppm (`published_miri.log`). 22 other choices of
    columns, rows, baseline, ramp and halves of our visit keep the mean excess of the three at 255 to 325 ppm (scripts not kept). On the other four MIRI planets the 7.6-7.9 um bins lie within 1.5 errors of the free-gas model.
  - *How it was tested.* A free-gas model (petitRADTRANS, one amount a gas, one temperature) is fitted to all five detectors, 121 bins, with MIRI's errors and their correlation from 400 simulated light curves (`band_shapes.py`). "Added" counts parameters. "Noise share" is
    the share of the simulated noise spectra with at least MIRI's chi-square, and the share with any two neighbouring high bins as strong as what is left at 7.62 and 7.88 um (`leftover.py`):

    | Fit | Added | Chi-square | F322W2 (17) | NRS1 (30) | F444W (24) | NRS2 (30) | MIRI (20) | Noise share |
    |---|---|---|---|---|---|---|---|---|
    | survey's kind of model, mixed enstatite | 0 | 162.0 | 20.2 | 35.1 | 24.8 | 44.4 | 37.6 | 0.5 %, 0.8 % |
    | + CS2, 10^-5.63 | 1 | 134.5 | 18.9 | 35.4 | 18.4 | 33.6 | 28.2 | 5 %, none |
    | + CS2, enstatite with a cloud top | 2 | 123.9 | 18.8 | 34.5 | 19.6 | 32.8 | 18.2 | 45 %, 0.8 % |
    | + CS2, enstatite in a layer | 3 | 121.9 | 19.4 | 34.6 | 18.7 | 32.8 | 16.4 | 57 %, 2 % |
    | + CS2, a free Gaussian band for enstatite | 2 | 119.8 | 19.0 | 34.5 | 17.7 | 33.9 | 14.7 | 70 %, 12 % |
    | enstatite with a cloud top, no CS2 | 1 | 153.1 | 19.9 | 34.2 | 26.1 | 43.6 | 29.4 | 3 %, 5 % |

  - *The cloud top.* It lies at 0.11 mbar (10^-3.95 bar), from three starts, and gains 10.6. A second script, written without sight of the first and with a softer edge, puts it at 0.17 mbar and gains 8.9; without the two bins the gain is 3.4. A base besides, so that the cloud is a layer at 0.12 to 0.26 mbar,
    gains 2.0 more. A base alone gains nothing. The cloud would hold a few per cent of the silicon of a gas of 10 times solar metals. Why it helps [I]: below its top the cloud is opaque over most of its band, so the band is flat and its wings at 7.6-7.9 um count for more. The other four MIRI planets gain nothing from a top (at most 0.2, `cloud_top_others.log`).
    The free Gaussian that fits best has its centre at 8.68 um and a sigma of 1.21 um. Welbanks et al. 2024 (arXiv:2405.11018) needed the same one in their free fits of this visit, centre 8.2 (+0.7, -0.6) um and width 1.17 um, and found no silicate that makes it. Different clouds on the two halves of the limb
    gain 8.7 for four parameters.
  - *CS2.* It absorbs at 4.6 and 6.6 um, and each side asks for the same amount alone: 10^-5.51 without MIRI (gain 18.7), 10^-5.43 without F444W and NRS2 (gain 13.2, nearly all from the 6.62 um bin). With 18 gases tried, the first is about 3.6 sigma [E]. That is about 1 % of the planet's sulfur.
    Against it: the survey fit has the gas in it, and its chemistry makes 10^-9.9, 10^-9.3 and 10^-8.4 at 10, 1 and 0.1 mbar (`gases_in_fits.log`); arXiv:2604.13168 reports CS2 on WASP-80b and none on WASP-107b, and puts that down to the planet's low CH4 (10^-6.5 here too).
    For it: a newer network makes over 10^7 times more CS2 on a WASP-107b rich in CH4 than the 2022 one (arXiv:2505.12152). None of the four papers on this planet's spectrum names it. So the shape is measured and CS2 the only gas tried that has it; that the gas is there is not proven [I].
  - *Each CS2 band hidden from the fit in turn* [M, `records/retrieval_method_checks/hidden_bands/two_bands/`; the marks were written first, `criteria.txt`]. The free-gas model above is sampled (emulator, then weighted with the true model) without the bins of one band, with and without CS2.
    The score is ln p(hidden bins | the rest) with CS2 minus without; 3 was the mark.

    | Model | 6.25-7.00 um hidden | 4.47-4.86 um hidden (F444W, NRS2 alone) | log10 CS2 from the rest, each way |
    |---|---|---|---|
    | WASP-107b, enstatite | 4.1 | 7.6 (2.5, 4.9) | -5.45, -6.04 |
    | WASP-107b, enstatite with a cloud top | 4.6 | 8.5 (3.1, 6.4) | -5.39, -5.70 |
    | WASP-107b, free Gaussian band | 4.1 | 8.1 (2.8, 5.7) | -5.45, -5.95 |
    | WASP-80b, enstatite | 6.4 | 12.0 (5 effective samples) | -2.05, -1.36 |

    Verdict by the marks: not settled. The two amounts had to agree within 0.5 dex and miss it with two clouds (0.59, 0.50; each amount is uncertain by about 0.3), and of the published NIRCam and NIRSpec spectra one of three scores under 3 (2.3, 2.7). That mark also refuses 23 to 28 % of fake planets that hold CS2.
    None of 1,000 fakes without CS2 passes both bands (under 0.30 % at 95 %), and 65 to 80 of 100 with it do. Without the 6.62 um bin the MIRI score is 0.0 to 0.7. On the published spectra's own 0.15 um bins it does not rest on one bin: 12.9, 8.5, 5.6 and 19.6, and 4.2, 3.1, 1.3 and 6.4
    without the strongest bin (published errors, emulator only; with errors 1.4 times larger the last four are 2.3, 1.5, 0.4 and 3.6). An independent script gives the same scores. WASP-80b's CS2 is published (arXiv:2604.13168), so that row tests the method; its MIRI score too rests on the 6.62 um bin (1.0 without it), and its two amounts differ by 0.7 dex. Three control planets show none: HD 209458b -0.2 and 0.0, HAT-P-12b -0.2 and -0.1, WASP-39b -0.1 and -0.1 (ln B of all bins -0.6 on each).
  - *Not the answer.* Without CS2, 26 gases: only CS (17.3) and H2O2 (22.2) fill the 7.6-7.9 um pair, CS with 7 times all the sulfur and H2O2 with 10^-6.3 where the chemistry makes 10^-20 (`extra_gas.py`; 14 of the gases by a script not kept). Beside CS2, the gain over 134.5: a hot layer on top 3.1, a cool one 3.1, spots of 3500 K on
    each visit 2.9 (four parameters). Three changes fit as well as the cloud top and cannot be true: gas or SO2 bands of 980 to 1080 K on MIRI alone over gas at 420 to 460 K (15.1 and 14.3), and solid sulfur, S8 (14.1), which needs 10 times the planet's sulfur or more. Of 74 published condensates mixed through the atmosphere and their
    2,701 pairs, no possible one comes near the free band (`cloud_materials.log`: MIRI's chi-square is 16.7 for the band, 34.5 for enstatite, 23.4 for ZnS, which would need 20 to 35 times the planet's zinc [E]).
  - *Gases one at a time*, an earlier round with the survey's own MIRI errors and without NRS2, chi-square 125.0 at the start (`extra_gas.py`). Gain, with the log10 mixing ratio:

    | Gas | WASP-107b | WASP-80b | HD 209458b | WASP-39b | HAT-P-12b |
    |---|---|---|---|---|---|
    | CS2 | 16.9 (-5.5) | 42.4 (-2.3) | 0 | 0 | 0 |
    | CS | 17.3 (-2.5) | 0 | 0 | 0 | 0.8 |
    | H2O2 | 22.2 (-6.3) | 0 | 0 | 0 | 1.5 (-6.3) |
    | CS2 and CS | 32.9 (-5.8, -2.2) | 42.4 (-2.3, none) | 0 | 0 | 0.8 |
    | CS2 and H2O2 | 38.1 (-6.1, -6.0) | 43.2 (-2.2, -3.3) | 0 | 0 | 1.5 |

    On WASP-107b the other nine (H2CO, SO, SH, OCS, C2H2, N2O, NO, C2H4, CH3) gain at most 1.0 each. On WASP-80b CH3 gains 17.6 (at 10^-3.0), H2CO 8.6, C2H2 5.6 and C2H4 2.8, and that planet's survey fit makes 10^-5.7 to 10^-4.9 of CS2. A free band for enstatite gains at most 3.6 on the other four planets.
  - *What it does to the survey fit*, a rough linear estimate from its rows (`shift_survey_fit.log`). With neither feature in the data O/H would be 0 to 50 % higher (0 to 2.3 of its errors) and S/O 10 to 35 % lower (0.2 to 1.1). The range covers a top or a layer and
    three sets of MIRI errors: the finished fit's, the new fit's (only 39 effective rows) and the simulated ones. CS2 alone gives +0.2 to +1.1 and -0.7 to -0.9. C/O moves by at most 0.5 and Kzz by at most 1.1. A real number needs a survey fit with both terms.
  - *The warning itself is overstated.* Pure noise put through the survey's own MIRI errors for this visit gives a chi-square of 33 on average for 19 degrees of freedom, and 31.5 with the new fit's: the errors of the bins below 6.25 um (49 to 68 ppm) are about half the scatter of the simulated ones.
  - Limits: one amount and one temperature for the whole column, best fits and not evidences; the two count effects' own errors are left out (at most 1.9 in MIRI's chi-square); NRS2 has a free slope (5.8 in the first row, nothing in CS2's gain); the CS2 table has no hot bands. The 7.62 and 7.88 um excess leans on three detector columns.
- **Sulfur gases hidden from the full chemistry, on every planet** [M, `records/retrieval_method_checks/hidden_bands/survey/`]. Each planet's saved survey-fit rows are weighted by the bins outside a gas's band alone, with the gas and with it taken out of the spectra; the score is as in the CS2 test above.
  Bands fixed beforehand: SO2 3.93-4.16 and 7.0-8.0 um, H2S 3.50-3.93 um, CS2 4.45-4.90 and 6.25-7.0 um. Provisional until all 15 fits are final.
  - *SO2*: positive on 14 of 15 planets. On the 11 where it is weak (all but WASP-107b, WASP-39b, HAT-P-26b and HD 209458b) the sum is 5.1 where the chemistry expects 8 (3 to 15); 7 in 10,000 sums of SO2-free fakes are as high. The same feature moved to 40 other wavelengths of the real spectra
    sums to 2.0 at best, and mostly below 0. Verdict: a hint. Without WASP-166b and HAT-P-1b as well it is 3.7 (3 in 1,000).
  - *A flaw of the instrument?* A common bump fitted at 4.05 um is 63 ± 15 ppm (0.5 % of the depth) on six NIRSpec G395H planets and 28 ± 16 ppm on three NIRCam ones (`bump.log`). The SO2 shape, a CO2 shape and a line fitted to published spectra of planets not in the survey (`controls.py`): L 98-59 c -36 ± 25 and
    -21 ± 24 ppm (two visits), GJ 341b (NIRCam) 6 ± 11, KELT-7b 1 ± 26 (0.0 ± 0.3 % of its depth), WASP-17b 12 ± 63, WASP-94Ab -80 ± 40. So a bump of the same ppm in every spectrum is ruled out, and one of the same share of the depth is unlikely; KELT-7b alone, the one hot planet where no SO2 is expected, excludes the second by only 1.5 errors [E].
  - *New planets* (`new_giant.py`, `hot_control.py`; the marks were written before their fits ended). TrES-4b, 117 draws of its fit solved again: the chemistry makes no visible SO2 there (under 1 ppm), so its score is 0.0 and it says nothing about the prediction. As a hot control it is clean but loose:
    a bump of SO2's shape is 5 ± 53 ppm (0.05 ± 0.53 % of the depth). The verdict by the marks waits for HAT-P-11b and LTT 9779b.
  - *What it does not show*: on the weak planets the strength does not follow the prediction planet by planet (six G395H planets: slope -0.05 ± 0.63 in an outside review's fit); the errors are too large to tell. The rows come from fits that saw the hidden bins. Five of the 11 have a published SO2 detection or hint; without them the sum is 2.0.
  - *H2S*: only HD 189733b (2.4). Without it the sum is 0.7. Bands chosen from the model's own largest changes gave 7.8, which is why they are now fixed beforehand.
  - *CS2*: the chemistry makes a visible amount only on WASP-80b, where the hidden bins agree (16, few effective rows). On WASP-107b it changes the spectrum by 22 ppm at most.
  - *A gas missing from the chemistry*: 26 gases added one at a time to the rows (`stack.py`). Only CS2 on WASP-107b stands out (ln B 24, one effective row, so the size means little). An extra SO2 on WASP-39b (4.4) came from rows of a fit to older spectra; 40 draws of the current fit solved again give -0.9
    (`fresh_wasp39b.log`). The same on HD 209458b (37 of 40 solved to tolerance, `fresh_hd209458b.log`): nothing is missing (best NH 0.6, as high in 45 % of fakes; CS2 -1.6), and taking SO2 out changes nothing (0.1). GJ 3470b (4 effective rows) and HD 189733b (13) are not settled by this.

## What the corrected code and spectra do to the runs

- **Corrected posteriors.** A finished run is corrected by reweighting its saved rows: each row gets its spectrum again from its
  saved chemistry with the released code (vulcan-forward 0.42.0), and its likelihood with the corrected spectra (those of 22 December, before the full rerun; "final" in this section means these). The values are in the
  vulcan-retrieval notes, "Survey: corrected posteriors"; the runs' own files are unchanged [M, `correct.py`, `exact_spectra.py`,
  `hfit.py` in `records/retrieval_method_checks/reweighting/`; an outside review found the weights right].
  - **The rule, one for all 15** (fixed before any final result). The corrected posterior is kept when its effective rows
    are at least 500 and at least 20 % of what the same rows had before, the Pareto shape k of the largest weight ratios is at most
    0.7 (Vehtari et al. 2024; those ratios are Pareto-smoothed), and none of O/H, C/O, S/O and Kzz moves by more than 1 sigma. A
    planet that fails any of these is fitted again with the same priors, settings and one seed.
  - Limit: rows can't show a region the run never sampled.
  - Not in these numbers: the photolysis grid, which is the runs' own (2 nm above 240 nm). Starting the 2 nm bins at 360 nm instead
    moves the finished runs by at most 0.1 sigma [M, `gridshift.py`]. WASP-80b is the exception (S/O -0.38 ± 0.17), and
    is refitted. The UV cross sections are at room temperature for every gas (decided by the maintainer); what hot ones would do: "The rule with hot UV cross
    sections as well", below.

  | Planet | S/O | C/O | O/H | Kzz | Largest width change | Effective rows, before and after | k | Verdict |
  |---|---|---|---|---|---|---|---|---|
  | WASP-96b | -0.04 | -0.15 | -0.12 | -0.04 | C/O x1.06 | 2797, 2522 | 0.50 | kept |
  | WASP-166b | -0.11 | -0.28 | +0.07 | +0.03 | C/O x1.05 | 2542, 1658 | 0.48 | kept |
  | TOI-1130b | 0.00 | +0.01 | +0.04 | 0.00 | O/H x1.01 | 2118, 2035 | 0.51 | kept |
  | HD 189733b | -0.09 | -0.25 | +0.20 | +0.11 | O/H x1.41, S/O x1.38 | 3815, 2108 | 0.58 | kept |
  | HAT-P-26b | -0.02 | -0.15 | -0.02 | -0.01 | C/O x1.07 | 1813, 1190 | 0.58 | kept |
  | WASP-15b | +0.02 | -0.08 | -0.11 | -0.01 | C/O x1.05 | 2409, 2389 | 0.49 | kept |
  | GJ 3470b | +0.05 | +0.14 | -0.12 | +0.01 | O/H x1.13 | 1402, 1135 | 0.63 | kept |
  | HAT-P-30b | +0.08 | -0.09 | -0.05 | -0.02 | O/H x0.93 | 2227, 2100 | 0.50 | kept |
  | HAT-P-1b | -0.06 | -0.11 | -0.05 | -0.03 | O/H x1.12 | 2287, 1900 | 0.43 | kept |
  | NGTS-2b | +0.08 | -0.02 | -0.10 | -0.01 | S/O x1.02 | 2333, 1976 | 0.59 | kept |

- **The rule with hot UV cross sections as well**: not used, since the survey stays at room temperature; it is the size of that limitation [M, `hot_joint.py`, `hot_joint.txt` in the same record]. Posterior rows solved again with all
  eight gases that have hot tables at each layer's temperature, then given the final spectra and exact mixing. All corrections
  together, in posterior sigma; "share kept" is the effective rows over the rows, without and with the hot tables:

  | Planet | Rows | S/O | C/O | O/H | Kzz | Share kept | k | Passes |
  |---|---|---|---|---|---|---|---|---|
  | HD 189733b | 153 | -0.13 | -0.28 | +0.25 | +0.24 | 0.51, 0.53 | 0.27 | yes |
  | HAT-P-26b | 221 | -0.24 | -0.37 | +0.07 | +0.01 | 0.67, 0.37 | 0.09 | yes |
  | WASP-15b | 211 | +0.10 | +0.08 | -0.06 | -0.12 | 0.92, 0.62 | 0.08 | yes |
  | GJ 3470b | 42 | +0.07 | +0.14 | -0.07 | +0.08 | 0.88, 0.90 | below 0 | yes |
  | HAT-P-30b | 188 | +0.08 | -0.19 | +0.09 | +0.11 | 0.87, 0.58 | 0.35 | yes |
  | NGTS-2b | 164 | +0.31 | -0.14 | +0.01 | -0.04 | 0.89, 0.51 | 0.22 | yes |
  | WASP-96b | 154 | +0.19 | +0.06 | -0.19 | -0.14 | 0.84, 0.80 | 0.27 | yes |
  | WASP-166b | 382 | -0.02 | +0.06 | -0.07 | -0.18 | 0.65, 0.42 | 0.45 | yes |
  | TOI-1130b | 37 | -0.02 | +0.06 | +0.02 | -0.01 | 0.97, 0.97 | below 0 | yes |
  | HAT-P-1b | 314 | -0.32 | +0.07 | +0.44 | +0.21 | 0.62, 0.21 | 0.73 | no |
  | WASP-80b | 219 | -0.09 | -1.09 | -0.26 | 0.00 | 0.22, 0.27 | 0.38 | no (C/O, not the hot tables) |
  | HD 209458b (unfinished) | 186 | -0.12 | -0.22 | -0.01 | +0.08 | 0.35, 0.40 | 0.23 | yes |
  | HAT-P-12b (unfinished) | 410 | -0.12 | -0.07 | -0.06 | -0.17 | 0.36, 0.38 | 0.19 | yes |

  - HAT-P-1b hangs on one row: hot tables raise its ln L by 7.1, to 1.1 below the run's best, by lowering its 4.0-4.4 um depths by up to 93 ppm.
    The run gave such states little weight, so few of its rows show them. Its smoothed share is not to be trusted: unsmoothed, 5 of 314 rows are
    effective (2 for the hot tables alone, k 1.11), and 45 % of bootstrap samples of the rows pass the rule. Its size there is not known without a new fit.
  - WASP-39b (359 rows, 11 effective) and WASP-107b (2 effective of about 307) change too much to reweight, so their shifts are not known either.
  - Limit: a few hundred rows a planet.
- **Estimated shifts of the others** [M/E, `combined.py`, `est_miri.py`; results `*_combined.json`], from a part of each run's rows:
  exact gas mixing, the added NIRCam error, the SOSS wavelength labels (the model read at the true wavelengths, to first order), and
  for MIRI an estimate (the depths of today minus the measured sky bias, one row masked). Each is replaced by the table above when its
  run is finished and its spectra are final. Posterior sigma, all corrections together:

  | Planet | Run | S/O | C/O | O/H | Kzz | Effective rows, before and after | Waits for |
  |---|---|---|---|---|---|---|---|
  | HD 209458b | unfinished | -0.38 | -0.41 | +0.20 | +0.22 | 1590, 405 | the run (its MIRI spectrum is final); verdict open |
  | WASP-39b | stand-in | +0.89 | +0.82 | -0.54 | -0.21 | 827, 125 | the run (its MIRI and SOSS spectra are final); verdict open |
  | HAT-P-12b | unfinished | +0.62 | -0.38 | +0.08 | +0.21 | 504, 174 | the run (its MIRI and SOSS spectra are final); verdict open, no peak found yet |
  | WASP-80b | finished | -0.22 | -1.08 | -0.27 | -0.02 | 2161, 729 | a new fit: its final MIRI spectrum puts C/O past the 1 sigma limit (± 0.05), the photolysis grid adds S/O -0.38 |
  | WASP-107b | stand-in | - | - | - | - | 429, 1 | rerun (decided): its rows do not fit the corrected data |

  - Gas mixing alone is most of it. The labels move WASP-96b, WASP-166b and TOI-1130b by at most 0.05 sigma. On the older
    WASP-39b run the mixing (C/O -0.44, S/O -0.26) and the spectra (C/O +0.49, S/O +0.23) nearly cancel.
  - "Stand-in": a wide weighting of a run still exploring (`temper.py`), so its sigma is only a guide.
  - The old WASP-107b run was stopped; the new one has finished and is being repeated with the shared MIRI errors ("Current state"). It has no star term ("Starspots and stellar UV"). Its final spectra fit its rows as the estimated ones did (best chi-square 699 against 704). The 6.75-7.00 um bin is not among the
    eight worst of the MIRI channel with or without a star term, so it does not cause the misfit [M, `resid.py`].
  - Leaving that bin out changes the shifts of HD 209458b, WASP-39b and WASP-80b by at most 0.06 sigma and their best chi-square by at
    most 0.8 [M, `verdict.py`]. It stays in.
  - The solver's element bug touches no run: VULCAN 3 skipped its element repair in a layer with a fixed or condensing species (fixed in
    VULCAN 3 `460e343`). No survey run has either, and in the saved columns of all 15 planets C, N, O and S over H equal the
    composition asked for within 1.1 % in 99 % of the columns [M, `records/retrieval_method_checks/reweighting/results/element_check.txt`].

## Reference abundances

- **Host-star abundances in place of solar.** Every ratio is quoted against Lodders 2020 solar values; the fit
  itself is in absolute abundances, so a host-relative number is post-processing [M, code]. Of 46 saved papers, 23
  quote solar only and 11 use a measured host C/O or C and O; none normalises sulfur to a measured host sulfur [I].
  Host sulfur exists for about 9 of the 15 hosts checked (the 13 of the sample and the two removed), and
  sources differ by up to 0.55 dex in [S/H] - [O/H], more than
  the 0.20 dex error on WASP-39b's S/O [M]. Decided: solar references. Record: `records/planet_parameters/host_abundances/`.

## Retrieval: SO2 significance

The method: `extensive_methods.md` "Detection significance of SO2". The planets' numbers here are quick best-fit estimates, not results: their evidences come from `code/so2_significance/` once all 15 retrievals have passed. The timer that starts the planets is on.

- **The check on the published WASP-39b spectra failed** [M, `gas_removal.py` on the folders of `published_wasp39b.py`, 1000 live points]. The limits were set before the runs.
  | Spectrum | Published ln B, sigma | Limit on ln B | Ours |
  | --- | --- | --- | --- |
  | PRISM | 2.2, 2.7 | 1.2-3.2 | 11.6, 5.2 sigma; chi-square 407 with SO2 and 435 without, 157 bins |
  | G395H | 9.7, 4.8 | 7.7-11.7 | 16.9 and 16.8 (two seeds), 6.1 sigma; 305 and 341, 344 bins |
  | G395H, bins joined in pairs | - | - | 17.3, 6.2 sigma; 177 and 215, 172 bins |
  - What does pass: 0.11 between the G395H seeds, and most of the gain at 3.9-4.2 um (31 of 36 on G395H, 23 of 28 on PRISM). Log10 SO2 is -4.98 (-5.13 to -4.81) on G395H and -4.61 (-4.90 to -4.35) on PRISM, 4 and 10 times the
    2.5 ppm of Alderson et al.
  - PRISM: the saturated edge matters. Bins at 1.9-2.3 um hold 133 of the 407. Past 2.3 um the quick test gives 4.0 sigma (equilibrium) and 3.4 (free gases). Past 2 um with free gases it gains 20.3 in chi-square, against 20.1 in the independent
    refit of arXiv:2510.00169, so the SO2 signal is reproduced. Rustamkulov et al.'s own fits have chi-square 3.2-3.3 a bin.
  - **G395H: the paper's model is stiffer** [M, `records/retrieval_method_checks/so2_literature/`, `wasp39b_gap.py`, `wasp39b_gap_grid.csv`]. The paper's data release (Zenodo 7185300) holds its best models. SO2 lowers their
    chi-square by 21.0 (373.3 to 352.3) and ours by 35.9 (340.8 to 304.9). Half the difference is 7.5, the whole gap in ln B (7.2). The difference is at 3.9-4.2 um, where the models with SO2 leave
    49 and 35 and those without leave 69 and 66. The shape of the SO2 band is the same in both. Changing our model on the same spectrum:
    | Model | Chi-square with, without SO2 | ln B, sigma |
    | --- | --- | --- |
    | Ours | 304.9, 340.8 | 16.9, 6.1 |
    | Ours, grey cloud | 311.4, 346.4 | 16.1, 6.0 |
    | The paper's grid nodes, one hot profile shape, grey deck | 374.1, 390.7 | 5.4, 3.7 |
    | The same nodes and quick fits, hot profile, grey cloud | 364-400, 388-421 | gain in chi-square 17-24 |
    | ... hot profile, sloped cloud | 319-356, 364-399 | gain 43-45 |
    | ... the cooler profile of our own fit, grey cloud | 345.5, 377.4 | gain 32 |
    - So the signal is small only when the profile is hot and fixed and the cloud is grey, as in the paper. Freeing either brings it back, and fits the data better.
    - The profiles are Guillot stand-ins: the paper's own are in Zenodo 7236759, which could not be downloaded here. A fit on them would replace this inference about the paper by a direct test.
    - Not the cause: the sampling, the bin width, the metallicity and C/O range, or the SO2 prior. The paper and its release do not state that prior (a later public template of PICASO has log10 -12 to -4).
      Ranges in log10 SO2 from -15 to -2 up to -7 to -4 give ln B 16.7 to 18.1.
  - **PRISM: too strong H2S in the paper's model would explain it** [M for our model, I for the paper]. The setup that lowers G395H does not lower PRISM (gain in chi-square 22-28 on the nodes, 28 in our own fit). The paper's
    Table 4 has ln B -44.9 for H2S, so its model is much better without H2S, which absorbs beside SO2 near 4 um. In ours at 10 x solar and C/O 0.687, for two profiles, against the H2S of equilibrium:
    | H2S | Half the chi-square gained with SO2 | Half gained with H2S |
    | --- | --- | --- |
    | x 0 | 18.9, 19.4 | - |
    | x 1 | 14.5, 13.5 | 7.7, 9.8 |
    | x 3 | 9.4, 8.0 | -0.6, -3.2 |
    | x 10 | 3.1, 2.2 | -50.5, -62.4 |
    About 10 times more H2S gives both of the paper's numbers at once (H2S -44.9, SO2 2.2). Why its H2S would be that strong is not known: the gas-removal models are not in its data release (Zenodo 7388032).
  - Verdict: the evidences are sound for this model, and its sigma reads higher than the two papers'. It is not on their scale. The survey's cloud and free profile stay, because the data prefer them.

- **Free gases on the published WASP-39b G395H spectrum: it works** [M, `gas_removal.py`, 1000 live points, one seed, 344 bins]. ln B 12.6, 5.4 sigma, against 16.9 and 6.1 with equilibrium gases and the
  paper's 9.7 and 4.8. Chi-square 308.2 with SO2 and 341.5 without: a gain of 33.3, where the quick least squares gave 35.1. Log10 SO2 is -5.31 (-5.68 to -4.99), 5 ppm. No limit was set for this fit beforehand.
  - Without SO2 the fit moves H2O from -2.66 to -1.86 and the temperature from 792 to 743 K. No posterior sits against the upper limit of a gas: at most 0.0001 of the weight has H2O above -1, none has CO2 there.
  - It took 3.2 hours on 14 processes, about 45 CPU-hours.

- **Quick least-squares numbers against the published ones** [M, `records/retrieval_method_checks/so2_literature/`, `refit.py` and `literature.csv`; ln B is a Laplace estimate].
  The same fit on the published spectrum and on ours separates a data difference from a model difference. Chi-square gained with SO2, equilibrium gases / free gases at one temperature:
  | Planet | Published | Their spectrum | Ours |
  | --- | --- | --- | --- |
  | GJ 3470b | 4.0 sigma (Beatty et al. 2024) | 11.7 / 6.6 | 1.7 / 2.4 |
  | TOI-1130b | 3.6 sigma (Barat et al. 2026) | 5.0 / 2.4 | 2.3 / 0.8 |
  | WASP-96b | ln B 2.69 (Radica et al. 2026) | 22.3 / 19.5, a poor fit (chi-square 858-875 for 483 bins) | 3.1 / 2.2 |
  | WASP-166b | 1.5 sigma (Mayo et al. 2025) | 10.7 / 4.9 | 10.4 / 4.4 |
  | WASP-15b | ln Z +0.3 from SO2 once H2S is in (Kirk et al. 2025) | 1.9 / 4.6 | 3.7 / 6.0 |
  | HAT-P-26b | ln B 13.5 (Gressier et al. 2025) | 47.3 / 44.2 | 62 / 61 |
  | WASP-39b G395H | ln B 9.7, 4.8 sigma (Alderson et al. 2023) | 40.1 / 35.1 | not run |
  | WASP-39b PRISM | ln B 2.2, 2.7 sigma (Rustamkulov et al. 2023) | 42.5 / 27.8 | not run |
- **GJ 3470b: the reduction.** The paper's three reductions differ where SO2 absorbs (its Fig. 7). Its Table 4, moved by the figure's smoothed differences, gives 9.3 / 5.0 (tshirt) and 6.2 / 4.0 (Eureka!)
  against 11.7 / 6.6 (Pegasus, the one it fits). Our F444W in its bins gives 0.8 / 3.2. None of the 14 light-curve refits of "GJ 3470b F444W slope trace" brings the bump back (40-50 ppm
  against 77 +- 25), their limb darkening included, so the difference is made before the light-curve fit.
  Nor does any extraction of our raw data [M, `records/reduction_checks/paper_differences/gj3470b/scripts/bump_fit.py`]: our own gives 32-34 +- 26 ppm (one fresh Stage 1, their limb darkening or ours), and the change against it is
  +9 +- 3 with the aperture and background of the paper's Eureka!, -1 +- 9, -5 +- 5 and -2 +- 5 with three readings of Pegasus' mesh background, -15 +- 14 with its spline background and 0 +- 2 with its row step.
  What makes Pegasus' bump larger by about 45 ppm (1.8 of its errors) is OPEN and blocked: its code is not public, and its text does not reproduce it. Leaving H2S out, as the paper does, changes nothing (6.6).
  The paper's fit also holds Hubble and Spitzer data; what they add is not tested [I].
- **TOI-1130b: the detector offset.** The paper describes one offset, between NIRISS and NIRSpec. With NRS1 and NRS2 tied, temperature under 600 K and SO2 removed with nothing refitted (its method), the
  chi-square rises by 18.3 on its table (9.6 with the errors 1.38 times larger), against the 15 (14 with jitter) it prints; refitted, 6.6. With one offset a detector it is 3.1 refitted. The table prefers separate offsets by
  14.5 in chi-square, NRS2 58 ppm above NRS1. That the paper tied them is read from its text, which names no NRS1-NRS2 offset [I].
- **WASP-96b: the error bars.** The 4 um bump is the same within the errors: 145 +- 95 ppm in ours, 175 +- 61 and 158 +- 96 in the paper's exoTEDRF and Eureka! spectra. Our errors and its Eureka! ones are about 1.5 times
  its exoTEDRF ones ("WASP-96b against the exoTEDRF table"). Its Eureka! points give 5.3 / 5.4, against 22.3 / 19.5. Why the exoTEDRF errors are smaller is OPEN.
- **WASP-166b: the chemistry.** The spectra agree (bump 11 +- 23 and 21 +- 22 ppm). Free gases take the estimate from 3.0 to 1.2 sigma, the paper's 1.5. So an SO2 significance on equilibrium gases can read high.
- **WASP-39b PRISM: the published number is at the low end.** A refit of the same spectrum past 2 um (arXiv:2510.00169) gains 20 in chi-square, a Bayes factor of 221 and 3.7 sigma. Taking out other gases in our model
  agrees with Rustamkulov et al. Table 4 on H2O, CO2 and CO (half the chi-square change 438, 355, 17 against ln B 537.7, 374.3, 24.6) and not on H2S (+30 against -44.9). More H2S near 4 um hides SO2 (the check above).
- **Equilibrium table** (`chemistry_table.py`). Off-grid errors stay under 0.5 dex, except up to 3.3 dex for CO2, NH3 and CO at 293 x solar, C/O 0.84 and T under 550 K, where hydrogen runs out. Kept: check that no
  posterior sits above about 200 x solar and below about 600 K.
- **Later option: the same test with photochemistry.** Not run (decided by the maintainer: equilibrium gases first, no new large jobs). Refitting the 15 planets without SO2's opacity: about 340-400 GPU-hours, 6,000-7,500 SBU [E].
  Reweighting the finished samples: about 15 GPU-hours, 300 SBU [E], sound only with good overlap; HAT-P-26b kept 21 effective samples of 54,659 ("Is the sulfur gas needed?" below).

## Retrieval: planned checks

Approved by the maintainer, not run on the survey. The method, the planets and the cost: `extensive_methods.md` "Reporting". The trials so far:

- **Is the sulfur gas needed?** [M, `records/retrieval_method_checks/sulfur_gas/`] HAT-P-26b, all 54,659 certified samples of the finished run.
  - Without SO2: ln B 34 for SO2, the best chi-square 71 worse (68 for 60 bins with it). It is needed.
  - Only 21 effective samples are left without SO2, so ln B is rough. The chi-square difference is the safer number, and it is an upper bound: a new
    fit without SO2 could find a better place than the run's own samples hold.
  - Cost: 50 minutes a gas on the daw GPU while another job shared it.
- **Does a simpler model agree?** [M, `records/retrieval_method_checks/second_retrieval/`] Two planets, 40 minutes a fit on 20 daw cores, one seed. Log10 mixing
  ratios, the main fit's averaged over 0.1-10 mbar:

  | Planet | Gas | Simple fit | Main fit |
  | --- | --- | --- | --- |
  | HAT-P-26b | H2O | -1.52 [-1.88, -1.26] | -1.80 [-2.29, -1.42] |
  | HAT-P-26b | CO2 | -2.28 [-2.92, -1.83] | -3.47 [-4.19, -2.87] |
  | HAT-P-26b | SO2 | -4.31 [-4.65, -4.01] | -4.66 [-5.00, -4.47] |
  | HAT-P-26b | H2S | -4.74 [-9.43, -3.56] | -3.65 [-4.07, -3.14] |
  | HD 189733b | H2O | -1.94 [-2.50, -1.63] | -2.45 [-2.61, -2.24] |
  | HD 189733b | CO2 | -4.75 [-5.26, -4.40] | -5.25 [-5.47, -4.97] |
  | HD 189733b | SO2 | -7.25 [-10.34, -6.03] | -5.78 [-6.22, -5.49] |
  | HD 189733b | H2S | -3.35 [-3.84, -2.96] | -3.70 [-4.21, -3.23] |

  - The gases that both fits see agree within about 1.4 sigma. The simple fit is as good as the main one: best chi-square 67 against 68 on HAT-P-26b (60 bins) and
    39 against 43 on HD 189733b (71 bins, the errors with the NIRCam column term). So chi-square does not choose between the two models.
  - Fitted again without the sulfur gas: the simple model needs SO2 on HAT-P-26b (ln B 27, chi-square 67 to 128) and prefers H2S on HD 189733b (ln B 4.6, 39 to 49; 6.2
    with the smaller errors of the finished run). For SO2 the first check gives ln B 34 and a chi-square 71 worse: the same verdict, with a somewhat larger gap, as
    reweighting would give [I]. HD 189733b's fit with H2S was made with the finished run's errors and moved to the new ones by reweighting 1500 of its samples
    (879 effective). H2S has not been tested by the first check on HD 189733b.
  - The sulfur in the visible gases is not the planet's sulfur. On HAT-P-26b SO2 and H2S give S/O 0.002 in the simple fit, and the chemistry gives 0.024 for the
    whole gas. So the simple fit confirms the gas amounts, and S/O rests on the chemistry model.

## Retrieval: proposals not adopted and runs decided against

For the retrieval method. The settled choices are in `extensive_methods.md` "Decided, not reopened".

- Four proposals were not adopted:
  - an S/O contrast requirement per planet before the runs;
  - reweighting to a narrower Tirr prior;
  - the papers' composite UV spectra;
  - Mie in place of the power law.
- A two-limb injection test was first turned down and later approved by the maintainer, in a small form: noiseless fake spectra of HD 209458b and
  HD 189733b with two different edges and solar S/O and C/O, fitted with one edge and equilibrium gases.
- Eight runs were decided against:
  - new RT ladders per planet;
  - repeat seeds;
  - a second HD 189733b fit on the spectrum of Zhang et al. 2025;
  - Mie on/off runs;
  - for each MIRI planet, a second fit with the cut at 9 um;
  - the change in S/O without CS2 for WASP-80b;
  - wider absorber-screen states;
  - a cold-corner test.

## Reduction checks: results

The measured results behind `methods.md` and `extensive_methods.md`, one entry per check; an entry is named
by its bold heading. Paths are from the folder's top. A short path in brackets, such as
`baseline_w15/setting_steps_nrs1.log`, is under `records/reduction_checks/`.

- Six visits were first reduced with one orbit shared by the two detectors. All six have been rerun with the detectors
  fitted alone; since the full rerun each planet has one orbit for all its visits ("One orbit per planet").

- Four pass the comparison: HAT-P-26b and WASP-39b (G395H), HAT-P-12b and WASP-166b (G395M)
  [M, `data/inhouse_reductions/<Planet>/compare.json`].
- TOI-1130b and WASP-96b (G395H) failed against their first references. The cause was found for each, and both
  planets use our spectrum.

- The driver with separate detector fits was checked on two visits and reviewed independently
  [M, `records/reduction_recipe_notes/driver_check/result.json`, `notes.md` "Outside reviews"].
- **HAT-P-12b** has one detector, and the new white-light fit returns the earlier one.
  - The mid-transit time, a/R*, inclination and Rp/R* agree to 0.04 sigma.
  - No bin moves by more than 0.08 sigma.
  - It passes as before (0.45 sigma, error ratio 0.85).
- **WASP-39b** has two detectors and one tilt event.
  - The detectors give mid-transit times 8 s apart, which is 3.0 sigma.
  - The tilt step is -2954 ppm on NRS1 and -2610 ppm on NRS2.
  - Both detectors pass (0.27 and 0.16 sigma, error ratios 0.98 and 1.01).
  - Against the shared-orbit reduction the spectrum moves by a median of 0.36 sigma on NRS1 and 0.08 on NRS2,
    with 0.19 and 0.20 sigma of scatter between bins and 0.72 sigma at most.
  - With one integration removed the scatter was 0.10 and 0.11 [M, the same file at commit `fa7ffcc`], so the
    two further integrations add about 0.15 sigma in quadrature [I].
- **TOI-1130b** is compared with the published errors times the paper's own inflation
  [M, `records/reduction_checks/TOI-1130b_checks/`].
  - The tabulated errors of Barat et al. 2026 (arXiv:2605.02036) carry no inflation. Without our multiplier, our
    errors are 1.02 times theirs on both detectors.
  - Their retrieval has a reduced chi-square of 1.9 on the tabulated errors and 1.01 with fitted inflation, so
    their multiplier is near sqrt(1.9) = 1.38. Ours are 1.38 (NRS1) and 1.45 (NRS2).
  - With their errors times 1.38 the differences are 0.46 and 0.44 sigma, and the error ratios 1.01 and 1.08.
  - Two of their choices are ruled out as the cause: the common-mode method (error ratios 1.04 and 1.01) and
    fitting at native resolution before binning (1.04 and 1.02).
  - Their 4 sigma jump threshold and 8-pixel aperture were not tested.
- **WASP-96b** is compared with the paper's own Eureka! reduction
  [M, `records/reduction_checks/WASP-96b_checks/`].
  - The paper (arXiv:2604.05049) used exoTEDRF and Eureka!. The first reference was the exoTEDRF table (Zenodo
    17065171).
  - The Eureka! spectrum is public only as a vector figure, which we read. The same reading reproduces the
    exoTEDRF table to 0.0 ppm rms; the NRS1 mean is 70.0 ppm (`errors_found.md` item 25).
  - Against their Eureka! spectrum the differences are 0.08 and 0.39 sigma, and the error ratios 1.03 and 1.01.
    The NRS2 figure is approximate, because the bins sit a quarter of a bin apart.
  - Their own two reductions fail our comparison against each other (error ratios 1.45 and 1.60, and 0.55 sigma
    on NRS2).
  - Our depths are 48 ppm (NRS1) and 124 ppm (NRS2) above the exoTEDRF table, mostly its Stage 3 clip ("WASP-96b
    G395H offsets"). The orbit accounts for -27 ppm and limb darkening for +14 ppm. The free offset per group absorbs
    the rest.
- **HAT-P-30b 3838/5, the known-answer run of the survey driver** (from raw data, driver at `298d5ff`, each
  detector fitted alone) [M, `records/reduction_checks/HAT-P-30b_checks/survey_driver/compare.json`]. The reference
  is the published Eureka! R = 100 spectrum of Claringbold et al. 2026.
  - It passes. The median bin difference is 0.10 sigma (NRS1) and 0.17 sigma (NRS2), and no bin is beyond 2 sigma.
  - Our errors are 1.00 times the published ones on both detectors.
  - The constant offset is 13 ppm (NRS1) and 11 ppm (NRS2). The slope of the difference is 6 +/- 55 and -23 +/- 53
    ppm per um.
  - The median error multiplier is 1.29 and 1.33. The white-light fits give 1.59 and 1.45.
  - The shortest channel chain is 43 autocorrelation times long.
  - The two detectors agree on the orbit: mid-transit times 2 s apart, a/R* 6.800 and 6.788, inclination 82.71
    and 82.70 degrees.
  - The reddest published NRS2 bin (5.154-5.205 um) is not compared: it lies outside our bins.
- **Bad pixels in the extraction: two defects of Eureka! 1.4, both repaired by the driver**
  [M, `records/reduction_checks/outlier_bins/`; every run below starts from one kept Stage 2 per visit].
  - The symptom was two bins on the published grids, in the reductions made before the repairs.
    - HAT-P-12b, 4.160-4.180 um: ours 18183 +- 101 ppm, Crouzet et al. 2025 18811 +- 133 ppm, -3.8 sigma after the
      offset. Detector column 1488 (4.1782 um) holds a hot pixel on the trace: 27663 e- in the median frame
      against about 5200 in its neighbours. Its column had a depth of 14729 ppm against about 19500 ppm around it.
    - WASP-166b, 3.465-3.483 um: ours 3304 +- 41 ppm, Mayo et al. 2025 2857 +- 56 ppm, +5.8 sigma. Detector columns
      1094 and 1095 held 563 and 591 e- on the trace peak against about 37000 around them.
  - Defect 1: the gain map is cut one row and one column off (`gain_offset_test.log`). Gain-map pixels more than
    20 % from the map's median are bad pixels, and the jwst pipeline flags most bad pixels in the science frame.
    The two sets coincide at zero offset, not at Eureka!'s:

    | Detector | Bad-gain pixels on a flagged pixel, zero offset | Same, Eureka! 1.4's offset (+1, +1) |
    | --- | --- | --- |
    | HAT-P-12b NRS1 (G395M) | 433 of 518 | 227 of 488 |
    | HAT-P-30b NRS1 (G395H) | 437 of 522 | 232 of 490 |
    | HAT-P-30b NRS2 (G395H) | 393 of 594 | 249 of 548 |

    - A good pixel then gets its neighbour's gain. Where the neighbour is a bad-gain pixel (0.02 or about 3
      e-/ADU), a trace pixel is scaled wrongly: this is the "dead" pair in WASP-166b's bin.
    - Eureka! removed the `+ 1` after release 1.4 (its issue 901), and jwst's `reffile_utils.get_subarray_model`
      uses the plain difference of the two `SUBSTRT` keywords. The repair hands Eureka! 1.4 the map cut that way.
  - Defect 2: the outlier test on the median frame (`median_thresh`) changes no pixel (`median_clean_test`: 0
    pixels at thresholds 5 and 3, in a frame where all 32 rows hold a masked pixel). astropy gives the row
    statistics NaN at a masked pixel. The one-setting run with `median_thresh` 3 was bit-for-bit equal to its base
    for the same reason. Eureka!'s issue 903 reports it; its developers keep the shipped statistics as default.
    So an unflagged hot pixel stays in the extraction profile, and the extraction cannot reject it.
  - The two repairs were measured apart and together (`repair_grid.log`; A = Eureka! 1.4 as shipped; shifts are
    measured against A):

    | Variant | HAT-P-12b hot-pixel column: depth, scatter | Columns noisier by > 5 %: H12 NRS1, H30 NRS1, H30 NRS2 |
    | --- | --- | --- |
    | A, as shipped | 14729 ppm, 4030 ppm | reference |
    | Clip repair alone, five passes | 18791 ppm, 4454 ppm | 7, 6, 2 |
    | Gain cut alone | 14498 ppm, 4081 ppm | 5, 8, 10 (and 16, 11, 25 quieter) |
    | Both, one clip pass | 14498 ppm, 4081 ppm | 5, 7, 11 |
    | Both, five clip passes (the driver) | 18729 ppm, 4511 ppm | 6, 8, 10 |

    - The clip repair alone does harm: a misplaced gain looks like a bad pixel, the profile loses it, and the
      extraction then masks a good peak pixel in every integration. HAT-P-12b columns 184, 452 and 624 became 23
      to 39 % noisier, and column 92 lost 650 ppm of depth. With the gain cut right these columns are as before
      or quieter (452: 4062 to 3444 ppm; 328: 4879 to 3445 ppm).
    - With the gain cut right, the clip changes 434, 499 and 1492 pixels of the three median frames
      (`clean_changes.log`). The optimal-to-box flux ratio moves by more than 1 % in 6, 1 and 10 columns. The
      change is the same in every integration, so it cancels in a depth: the only column whose depth moves by
      more than one of its errors is the hot-pixel column, and no column flips between flux states [M, also the
      independent review's count].
    - One pass misses the hot pixel, because larger outliers in its row set the first pass's limits. Five passes
      are what the shipped call asks for.
    - This safety rests on `p7thresh` 60: issue 903 shows flux flips at 10 to 20.
  - The final driver (both repairs, the four adopted settings), Stage 3 to the comparison, from Stage 2 files
    made before the wavelength correction was turned on (`bins_before_after.log`, `one_published_bin.log`):
    - HAT-P-12b passes. The 4.160-4.180 um bin is 18684 +- 104 ppm. Median difference 0.42 sigma (was 0.45), no
      bin beyond 2 sigma (was 1 of 115), error ratio 0.84, offset +20 ppm. In the R = 100 science spectrum the bin
      4.170-4.211 um moved from 18585 to 18881 +- 77 ppm (+3.8 sigma); no other of the 58 bins moved by more than
      0.6 sigma.
    - HAT-P-30b passes: 0.094 and 0.174 sigma (base 0.103 and 0.175), error ratios 0.99 and 1.00, offsets +13 and
      +12 ppm. Its science bins move by 3 and 5 ppm (median), 0.3 sigma at most.
    - The committed driver (`0afe0f1`) then ran HAT-P-12b Stages 2 to 4 from the kept Stage 1. Its Stage 3 fluxes
      equal the run above bit for bit, and the wavelength correction moves a wavelength by 0.03 nm at most. Stage
      4 accepted the Stage 3 record.
  - WASP-166b was not settled by this test (`w166.log`, from the Stage 3 made before the repairs; its Stage 2 is gone).
    - The two pixels at 563 and 591 e- are good pixels on the trace peak (row 15, detector columns 1094 and 1095)
      that got the gain 0.02 of two dead pixels one row up and one column over (row 16, columns 1095 and 1096).
      The gain repair restores them [I].
    - But the depth excess is in the next two columns, and it is there in the box extraction too: detector column
      1096 has 5106 ppm (optimal) and 4279 ppm (box), column 1097 has 3802 and 3830 ppm, against about 2950 ppm
      around them, with a column error near 160 ppm. Column 1096 holds one of the dead pixels, one row from the
      peak; column 1097 is its neighbour and carries no flag.
    - So neither repair is expected to remove this bin [I]. The same two columns are normal in HAT-P-12b, a
      fainter star. Settled since: the automatic column rule masks columns 1094-1097 and the bin reads
      2861 +- 49 ppm against 2857 +- 56 published (`outlier_bins/column_rule.log`).
  - Every reduction made before the repairs is stale. The driver refuses kept Stage 3 output of an older recipe
    (`STAGE3_REVISION` in `reduce.py`), so each visit is reduced again from raw data.
- **The four settings adopted from the published control files**, each alone on HAT-P-30b 3838/5 against the
  base run (driver `298d5ff`, before the repairs) [M, runs in `scratch/`, numbers here]. Every run passes against
  the published spectrum.

  | Change | Median, largest bin change (ppm), NRS1; NRS2 | Largest in bin errors | Median difference from published, NRS1, NRS2 (sigma) |
  | --- | --- | --- | --- |
  | Base | | | 0.103, 0.175 |
  | Least-squares tolerance 1e-6 | 1.6, 3.9; 1.5, 7.4 | 0.10 | 0.103, 0.165 |
  | Window end at column 2040 | 1.5, 9.8; unchanged | 0.16 | 0.095, 0.175 |
  | Normal priors | 0.8, 4.8; 1.6, 6.6 | 0.09 | 0.101, 0.166 |
  | Wavelength correction on | 0 (bit for bit) | 0 | 0.103, 0.175 |
  | All four | 1.6, 7.7 (both) | 0.13 | 0.100, 0.169 |
  | Other chain seeds (the noise floor) | 1.3, 2.9; 1.7, 4.3 | 0.06 | 0.108, 0.172 |
  | Clipping of the unbinned light curves (not adopted) | 3.8, 31.5; 11.2, 26.1 | 0.39 | 0.120, 0.142 |

  - Clipping the unbinned light curves shifts NRS2 by -12 ppm on average and raises the white-light error
    multipliers from 1.59 and 1.45 to 1.69 and 1.72.
- **Reruns from raw data on the driver with both repairs and the four adopted settings** (commit 4d06b6b)
  [M, `records/reduction_checks/rerun_4d06b6b/`].
  - HAT-P-30b passes: median 0.09 sigma (NRS1) and 0.17 sigma (NRS2), no bin beyond 2 sigma, error ratio 0.99
    and 1.00, offsets 13 and 12 ppm.
  - WASP-166b passes on 128 bins: median 0.25 sigma, 1 bin beyond 2 sigma, error ratio 0.93, offset 42 ppm.
  - **WASP-166b's outlier bin is not fixed.** On the published grid, 3.465-3.483 um reads 3346 +- 40 ppm against
    2857 +- 56 ppm (Mayo et al. 2025). The science bin at 3.465 um is about 270 ppm above its neighbours.
    - Detector columns 1096 and 1097 give depths of 5116 and 3930 ppm, against 3059 +- 275 ppm for the 80 columns
      around them. The gain repair restored the flux of 1094 and 1095 only (`outlier_bins/w166_rerun_columns.log`).
    - Columns 1095 and 1096 hold a pixel flagged DO_NOT_USE in all 8880 integrations, one row from the trace
      peak (`outlier_bins/static_dq_columns.py`). Column 1097 has no flag.
    - Mayo et al. 2025 (App. A.4) masked 10 columns by hand. Eureka!'s column test masks 3 columns at 15 sigma
      and none of these; at its default of 7 sigma it masks 18, with 1095 and 1096.
    - With the 10 columns of Mayo et al. masked and nothing else changed, the bin reads 2874 +- 52 ppm
      (`outlier_bins/column_rule.log`). With the 7 sigma test and the columns beside a flagged pixel masked, it
      reads 2861 +- 49 ppm.
  - **Correlated noise in the white light curves** (`red_noise/white_beta.log`): the scatter of binned residuals
    over the white-noise value has a median of 1.67 on WASP-166b (99th percentile of shuffled residuals 1.21),
    and 1.19 and 1.12 on HAT-P-30b (1.22 and 1.20).
  - **Correlated noise in the science-bin light curves** (`red_noise/channel_beta.csv`, from `beta.py` on the
    fitted light curves of the nine reduced visits; one log per detector in `red_noise/channels/`): not
    detectable in a single bin. Over
    the 16 detector spectra the median beta of a detector's bins is 0.95 to 1.01 and the largest single bin
    1.34 (TOI-1130b NRS2). 5 of 536 bins are above the 99th percentile of their own shuffled residuals, and
    5.4 are expected by chance. The correlated noise of the white light curves is common to the bins: it
    is too small to see in one bin, and it is still in every depth as a shared shift.
    WASP-94Ab has no science fit (it stopped at its chain floor).
  - **Pipeline errors against the scatter, and the read-noise scaling of Eureka! 1.4** [E,
    `records/reduction_checks/error_budget/read_noise_scaling.log`, six detector spectra]: a column's
    point-to-point scatter is 1.19 to 1.29 times its pipeline error on WASP-15b, HAT-P-12b and WASP-39b, 1.38
    to 1.45 on TOI-1130b NRS2 and 1.46 to 1.53 on WASP-166b; the pipeline error is the photon noise to within
    1 % on the long integrations. The read-noise variance that Eureka! scales by t in place of t squared gives
    at most 1 to 6 % of the missing variance there, and up to 24 and 28 % at the red end of TOI-1130b and
    WASP-166b (`errors_found.md` item 14). The estimate's floor is about 10 e^2 (WASP-39b comes out at -5).
    The rest of the missing variance is not assigned. The fits scale their errors to the scatter, so no
    error bar depends on it.
- **HAT-P-30b** also has an earlier known-answer reduction [M, `records/reduction_checks/HAT-P-30b_checks/`].
  - Its bins agree with the published ones to 0.25 sigma (NRS1) and 0.32 sigma (NRS2).
  - An injected spectrum was recovered without bias.
  - The error multipliers are 1.29 and 1.33.
  - A common shift of +12 ppm comes from the white-light orbit, at 1 sigma of its errors. The free radius
    absorbs it.
  - Two bins shifted under a newer pipeline, from one hot pixel per detector. The current reference files flag
    those pixels (CRDS pmap 1535).
- **WASP-15b baseline, first rung** [M, `records/reduction_checks/baseline_w15/`]: the published Stage 1 images
  of the BOWIE-ALIGN Eureka! reduction (Kirk et al. 2025, Zenodo 14779026), run through the record's Stage 2-5
  control files in Eureka! 1.4, reproduce the published R = 100 spectrum.
  - With one fit recipe on both sets of light curves (`lsq_depths_rung0_R100.log`), ours minus published is
    +3.7 ppm in the mean with 10.4 ppm scatter on NRS1 (median 0.12 sigma, largest 0.53), and +0.3 ppm with
    9.6 ppm on NRS2 (0.11, 0.26). The same recipe on the published light curves returns the published depths to
    2.3 +- 4.3 and 1.1 +- 1.9 ppm.
  - Per integration the light curves differ by 74 ppm (NRS1) and 71 ppm (NRS2), 0.13 and 0.08 of the published
    error (`compare_lc_rung0_R100.log`).
  - **This needs two Stage 4 settings that differ from the record's files.** The published light curves mask the
    points that a binned clip at 3 sigma with a box of 5 masks: 289 of 304 points on NRS1 and 378 of 409 on NRS2
    (`mask_rule.log`). The record's files and the paper say 5 sigma, which masks 73 and 104. The record's NRS2
    file also switches on the unbinned clip (box of 20); the published NRS2 light curves do not show it.
    - With the record's settings the depths are +24.8 ppm (NRS1) and -48.2 ppm (NRS2) off. The unbinned clip
      removes 1054 points in the last segment and lowers the level after the transit by 98 +- 11 ppm
      (`phase_levels.log`). Without it NRS2 is +26.8 ppm off, as NRS1.
    - On the points that both keep, the two sets of light curves agree before, during and after the transit to
      3 ppm. The offsets come only from which points are masked.
    - The 3 sigma clip is particular to this visit: the published HAT-P-30b light curves of the same
      collaboration mask 1 point of 56,425, as a 5 sigma clip does (`published_mask_counts.log`).
    - The depths above come from a least-squares fit of every bin with the published orbit, not from Eureka!'s
      Stage 5. The white-light fit of Stage 5 on NRS2 agrees with the published one: radius ratio 0.093788 +-
      0.000078 against 0.093759, a/R* 7.5455 against 7.5453, inclination 86.220 against 86.217 deg.
  - **The published Stage 1 has no cosmic-ray flags in the last segment** (`jump_flags.log`): no pixel is flagged
    JUMP_DET in its 165 integrations on either detector, against 0.3 % of pixels in the first two segments. The
    last segment is the whole baseline after the transit (integrations 535-684). So its light curves hold
    positive outliers, and the depth depends on the clip: 3 sigma against 5 sigma moves the mean depth by
    21 to 27 ppm. Cause of the missing flags: the jump step's clip limit (second rung, "Cause").
  - The fits behind the published spectrum (`published_fit_values.log`, from the stored transit models): each
    detector holds its own white-light orbit (a/R* 7.5263 and 7.5453, inclination 86.1373 and 86.2172 deg);
    u2 is free on NRS1 and fixed to the ExoTiC-LD value on NRS2, although the paper says it is free in all fits.
  - Eureka! as shipped is the closest arm. With the gain-map repair the scatter of the depth differences is 13.2
    and 15.6 ppm; with both repairs 17.3 and 17.5 ppm.
  - **The largest step under the median-frame repair is a real hot pixel in the published reduction**
    (`repair_bins_nrs1.log`). Two NRS1 bins move by more than 0.6 of the published error: 3.578-3.614 um by
    +1.6 and 2.846-2.875 um by +1.0.
    - Subarray column 1861 has a depth of 6398 ppm without the repair, against 8754 +- 413 ppm for the columns
      around it, in the box spectrum too. The repair removes one third of its flux and the depth becomes 8587 ppm.
    - Column 770 goes from 6659 to 8416 ppm in the same way.
    - So the published spectrum is about 70 ppm low in those two bins, and the repair is right there.
  - Eureka! 1.4 has a third defect, met here: `background.fitbg` with `bg_deg` below 0 takes the median of the
    masked pixels, so the background is NaN. The record's NRS2 file uses `bg_deg -1`. The baseline driver restores
    the intended call. The survey driver uses `bg_deg 0` and is not affected.
- **WASP-15b baseline, second rung: our Stage 1 from the raw files, NRS2** [M, `records/reduction_checks/baseline_w15/`;
  jwst 2.0.1, `jwst_1535.pmap`, the record's Stage 1 file, then its Stage 2-5 files as in the first rung].
  NRS1 is below.
  - Our jump step flags the whole visit evenly: 0.0039 of pixels in integrations 0-519 and 0.0039 in 520-684
    (`rung1_nrs2.log`). The published Stage 1 has none in 520-684.
  - **From raw data our NRS2 depths are 72 to 76 ppm below the published table** (scatter 44 to 46 ppm; median
    0.9 to 1.0 of the published error, largest 2.0 to 2.3). So the 10 ppm agreement of the first rung holds only
    on the published Stage 1 images.
  - The 3 and 5 sigma clips now agree: -75.8 against -72.4 ppm. With cosmic rays flagged, the 5 sigma clip masks
    1 point after the transit and 8 before it; the published light curves mask 331 and 78.
  - The whole difference sits after the transit. Against the level before the transit, ours over published is
    -3 +- 5 ppm in transit and -148 +- 15 ppm after it, growing to the red (-92, -124, -235 ppm by thirds of the
    detector).
  - **Cause: cosmic rays that the published Stage 1 did not flag** (`jump_flux.log`). Over integrations 535-684
    the published images hold 1574 ppm more flux in the aperture than ours, and 1565 ppm of it is in the 0.39 %
    of pixels that our jump step flags. The other pixels differ by 9 ppm. The extraction removes most of it and
    148 ppm stays in the light curves.
  - Confirmed by a test (`rung1_nojump3.log`, `rung1_nojump3.sh`): with the jump step skipped for our third
    file (integrations 460-684), the level after the transit is +8 +- 8 ppm against published, and the depths
    are -11.5 ppm in the mean (scatter 32.6 ppm, median 0.35 of the published error, largest 1.24). The level in
    transit is then +27 ppm, as expected: 60 of the 329 integrations in transit lose their flags in ours and not
    in the published images.
  - So the published NRS2 spectrum is too deep by about 70 ppm: its baseline after the transit is 148 ppm too
    bright, and the fitted baseline carries part of that into the transit.
  - **It still passes the bar** (`rung1_depths.log`). The bar removes one constant offset per detector and
    divides by both errors in quadrature. The full Eureka! fit of our NRS2 light curves gives an offset of
    -60.9 ppm, a median residual of 0.31 (limit 0.5), no bin beyond 2 sigma and an error ratio of 0.96. Before
    the offset is removed the mean is -72.0 ppm and the median is 0.97 of the published error.
  - NRS1 from raw data, least-squares depths: -26.6 ppm in the mean (scatter 26.4 ppm, median 0.60 of the
    published error, largest 1.21); in the bar's form 0.20, with a slope of +10.6 ppm/um. Its level after the
    transit is -52.7 +- 4.4 ppm against published. The full Eureka! fit gives an offset of -24.6 ppm, a median
    residual of 0.20, no bin beyond 2 sigma and an error ratio of 0.99 (`rung1_full_fit.log`).
  - **Our NRS1 flags drop at the last file's first integration (460):** 0.0023 of pixels in the first two
    files, 0.0014 in the third, even across rows. NRS2 is even (0.0037 to 0.0042). The published images show no
    drop before their own last file.
  - **Cause** (`sigclip_limit.py`, `sigclip_limit.log`, `jump_method.log`): for a file of 100 integrations or
    more the jump step clips each pixel across that file's integrations, about the median, with the standard
    deviation of the same values. A hit of size A on noise s is flagged only if A/s exceeds
    T / sqrt(1 - T^2 (N - 1) / N^2), for threshold T and N integrations. At T = 15 that is 40 (N = 260), 93
    (230), 225 (225) and never (N of 223 or fewer). At T = 10 it is 13 to 16 for N of 165 to 260. This gives the
    step at our file boundary (230 to 225 integrations) and the empty last published file (165 integrations).
  - With the two-point-difference method (`minimum_sigclip_groups` above N; 44 groups a ramp) NRS1 has 0.0051
    of pixels flagged in the first file and 0.0051 in the last, 0.0044 on the seven brightest rows and 0.0052
    away from the trace. With that method on every file (`rung1_twopoint.sh`,
    `rung1_twopoint_depths.log`) our depths are -32.8 ppm (NRS1) and -76.1 ppm (NRS2) from the published table, so the
    method does not close the gap.
  - The published NRS2 file sets T = 10, which would flag hits above 16 times the noise in a file of 165
    integrations; its images have none, and its first two files have the same flag rate as NRS1 (0.0029 against
    0.0030). So NRS2 was probably run at 15 [I].
  - The first rung is now confirmed by the full Eureka! fit, not only least squares: from the published
    images with the 3 sigma clip, NRS1 is +0.1 ppm in the mean (median 0.10 of the published error, largest
    0.51, error ratio 0.99) and NRS2 is -2.7 ppm (0.12, 0.25, 1.00).
  - The defect is not general: the published Stage 1 of TrES-4b (Meech et al. 2025, Zenodo 15097695) has
    0.0062 to 0.0064 of pixels flagged in all six files (`jump_flags_tres4b.log`).
- **Cosmic-ray rule, re-cut test (WASP-15b).** Four cuts of the visit (A 230/230/225, B 343/342, C five of 137,
  D nine of 76) under sigma clipping at 6 and 10 and the two-point method at 10; depths by one least-squares
  recipe; each cut against cut A [M, `baseline_w15/recut_compare.log`, `recut_depths.log`, `recut_flags.log`].
  - Pixels flagged: 0.0043 to 0.0050 (clipping at 6; 0.0059 to 0.0069 on cut D, where the step switches to
    two-point), 0.0036 to 0.0042 (clipping at 10), 0.0057 to 0.0059 (two-point at 10, the same for every cut).
  - Eureka! as shipped, 5 sigma binned clip: mean depth within 1.6 ppm of cut A (0.17 sigma of the mean) for
    every rule and cut but one (two-point, cut B, NRS1: -4.5 ppm). Largest bin change 0.16 sigma, but for
    2.861 um (+59 ppm, clipping at 6, cut D) and 2.977 um (-122 ppm, two-point, cut B). SO2 band contrast
    within 2.4 ppm (0.07 sigma).
  - With both repairs on, those two bins move by -2.2 and -1.5 ppm, and the largest bin change is 0.06 sigma
    [M, `baseline_w15/recut_repair_arm.log`; NRS1, the two cases only].
  - Against the published table the three rules agree: NRS1 -31.1, -30.9, -30.5 ppm; NRS2 -71.4, -72.4, -71.6.
  - File boundaries leave steps of 4 to 31 ppm in the summed light curve, under every rule. Cause, reproduced on
    120 WASP-166b G395M NRS1 integrations cut three ways [M, `records/reduction_checks/file_boundaries/`]:
    Eureka!'s `bias_correction smooth` smooths the bias scale factor inside each file (window 30, reflected
    ends), so the 13 integrations on each side of a cut move by up to +-44 ppm (12-15 ppm rms in white light);
    with it off, 1 ppm. Stage 3 with `nfiles 1` adds per-file levels of 3 ppm or less. WASP-15b not measured
    again (raw files deleted). Depth: at most 2 ppm white, under 0.1 sigma rms in bins. 29 boundaries of 9
    finished visits show no excess step (limit 32-65 ppm rms). Verdict: partly explained (the mechanism, on a
    stand-in); public-software behaviour, `errors_found.md` item 28. Not pinned: the extraction step behind the
    larger per-file levels with both Stage 1 steps off.
  - Taken: the released step at threshold 6.
  - The two-point run of cut D, finished later: 0.0057 and 0.0059 of pixels flagged, mean depth within 1.5 ppm
    of cut A, largest bin 1.19 sigma on NRS1 and 0.05 sigma on NRS2 (Eureka! as shipped, 5 sigma clip). It
    changes nothing above.
- **Jump paths on a 3-group file (WASP-166b G395M, 120 integrations).** The 1.3 % lower rateints aperture sum
  under the sigma clip, seen in the file-boundary trace, was one bad pixel (OTHER_BAD_PIXEL, not DO_NOT_USE) that the
  two-point path marks DO_NOT_USE with its neighbours. At Stage 3: white +1.6 ppm; depths -0.04 ppm white and 3.3 ppm
  rms in R=100 bins (0.10 bin errors); a 3000 ppm injection is recovered the same to 0.03 ppm. 95 % of two-point's
  extra flags sit on bad pixels and their neighbours; below 11 groups two-point tests absolute differences and missed
  a -31 sigma drop that the clip caught. Verdict: no effect on the survey; the clip is kept [M,
  `records/reduction_checks/jump_paths/`].
- **Setting steps on WASP-15b: each template setting that differs from the baseline, one at a time** [M,
  `baseline_w15/setting_steps_compare.log`, `setting_steps_scatter.log`; scripts `setting_steps.sh`,
  `run_setting_step.py`]. Base: the published control files with the three decided departures (cosmic rays at
  threshold 6, both Eureka! repairs, a 5 sigma binned clip), from raw data. Depths by one least-squares recipe;
  changes in the published bin errors; scatter is point to point, per binned light curve.
  - The base against the published table: NRS1 -27.0 ppm, median 0.18 sigma after the offset, no bin beyond
    2 sigma; NRS2 -71.1 ppm, 0.27 sigma, none beyond 2 (`errors_found.md` item 1 for the offset).
  - No change at all (identical light curves): Stage 1 `bg_y1`, `bg_y2` 6, 26 against 16, 16 (Eureka! ignores
    both when the trace is masked, as its log says); Stage 3 `p3thresh` 5 against 3 on NRS2 (unused with
    `bg_deg -1`); Stage 4 `box_width` 25 against 5 and `maxiters` 5 against 10 (the 5 sigma clip masks the same
    3 and 8 points).
  - Stage 3 `window_len` 13 against 20: at most 0.02 sigma in a bin, scatter unchanged.
  - Stage 1 `expand_mask` 10 against 8: NRS1 4 ppm rms (0.20 sigma at most), NRS2 26 ppm rms (0.76 sigma at
    most, 4.551 um); scatter 0.4 % and 1.2 % higher with 10.
  - Stage 1 `p3thresh` 3 against 5 (NRS2; the NRS1 file has 3): 21 ppm rms (0.67 sigma at most); scatter 1.3 %
    lower with 3.
  - Stage 3 `bg_deg` 0 against -1 (NRS2; the NRS1 file has 0): 19 ppm rms (0.50 sigma at most); scatter 2.9 %
    lower with 0, and lower in 25 of 31 bins.
  - Taken: the baseline's `expand_mask` 8, `window_len` 20, `box_width` 5, `maxiters` 10 and `bg_y` 16, 16;
    and one value for both detectors where the record's two files differ, the NRS1 file's, which is also the
    less noisy: Stage 1 `p3thresh` 3, Stage 3 `bg_deg` 0 and `p3thresh` 5.
- **WASP-166b replicas: the recipe of Mayo et al. 2025 run here** (their Stage 2-5 control files of the
  constant-width reduction, with a least-squares fit; 132 bins) [M, `baseline_w166/replica_compare.log`,
  `orbit_step.log`].
  - From the archive's rate files, Eureka! 1.4 as released: +6.9 ppm against the published table, scatter
    16.7 ppm after the offset, median 0.14 of the published error, no bin beyond 2 sigma.
  - Least squares reads 2 to 9 ppm above the published nested sampling on the six channels fitted both ways
    (mean +4.5 ppm), so the recipe is reproduced to about +2.4 ppm.
  - From the survey's Stage 1 the offset is +11.7 ppm (scatter 17.3 ppm): our Stage 1 adds 4.8 ppm.
  - With both Eureka! repairs the offsets are the same (+7.1 and +11.7 ppm) and the scatter is 19.2 and
    21.3 ppm.
  - The outlier bin (3.474 um; published 2857 +- 56 ppm) reads 2866 to 2883 ppm in the four replicas: with
    the published column mask it is not an outlier in any of them.
  - The orbit held in the channel fits moves every depth: with the survey's white-light orbit (a/R* 11.366,
    88.105 deg, b 0.376) in place of the published one (11.57, 88.40 deg, b 0.323), the same light curves
    read +18.5 ppm higher (scatter 3.9 ppm over the channels).
  - These parts were measured on different bases (132 replica bins with limb darkening free, an earlier
    survey orbit) and are not summed. The split of the offset on one set of light curves is in "WASP-166b
    offset ladder". The published orbit is the paper's own white-light fit, not a literature orbit.
- **WASP-15b through the driver from raw data (Stage 1-3 revision 3)** [M, `data/inhouse_reductions/WASP-15b/
  compare.json`; `baseline_w15/driver_vs_base.log`, `stellar_step.log`, `driver_offset.log`].
  - Pass on both detectors: median 0.28 and 0.28 sigma, no bin beyond 2 sigma of 30 and 30, error ratio 0.93 and
    0.94, offset -59 and -56 ppm, slope +5 +- 48 and -53 +- 46 ppm/um. Error multipliers 1.26 and 1.32 (white
    light 1.68 and 1.60); the shortest chain is 44 autocorrelation times. The run took 41 minutes on 32 CPUs.
  - Against the setting-steps base, Stage 3: NRS1 is the same spectrum on columns 600-2039 (median difference
    0); 218 columns differ by a constant flux factor (4 % at most, column 1007) with depths equal to 3 ppm, so
    the window start at column 600 changes no depth. The white light curves differ by 7 ppm in the mean and
    0.6 ppm in scatter. NRS2 differs as its three settings predict (white light curve scatter 34 ppm).
  - The column rule masks 42 of 1440 columns (NRS1) and 47 of 2035 (NRS2).
  - The offset, by one least-squares recipe on our light curves: -55 (NRS1) and -66 ppm (NRS2) under the
    published orbit, -63 and -65 ppm under our own.
  - The NRS1 offset split, same least-squares recipe and published orbit [M, `baseline_w15/offset_close.log`]:
    the setting-steps base is -27.0 ppm with u2 free (the baseline's NRS1 rule; the cosmic rays the published
    Stage 1 left in, `errors_found.md` item 1). The driver's light curves read -29.1 ppm by that rule, so
    the column rule and the window start add 2.1 ppm. Holding u2 at the model, the survey's rule, moves the
    driver's light curves to -54.8 ppm (-25.7 ppm; -20.4 ppm on the base's light curves). Our stellar
    parameters are inside that: -7 ppm with u2 fixed (6300 K and log g 4.35 against the files' 6371 K and
    4.18), 0.0 ppm with u2 free. Nothing is left unassigned.
  - An outside review of the change found two bugs, both fixed before any other visit ran
    (`notes.md` "Outside reviews"): the trace filter repeated an edge
    column, so a flagged trace pixel there could be missed (the lists of this visit are the same with the fix),
    and `compare.json` could record the new revision for fits of an older Stage 3 run. The revision is now 4.
- **WASP-15b through the driver again, at Stage 1-3 revision 4 and 18 cores (the first visit of the queue)** [M,
  `data/inhouse_reductions/WASP-15b/compare.json`].
  - Pass on both detectors: median 0.30 and 0.29 sigma, no bin beyond 2 sigma of 30 and 30, error ratio 0.93 and
    0.94, offset -59 and -55 ppm. The shortest chain is 42 autocorrelation times. The run took 52 minutes.
  - Stages 1 to 4 repeat exactly. All 14 arrays of the NRS1 Stage 3 spectra are identical to the revision 3 run
    at 32 cores. The light curves of both detectors and both bin sets are identical, flux, error and mask; only
    the 11 joined upper edges of the science bins moved, by 1e-6 um. So the edge join changed no column, and the
    core count changed no flag on this visit ("Mismatches not shown to be errors").
  - MIRI LRS repeats bit for bit through Stage 5 when the whole run is redone (WASP-39b, the first-group control
    above).
  - The bin files equal the edges inside the light-curve files.
  - **The fits differ from those of the revision 3 run, with the same seed.** The white-light orbits differ in the fifth digit
    (a/R* 7.54851 against 7.54825 on NRS1), and the science depths by at most 4.2 ppm (NRS1) and 5.6 ppm (NRS2),
    0.08 of a bin error at most; the mean moves by 0.1 and 0.6 ppm. The control files are the same.
  - **Cause: the inputs of the two runs were not equal to the last digit; the fits themselves repeat exactly** [M,
    `records/reduction_checks/seed_repeat/same_seed.py`, `same_seed.log`]. The NRS1 white-light fit made twice more from its Stage 4 files gives
    the production samples bit for bit. So do the whole Stages 4 and 5 (white light) made five days apart, on both detectors. With one
    limb-darkening coefficient changed by one part in 1e9, the chain takes another path and every sample differs; the medians move by at
    most 0.04 of an error. A Markov chain turns any change of its input, however small, into its own sampling scatter, which is what "Seed repeat of the
    fits" measures (1.1 to 2.7 ppm rms, 5.6 ppm at most). The two old runs did differ in input: 11 bin edges moved by 1e-6 um.
    That the white-light input differed too is inferred: the older files are not kept [I]. Nothing to repair.
- **Limb darkening, second coefficient free or fixed (WASP-15b)**
  [M, `records/reduction_checks/baseline_w15/limb_step.py`, `limb_step.log`; least squares on the R = 100 light
  curves of the setting-steps base, fixed minus free, in the published bin errors].
  - The survey holds both quadratic coefficients at the model. The baseline's NRS1 file holds u1 and leaves u2
    free; its NRS2 products hold both.
  - NRS1: mean -18.0 ppm, scatter 20.3 ppm, largest bin -57.6 ppm (1.30 sigma, 3.561 um); the fitted u2 is
    0.030 below the model (median; range -0.128 to +0.021).
  - NRS2: mean +0.2 ppm, scatter 27.1 ppm, largest bin -50.4 ppm (0.71 sigma, 4.643 um); fitted u2 +0.008
    (range -0.085 to +0.193).
  - What a free offset per detector cannot absorb is small: the slope of the change is -2.3 +- 34.9 ppm/um
    (NRS1) and -7.0 +- 33.3 ppm/um (NRS2), and the SO2 band (3.95-4.15 um) moves by -1.9 ppm (0.06 sigma)
    against the bins beside it.
  - A free u2 raises the depth error by 6 % (median, both detectors).
  - Limits: unweighted least squares with the orbit held, not the full fit; one visit, one star (6400 K).
  - An outside review found both rules in published work (fixed both: HAT-P-30b, HAT-P-12b, Carter & May et al.
    2024 across four modes; u1 fixed and u2 free: WASP-15b in Eureka!, HD 189733b; both fitted: WASP-166b) and
    recommended u1 fixed and u2 free, with moderate confidence, because the baseline does it
    [`notes.md` "Outside reviews"]. The maintainer decided: both
    stay fixed.
- **SOSS pilot with Eureka! 1.4 as shipped (WASP-39b 1366/1, WASP-96b 2734/2)**
  [M, `records/reduction_checks/soss_pilot/result.json`, scripts and settings beside it]. Both visits were reduced
  from raw data in orders 1 and 2, with fixed ExoTiC-LD limb darkening and the survey's priors.
  - Pass bar (median |z| below 0.5, under 5 % beyond 2 sigma, error ratio 0.7-1.4), after one constant offset:

    | Visit, reference | Order | Bins | Offset (ppm) | Median abs z | Error ratio | Pass |
    |---|---|---|---|---|---|---|
    | WASP-39b, Carter et al. 2024 R100 | 1 | 108 | +21 | 0.459 | 1.16 | yes |
    | WASP-39b, Carter et al. 2024 R100 | 2 | 27 | +15 | 0.539 | 1.12 | no |
    | WASP-39b, Feinstein et al. 2023 | 1 | 266 | -42 | 0.535 | 1.35 | no |
    | WASP-39b, Feinstein et al. 2023 | 2 | 65 | +8 | 0.510 | 1.41 | no |
    | WASP-96b, Radica et al. 2026 R300 | 1 | 359 | +82 | 0.490 | 1.21 | yes |
    | WASP-96b, Radica et al. 2026 R300 | 2 | 91 | +252 | 0.377 | 1.24 | yes |
    | WASP-96b, the survey's R300 file (order 1 from 1.02 um) | 1 | 305 | +94 | 0.513 | 1.21 | no |

  - Chain noise alone moves the median by 0.03 (0.539 against 0.510 for the same bins at two chain lengths), so
    five of the seven verdicts are within the noise of the line. Only WASP-39b order 1 against Carter et al. and
    WASP-96b order 2 are clear of it. The WASP-96b chains are under the survey's floor (17.6 and 19.5
    autocorrelation times against 20).
  - WASP-96b order 1 has structure the bar does not see: a slope of +212 +- 34 ppm/um, and +163 +- 32 ppm at
    1.7-2.8 um after the offset. Refitting with the published orbit leaves it (+235 to +230 ppm before the
    offset), so the orbit is not the cause. WASP-39b shows no such excess. The cause is not found.
  - The WASP-96b order 2 offset is our orbit: with the published mid-time, a/R* and inclination the depth
    difference falls from +206 to +15 ppm (0.6-0.75 um) and from +268 to +92 ppm (0.75-0.9 um). The order 2
    white-light fit constrains the orbit weakly (a/R* 8.742 against 8.989).
  - Our errors are 1.1 to 1.4 times the published ones.
  - What the published SOSS reductions do and Eureka! 1.4 cannot [I, from its source]: a group-level 1/f
    correction with a scaled trace, scaling of the SOSS background model, masking of zeroth-order contaminants,
    and the decontamination of the two orders.
  - The gain-map defect (`errors_found.md` item 5) acts on this subarray too; its effect on depth was not measured.
  - Verdict: not a pass. By the rule in `methods.md`, the SOSS visits go through exoTEDRF for Stages 1-3, with
    our own light-curve fits.
- **SOSS: the one-choice tests published with the HAT-P-12b reduction** (Zenodo 19356398, Heinke et al. 2026,
  1281/3, exoTEDRF 2.0.0, jwst 1.12.5, 195 bins at R = 125) [M, `records/reduction_checks/baseline_soss/
  record_19356398/`: `tweaks.py` reads the record's own spectra; nothing of the record was rerun]. Each test
  changes one choice of the record's standard reduction; the numbers are test minus standard over all 195 bins:
  mean (ppm), rms (ppm), median and largest |difference| in units of the standard's error.
  - Limb darkening fitted in every bin: +214, 230, 2.44, 4.65. Limb darkening fixed in the white light curve as
    well (the survey's rule; the standard fits it there and fixes it per bin): -127, 132, 1.56, 2.66. Both are
    mostly a constant offset.
  - 1/f correction at group level skipped: -115, 152, 1.24, 2.98 (order 2 alone: -208 ppm). At integration
    level skipped: -6, 46, 0.22, 1.32.
  - Two occulted spots in the fit: -182, 188, 2.03, 3.54. One spot: +30, 39, 0.27, 1.10.
  - Baseline: parabola -8, 106, 0.62, 3.04; slope +6, 26, 0.17, 0.91; PCA terms -9, 27, 0.20, 0.79.
  - 1/f method (three variants): rms 63 to 74, median 0.26 to 0.29, largest 2.7 to 2.9 (at 1.91 um).
  - Background (three variants): rms 10 to 33, median 0.06 to 0.07. Aperture width optimised (36 against 35
    pixels): rms 12, median 0.07.
  - ATOCA extraction and the contaminant interpolation are on a slightly different wavelength grid, so they
    have no exact-bin comparison; matched by index, ATOCA differs by up to 8.5 errors in a few order-1 bins
    from 2.4 to 2.8 um and by a median of 0.16 elsewhere.
  - What this settles [I]: the group-level 1/f step and the limb-darkening treatment move a SOSS spectrum by more
    than its errors; the 1/f variant, the background method, the aperture width and a linear baseline do not.
  - Not on disk: the fit posteriors and the notebooks' outputs, so no fitted value can be read; no repeat of a
    fit, so sampling noise is not separated from the smallest differences (7 to 12 ppm rms).
  - The record's settings are tabled in `settings_standard.csv` (147 rows) and `bins_standard.csv`; the draft
    exoTEDRF configuration is compared with the record's key by key in `draft_vs_record.csv`.
- **SOSS replica: the HAT-P-12b record rerun from raw data on its own software** (Zenodo 19356398, Heinke
  et al. 2026, 1281/3; exoTEDRF 2.0.0, jwst 1.12.5, CRDS context 1293) [M,
  `records/reduction_checks/baseline_soss/replica/`: scripts, configuration and `logs/`]. Verdict: worked for
  the second pass; the first pass is tested in the next entry.
  - Scope: the record's standard configuration, fed the record's own first-pass products (pixel flags, white
    light curve, trace centroids). The first-pass configuration is not in the archive, and every survey
    visit needs a first pass: the next entry tests one.
  - Stage 3 spectra against the record's (`logs/stage3_vs_record.log`): wavelengths and NaN pattern identical.
    Median fractional difference: flux 1.1e-7 (order 1) and 5.4e-7 (order 2), flux error 7.9e-4 and 1.1e-3.
    Worst single point, as a fractional difference: flux 0.025 and 0.20, flux error 3.3 in both orders.
  - For scale, the record's own first pass against its standard run (`logs/validate_compare_stage3.log`):
    flux median 7.0e-5 and 4.0e-4, worst 0.019 and 0.20. Our medians are 600 times closer; our worst order-1
    point is not closer.
  - Light curves at the record's 151 + 44 bins (`logs/lightcurves_vs_record.log`): white curve, median
    difference 2.5 and 9.7 ppm, largest 48 and 54 ppm; binned curves, median of the bin medians 2.1 and
    2.4 ppm, largest point of the worst bin 1522 and 1391 ppm.
  - Depths, both Stage 3 products through one least-squares fit (`fit_lightcurves.py`,
    `logs/fit_replica_vs_record_lsq.log`): white 19032 against 19029 ppm (error 47) and 19119 against 19116
    (error 62). Bins: median |difference| 3.3 and 4.2 ppm; largest 51 ppm (0.63 sigma, at 0.967 um) and 35 ppm
    (0.24 sigma). The fit is not the record's sampler: on the record's own Stage 3 it returns the published
    depths to a median of 3.0 and 5.2 ppm, at most 14 and 25 ppm (`logs/fit_record_stage3.log`).
  - The raw files are not the record's. MAST now serves the visit in files of 86, 84 and 84 integrations
    (written 2026-10-02); the record's flag files hold 94, 94 and 66. What the new split does:
    - Flux errors differ in five blocks set by the two splits, from -0.59 % to +0.49 % [M,
      `logs/stage3_vs_record_location.log`]. Mechanism [I]: the ramp fit takes its Poisson variance from a
      median rate over the whole file, so a file with more in-transit integrations gets smaller errors. For
      the four blocks above 1e-4 the white flux predicts the sign, and 1.3 times the size
      (`logs/check_error_blocks.log`).
    - 13 % (order 1) and 14 % (order 2) of the summed squared flux difference lies within 2 integrations of a
      file end (8 % of the integrations). The rest is not attributed.
  - Fitting the ramps of one file alone gives bitwise the same slopes as fitting it beside another
    (`logs/timing.log`, a 24-integration sample), so Stage 1 can run one process per file after the jump step.
  - Departures from the record's run, all in the runner (`run_replica.py`): raw files are opened as ramp
    models (the record's path stops on today's files, `errors_found.md` item 15); intermediate files are not
    saved; Stage 1 is split at the jump step; the ramp fit runs one process per file with no worker pool. That
    the record's pool of workers gives the same numbers is inferred [I].
  - Cost on one CPU (`logs/part_*.log`): Stage 1 44.5 min, of which the time-domain jump step 25.5 min, peak
    memory 100 GB; Stage 2 4.1 min; Stage 3 1.2 min; 24 GB of disk, 18 GB of it the files between the two
    halves of Stage 1.
  - CRDS: the paper names context 1290 and the code forces 1293; both resolve to the same reference files for
    this visit (`errors_found.md` item 11).
  - The scripts in the records take the work folder as an argument; the run of record had it fixed. After that
    edit, a dry run of each part and the input search of every part were repeated; the stages were not rerun.
- **SOSS, both passes from raw data (HAT-P-12b 1281/3): a first pass of our own moves no depth by more than
  0.13 sigma** [M, `records/reduction_checks/baseline_soss/twopass/`: scripts, configuration files, `logs/`,
  `fit/`; the five shared comparison scripts are in `replica/`]. Verdict: worked for the survey's use; the
  record's own first pass is not reproduced.
  - No source gives the first-pass configuration. The record's README describes the standard run, the paper
    says only that a full first pass came first, and Radica et al. 2023 describes one reduction with no first
    pass [M, `records/planet_papers/pdf/heinke_raw.txt` lines 296-300, `radica23.txt`].
  - The record's `first_run` files are dated one day before CRDS context 1293 was delivered, so its first pass
    ran on an older context; 1290 selects the same reference files (`logs/crds_dates.log`).
  - Three first passes, Stage 3 flux against the record's `first_run` spectra as a median fraction, order 1
    and order 2 (`logs/compare_stage3_fp*_vs_record_first_run.log`). Scale: the replica against the record's
    standard run is 1.1e-7 and 5.4e-7; the record's first pass against its standard run is 7.0e-5 and 4.0e-4.
    - A, the standard configuration with the three first-pass inputs unset (white light curve, pixel flags,
      trace centroids): 3.3e-5 and 2.0e-4.
    - B, A without the integration-level 1/f step: 2.1e-4 and 1.4e-3. Rejected.
    - C, A run again with A's own centroids file given to every stage: 7.4e-6 and 6.1e-5. The closest, and
      still 65 and 113 times the replica's scale.
    - A run with all three inputs in every stage (our second pass): 7.1e-5 and 4.0e-4, so that is not it.
  - A and C match the record's first-pass white light curve to a median 2.8 and 3.0 ppm, its smoothed light
    curve to 2.8 and 2.6 ppm, and its order-1 centroids to 0.00025 and 0.00008 pixel
    (`logs/compare_firstpass_fp*.log`).
  - What is left of C's difference is not identified. It changes from integration to integration within a
    column, so a reference file or a change of the baseline integrations is unlikely [I]. The trace masks of
    the 1/f step, from our centroids and from the record's, differ in 1 column of order 1 and 8 to 17 of
    order 3 (`logs/diagnose_project_fp*.log`, `diagnose_maskedges.log`).
  - Second pass fed with A's products, against the record's standard run (`logs/sp_*`): Stage 3 flux 6.4e-7
    and 6.8e-6 (replica 1.1e-7 and 5.4e-7); white light curves 2.6 and 9.8 ppm (replica 2.5 and 9.7).
  - Depths through the same least-squares fit (`logs/fit_secondpass_vs_*_lsq.log`): against the record's
    Stage 3, median |difference| 3.0 and 5.2 ppm, largest 40 and 38 ppm (0.50 and 0.37 sigma); the replica gave
    3.3 and 4.2, largest 51 and 35. Against the replica: median 0.5 and 0.9 ppm, largest 10.4 and 13.5 ppm
    (0.128 and 0.131 sigma). That is the whole cost of using our own first pass.
  - Not run: a second pass fed with C's products (it can gain at most that 0.5 and 0.9 ppm); C with a white
    light curve in Stage 1; other jump settings; contexts older than 1290; the paper's older raw files.
  - Cost of one pass from raw data on three CPUs: about 50 minutes (Stage 1 to the jump step 32 to 35 min at
    100 GB of memory, the ramp fits 10.5 min at 29 GB a file, Stage 2 4 min, Stage 3 1 min) and a 21 GB disk
    peak (`logs/*_part_*.log`).
  - A rerun needs one edit: the drivers call every script from the work folder given as their argument,
    while two scripts here import the shared comparison code from `replica/`. The run of record had all
    scripts in one folder.
- **PRISM replica, first rung** (Zenodo 17295045, Schleich et al. 2025): the record's Stage 4 reproduces its 293
  light curves exactly, and least-squares Stage 5 matches its depths to 23 ppm rms (0.05 of an error), the
  minimiser's stopping point; emcee agrees to 11 ppm rms [M]. Not taken further: PRISM was dropped ("PRISM
  baseline form and why PRISM was left out"). Record in git history (`git show 442aa4b:records/reduction_checks/baseline_prism/`).
- **Bin width: fits at about R = 200 binned down, against the direct R = 100 fits** [M,
  `records/reduction_checks/r100_binning/`]. The published-bin fits of the two G395M visits are 2 to 2.2 times
  finer than the science bins and come from the same Stage 3 spectra.
  - WASP-166b (128 fine bins, 58 compared): binned minus direct has mean +0.3 ppm and slope +1.2 +- 3.1 ppm/um;
    the binned error is 0.99 of the direct one.
  - HAT-P-12b (114 fine bins, 58 compared): mean +0.4 ppm, slope +1.3 +- 6.4 ppm/um; error ratio 1.00.
  - Per bin the two differ by 0.45 and 0.39 of a bin error (rms). The fine bins do not tile the science bins,
    so a shared fine bin brings in light from the neighbouring science bin [I for the cause].
  - Verdict: no offset or tilt from fitting at R = 100 at this factor of two. The four G395H visits have
    published bins equal to the science bins and test nothing. The detector's own resolution is the next entry.
- **Bin width: every detector column fitted and its depths binned down, against fits of the R = 100 light
  curves** [M, `records/reduction_checks/r100_binning/native_fit.py`, a CSV and a log per detector]. Both arms
  start from the production Stage 4 spectra and use least squares with one model: a transit times a line, the
  production orbit and each science bin's fixed limb darkening. The rebuilt R = 100 light curves equal the
  production ones (same masks, relative difference under 6e-7).
  - Column depths averaged by flux, minus the direct fit (mean in ppm; slope in ppm/um; rms and largest
    difference in direct bin errors):
    - WASP-166b NRS1 (G395M, 1204 columns in 58 bins): -0.00 +- 0.09; -0.01 +- 0.14; 0.017; 0.045.
    - HAT-P-12b NRS1 (G395M, 1208 in 58): -1.41 +- 1.07; -2.29 +- 1.65; 0.076; 0.472.
    - WASP-15b NRS1 (G395H, 1367 in 30): +0.95 +- 0.51; -2.94 +- 1.84; 0.061; 0.300.
    - WASP-15b NRS2 (G395H, 1963 in 30): -1.26 +- 1.68; -1.45 +- 4.37; 0.124; 0.401.
  - Averaged by inverse variance the means are +0.06, -1.00, +0.82 and -1.50 ppm, and the largest bin
    differences 0.154, 0.339, 0.320 and 0.508 bin errors. The binned-down error is 0.96 to 0.98 of the direct
    one (median).
  - The differences left are the outlier clip, not the order of the two steps: a column is clipped by itself
    and the mean of the columns by itself, so the two arms drop different integrations. On one shared mask per
    bin the rms is 0.004 to 0.012 of a bin error, the largest bin 0.029, and the means are -0.01, +0.10, +0.22
    and +0.40 ppm. The largest single differences fall from -59.5 to -1.1 ppm (HAT-P-12b, 4.99 um), +14.7 to
    +0.4 (WASP-15b NRS1, 2.85 um) and -34.0 to +2.5 (WASP-15b NRS2, 5.05 um). In each of these three bins the
    clip of the mean drops one integration that no column's own clip drops (0 to 2 column points clipped in
    the whole bin): one integration below 5 sigma in every column, not one bad column.
  - The direct least-squares depths equal the production emcee spectrum to 0.022 to 0.038 of a bin error (rms),
    with errors 1.005 to 1.011 of the production ones.
  - Limits. With a shared orbit, limb darkening and baseline form the model is close to linear in depth, so
    the flux-weighted arm agrees with the direct one to first order by construction: the test checks the order
    of binning and fitting, and the clip. It does not test limb darkening that varies inside a bin (that is
    the known-answer test of the band integration, "Limb darkening: model rows per band"), the production sampler on
    single columns, or anything both arms share. The errors assume independent integrations and columns; a
    robust slope error for HAT-P-12b is about 2.8 ppm/um, not 1.65 (an outside review's number). WASP-39b is
    refused: its fit holds a step for a tilt event, which this recipe does not model.
  - Verdict: WORKED, for G395H and G395M with the survey's fixed limb darkening. On these three planets and
    four detector spectra, fitting the R = 100 light curve gives the depths of fitting columns and binning
    down: means within 1.5 ppm, no slope, every bin within 0.51 of a bin error, and within 0.03 once the masks
    are shared. The survey keeps fits at R = 100. Not shown: the other modes, and free limb darkening, where
    Carter, May et al. 2024 find 110 +- 29 ppm between the two orders on G395H and 37 +- 27 ppm with fixed
    coefficients (`extensive_methods.md` "Notes from the published recipes").
- **PRISM baseline form and why PRISM was left out** (Zenodo 17295045, WASP-39b 1366/4; least squares only) [M].
  The record's quadratic time baseline against a line with a ramp: the white light curve prefers the ramp (BIC
  193-546), but a ramp free in every channel is not pinned down by least squares (two starts disagree by 155 ppm
  rms per channel), and a line alone shifts the blue depths by +138 +- 49 ppm. Verdict: the maintainer dropped
  the mode. It was one visit, whose band SOSS, F322W2 and G395H cover at higher resolution, and its saturated
  0.63-2.06 um columns need a rule no other mode needs (`methods.md` "Data"). The ramp question is settled
  for every mode by the ramp rule ("The ramp choice: three test rounds, then one rule"). The check folder
  and the register's PRISM rows were removed; both are in git history (`git show 442aa4b:records/reduction_checks/baseline_prism/`).
- **NIRCam pilot: WASP-39b F322W2 (1366/2) from raw data against the ERS record (Zenodo 10161743)** [M,
  `records/reduction_checks/baseline_nircam/pilot_f322w2/`: `scripts/`, `logs/`, `results/`]. Eureka! 1.4 with the
  ERS control files, Stages 1-4 from the uncal files; depths by least squares on the record's 49 bins with the
  orbit and limb darkening of Carter et al. 2024. The same fit on the record's own light curves returns its
  table to +1.0 ppm in the mean and 1.7 ppm rms (`lsq_record.log`).
  - Result: ours minus the record -14.3 ppm in the mean, 39.7 ppm rms. By the pass bar's statistics: offset
    -13.2 ppm, median 0.18 sigma, no bin beyond 2 sigma, error ratio 1.05 (`results/lsq_replica.csv`). Every arm
    below passes the same statistics (median 0.13 to 0.22 sigma), so the bar decides none of the choices.
  - One setting at a time, depth step against the replica as mean, rms and largest bin (`steps_*.log`):
    - gain-map repair: 0 (the current gain file is uniform on this detector);
    - gain-map and median-frame repairs: -1.9, 11.6, -81 ppm (-1.03 sigma at 3.206 um);
    - `dqmask True`: 0 (jwst 2.0.1 already sets DO_NOT_USE pixels to NaN);
    - `bg_method mean` +0.3, 0.7; `bg_hw 13` +1.8, 3.9, +12 ppm;
    - `nfiles 1` (the median frame from the first file only) against 4: -24.7, 5.7, -31 ppm (-0.43 sigma);
    - pipeline wavelengths against the record's cubic: -1.9, 32.9, -63 ppm (-0.80 sigma);
    - no flat: +2.9, 4.0; `spec_hw 5` against 9: -2.9, 15.2, +34 ppm (0.37 sigma);
    - `minimum_sigclip_groups 10` against 100: 0.0, 2.5, +10 ppm;
    - a 30 min start trim: +6.3, 10.0, +36 ppm (0.45 sigma); MPS-ATLAS set 1 limb darkening: -22.9, 3.4.
  - Group-level background in Stage 1 (the record used none): column by column -9.2, 15.4 ppm, with the
    white-light scatter at 418 against 404 ppm; with row by row added -28.1, 19.5, -71 ppm (-0.87 sigma),
    scatter 332 ppm. 89 to 95 % of the mean square of either step lies between amplifiers
    (`steps_item1.log`): the row levels come from columns 1724-2043, in one amplifier, where the trace still shows.
  - The median-frame repair harms one bin on this mode: pixel (838, row 34) is unflagged and a stable 9 % above
    its neighbours. The repaired test clips it from the median frame, and the column's flux relative to its
    neighbours then differs out of and in transit (0.9895 and 0.9949; 1.0115 and 1.0126 without the repair)
    (`both_column838.log`).
  - What the record did that its control file and paper do not say: half-width 5 (`errors_found.md` item 11),
    a flat equal to 1 and gain file 0056, the references of late 2022. With those three the absolute flux
    agrees to 0.7 % (ratio 0.805 without) [M for the aperture; I for the references, since jwst 2.0.1 cannot
    run that context].
  - Cause of the depth differences: flagged pixels. The record kept DO_NOT_USE pixels (Ahrer et al. 2023 mask
    only NaN pixels in the long-wave channel); jwst 2.0.1 sets them to NaN. Leaving out the 351 columns with
    such a pixel in the aperture takes the rms from 40.4 to 29.1 ppm; leaving out 38 random columns gives 39.4
    to 41.2 ppm (`steps_controls.log`). With the record's three settings and the 38 most discrepant columns left
    out of both, 16.9 ppm rms and 0.36 sigma at most (`steps_era_excl.log`). That 17 ppm is not explained.
  - Pipeline wavelengths (specwcs_0259) minus the record's cubic: -0.3 nm at column 4 to -2.9 nm at column 1100
    (`wave_check.log`).
  - A Stage 1 `bg_row_by_row True` turns the broken Stage 3 row-by-row step on (`errors_found.md` item 14).
  - Verdict: worked, and the four open choices are decided (`extensive_methods.md` "Where a setting comes from").
    Limits: one visit; the record holds no Stage 1-2 products; no F444W pilot was run; F444W was
    checked by the visits themselves (WASP-107b F444W passes). `nfiles` is now 1000 (every file) on NIRCam; NIRSpec was
    to follow at its next Stage 1-3 change (decided) and still has 1.
- **NIRCam replicas, Stage 4 only** [M, `records/reduction_checks/baseline_nircam/`]: the record's own Stage 4
  control file under Eureka! 1.4, on the record's Stage 3 spectra, one core.
  - F322W2, WASP-39b (Zenodo 10161743, 49 channels at R = 100, 366 integrations): flux identical on all 17,912
    kept points; errors agree to 4e-16; the same 22 points are masked; the limb-darkening tables agree to 3e-6
    (`compare_lc_f322w2.log`, `compare_extra_f322w2.log`). The bin edges were written from the published file, so
    their agreement is not a test. The record has no white light curve.
  - F444W, GJ 341b visit 1 (Zenodo 10572758, 55 channels, 4352 integrations): the published normalised light
    curves equal ours divided by their mean, to 3e-16 in flux and in error (`compare_f444w_lc.log`).
  - Control-file changes, all printed by `run_baseline.py`: renamed keys, the paths, `mad_sigma None` (a column
    test the records' Eureka! did not have), and `inst` set on the meta object because a control-file `inst`
    line crashes the 1.4 reader.
  - What no record allows [I, from the files on disk]: no NIRCam record holds Stage 2 products, so Stage 3 cannot
    be rerun from a published input; the F322W2 record has no Stage 3 or Stage 5 control file that made its
    files (the ERS control file has `xwindow [4, 1704]`, the file spans columns 4 to 1723); the WASP-80b record
    (Zenodo 25105532) holds control files and spectra only. So the NIRCam recipe is tested from raw data against
    published spectra, not stage by stage.
  - Not run: any Stage 5 fit.
  - The summary "Stage 4 MAD" line (4093 ppm here, 3636 ppm in the record's log) measures two different things,
    and changes no light curve or depth. The record's Eureka! (run 2023-05-09) took the point-to-point MAD along
    wavelength in each integration; 1.4 takes it along time in each column (Eureka! commit 7340e885, first
    released in v0.10). On the record's Stage 3 spectra the two recipes give 3635.69 and 4092.77 ppm [M]. A
    summary MAD from a log older than v0.10 is not comparable with a 1.4 one; the per-channel values are.
- **NIRCam settings against the published baseline** [M, frozen driver copy whose Stage 4 matches production bit
  for bit on HD 209458b (`h209_clip.log`; no such check is logged for WASP-39b or HD 189733b)]. Verdict:
  `maxiters` 20 and `skip_srctype` True adopted (no change); `box_width` 5, `lsq_tol` 1e-6 and `bg_thresh`
  [5,5] / `window_len` 13 kept.
  - `maxiters` 20 (from 10): light curves and clip masks identical on WASP-39b and HD 209458b; no NIRCam Stage 4
    log reached 10 passes, so F444W is unchanged by that log check [I].
  - `box_width` 20 (from 5): moves three WASP-39b bins by -51, +22 and +17 ppm (-0.55, +0.27, +0.17 of an error)
    and the pass bar still passes. Box 5 clips the largest residual of each (4.2-5.7 sigma); a 20-point box spans
    27 min at 80.8 s and smears the contacts. On HD 189733b (2-3 s cadence) box 5 keeps one point at mid-ingress whose
    excess over the transit is about 4e3 ppm: about 1.6 ppm in depth, 0.06 of an error [E, review]. Box 5 is
    less sensitive at fast cadence (a lone spike must reach about 5.6 sigma against 5.1 at box 20, since the box
    mean holds the point). Kept at 5 for one rule across NIRSpec and NIRCam; the effect is small either way.
  - `skip_srctype` True: Stage 2 arrays and Stage 3 output identical on one HD 189733b segment; only header entries
    change, so `stage3_revision` is not raised. `skip_bkg_subtract` is inert (jwst skips the step with no
    background exposures).
  - `lsq_tol` 1e-8 against 1e-6: starting depths within 0.25 ppm; emcee at 1e-7 moves 3 bins by 0.02-0.03 of an
    error with no common sign.
  - `bg_thresh` [5,5] / `window_len` 13 (the WASP-80b files; ERS [7,7] / 7): not measured, stopped at the disk
    floor; it needs about 15-30 GB on an HD visit whose raw files are on disk.
  - Same seeds gave identical emcee output on 3 bins, which disagrees with "Seed repeat" (moves not seeded):
    checked: the moves are seeded, and equal inputs repeat bit for bit ("WASP-15b through the driver again").
- **NIRCam wavelength solutions of the comparison references** [M unless tagged,
  `records/reduction_checks/nircam_wavelength/`: `nircam_wavelength.log`, `pin_references.log`,
  `crds_specwcs_history.log`, `cross_reduction_test.log`].
  - Our bins sit on Eureka!'s built-in polynomial (`poly_wavelength True`), unchanged since October 2022: our
    Stage 3 `wave_1d` equals it to 0 nm on WASP-39b F322W2 and HD 189733b F444W. The current CRDS maps (specwcs
    0259, 0242) differ from it by at most 3.0 nm.
  - The CRDS maps before 2023-09-08 (specwcs 0060, 0059) were off by -47.5 to +4.6 nm (F322W2, largest at the
    blue end) and -0.1 to +26.4 nm (F444W, largest at the red end), the error Zhang et al. 2025 report.
  - On the polynomial, or within 3 nm of it: the WASP-39b reference (its ERS Stage 3 file leaves the key out; its
    archived wavelengths equal Eureka!'s polynomial to 2e-4 nm), the WASP-80b and WASP-107b references (their Stage 3
    files set `poly_wavelength True`), Zhang et al. 2025 [I, SPARTA's 2024 map], and Beatty et al. 2024 [I, Pegasus bins
    the WASP-107b columns as the polynomial does]. Largest effect 3 ppm, 0.1 of an error.
  - On the old map: Xue et al. 2024 (HD 209458b) [I: its first F322W2 bin starts below the polynomial's range;
    a cross-reduction scan gives 0.65-0.70 of the old map's shift, with about 0.3-0.5 of systematic error].
    The shift reaches 49.6 nm (1.24 bin widths, up to 89 ppm or 2.1 errors at 2.38 um) in F322W2 and -28.5 nm
    in F444W (F444W by inference from the same run only).
  - Verdict: the two Xue references are re-placed on our columns as the MIRI ones are, and `targets.toml` points
    at `F322W2_Xue_pinned.csv` and `F444W_Xue_pinned.csv`. The Zhang references are left as published.
- **HD 189733b F444W (1633/5) through the driver: first run stopped at the white-light chain floor** [M,
  `data/inhouse_reductions/HD189733b_F444W/`: `stage_log.jsonl`, `ecf/`; `records/reduction_checks/HD189733b_checks/`:
  `white_chain.py` and `.log` (the fits), `channel_chain.log`, `trial_fit.py` (renders the trials as the driver
  does), `reference_match.py` and `.log`; the Stage 5 folders are not kept in git]. The run below was compared
  against Fu et al. 2024 analysis A (`pass_bar_references/HD189733b/F444W_Fu.csv`, 56 bins; it equals their Zenodo
  record 11459715 to 0.05 ppm in depth and error, 4e-6 um in the edges); the reference is now the uncorrected Zhang
  et al. 2025 spectrum (`F444W_Zhang.csv`, 22 bins of 50 nm, 21 inside the fit band; `extensive_methods.md`
  "Accepting a spectrum"). No spot window: the paper sees no starspot
  crossing in this visit. Stage 1 at `f9dad58`, the rest at `7feae1e`; nothing between them touches the NIRCam
  path.
  - Stages 1-4 ran on 12 CPUs (`maximum_cores` 12): Stage 1 51.4 min, Stage 2 1.8 min, Stage 3 6.2 min, Stage 4
    0.7 and 1.4 min; peak 54.9 GB in the target folder (uncal 8.3 GB). 7,877 integrations, 660 removed by the
    30 min start trim; the static-flag rule masks 93 columns; no bin dropped on either grid. Trace screen 5.7
    sigma at integration 1683 (limit 8); white-light residual screen 4.0 (limit 7).
  - White light, 6,000 steps (4,000 kept): the ramp lowers the BIC from -88963.85 to -88994.44 (30.6, above the
    margin of 10), so the ramp fit is kept; its chain is 19.75 autocorrelation times long and `white_fit.py`
    refuses it (floor 20). Slowest: c0 and c1 19.8, r0 20.3; the orbit 24.8-27.8; the linear fit 57.6. Ramp
    fit: t0 2459817.000537 BJD_TDB, a/R* 8.8968 +- 0.0125, i 85.728 +- 0.013 deg, Rp/R* 0.155957, scatter
    multiplier 4.64, r0 3.1e-4, r1 45.2 per day. Fu et al. give a/R* 8.88 +- 0.01 and i 85.714 +- 0.01 (about
    1 sigma). The linear fit's a/R* and i are within half a sigma; its Rp/R* is 0.156043 (+27 ppm in depth).
  - The same ramp fit at 14,000 steps (12,000 kept, same seed): 27.3 autocorrelation times, but the time of c0,
    c1, r0 and r1 grows with the chain (c0 202 steps at 4,000 kept, 439 at 12,000; r1 174 and 372), while a/R*,
    i, t0 and Rp/R* stay at 145-195 steps. The baseline and ramp are not converged at either length, so 27.3 is no
    stable margin. The orbit moves by 1.6e-5 in a/R*, 4e-5 deg in i, 2.5e-6 in Rp/R* and 0.01 s in t0; r1, which
    the channels hold fixed, moves from 45.2 to 46.2 per day. 21.6 min on one CPU.
  - One science channel (3.97-4.01 um, number 12) with that orbit and r1 fixed, 6,000 steps: 83 autocorrelation
    times, scatter multiplier 1.44; 9.5 min on one CPU. So the channels clear the floor that `compare.py` applies.
  - Not run then: the other channels and the pass bar. From the channel's 9.5 min, Stage 5 takes about 30 min
    (science, 25 bins) and 50 min (published grid, 56 bins) on 12 CPUs at 6,000 steps [E].
  - Verdict: decided since. The floor gates the depth and orbit only, not the baseline and ramp ("Chain floor on
    every parameter"); the visit was then finished (`dc15d76`) and is accepted on its slope
    (`accepted_comparisons.csv`).
- **WASP-107b F322W2 slope trace** [M, `records/reduction_checks/WASP-107b_checks/f322w2_slope/` (`logs/summary.log`,
  `s_followup*.py`); least-squares refits of our 100 Stage 4 pub light curves with production errors held, which
  reproduce production to 1.2 ppm rms; refit on `34ffc2e`]. Against Welbanks et al. 2024's fiducial Eureka!
  spectrum the refit fails only the slope: +53.7 ppm/um, 4.5 scaled errors; median 0.29, error ratio 0.82. It
  also fails against their Pegasus (3.9) and tshirt (4.3) reductions.
  - Across the band (blocks -31 to +39 ppm blue to red; 3.4 with both ends removed). Reference equals their file
    and bins; wavelength scale not the cause. No spots (both papers).
  - Their two stated choices each move the slope by about -30: their ExoCTK ATLAS limb darkening (+22.2, 1.86)
    and a quadratic time trend (+23.2, 1.45). Their whole recipe gives +23.3 (1.84) read as linear (their file)
    and -32.7 (2.56) as quadratic (their text); quadratic with our limb darkening +4.5 (0.36). Orbit -6.6, trim
    +7.8, position and width +0.3.
  - Our data choose neither: limb darkening chi-square +8.2 summed (48 channels prefer ours, 52 theirs); a
    quadratic term is rejected (delta BIC +6.4 white light, +604 over the channels, none below 0).
  - F444W (passes, 0.47): their recipe as quadratic reproduces their table (0.96), as linear 2.72; quadratic with
    our limb darkening 3.41. In our recipe the two choices cancel on F444W and not on F322W2.
  - Their record: text quadratic, files linear (`errors_found.md` item 11).
  - Verdict: traced to two stated choices of theirs; accepted by the maintainer (`accepted_comparisons.csv`).
- **LTT 9779b NRS2 slope trace** [M, `records/reduction_checks/paper_differences/ltt9779b/` (first round: `arms.csv` and the logs beside it) and its
  `round2/` (`full_arms.csv`, `direction.log`, `fitprint.log` and their scripts)]. Ours minus Stamer et al. 2026 (their Eureka! spectrum) is tilted by
  -62.2 +- 19.1 ppm/um (3.26 scaled errors, limit 3); the other three checks pass, and so do NRS1 (-41.6 +- 24.4, 1.71) and both NIRISS orders. The
  tilt is about 1.1 times the photon noise of the two spectra added in quadrature. **Cause open: about 55 of 72 ppm/um is unexplained.**
  - The glitch at mid-transit (integrations 856 and 857, up to -6500 and +1900 ppm in white light) is clipped in some bins only, so a slope is read
    here with it out of every bin: -71.5 +- 19.9 (3.59) for the survey's spectrum. It moves our spectrum by at most 0.13 of a bin's error. The
    published spectrum does not hold it (share -0.07 +- 0.18). With it kept, several arms below pass (`full_arms.csv`): that is the uneven clip.
  - Closest replica: their integrations 147-1665, every stated setting, the reference files of their time (mask 0073, superbias 0429): -56.4 +- 14.2
    (3.97), 50 ppm rms about the line. So their stated choices take about 15 of the 72, mostly our superbias scaling, which they do not apply.
  - Not the software: Eureka! 1.1 for Stages 3-4 -54.0 +- 13.6; Eureka! 1.0 with jwst 1.12.2 and CRDS 1303 -61.7 +- 14.6; Stage 1 of Eureka! 1.0 and
    1.1 is the same code.
  - Not the unstated settings: 54 variants of one or a few Stage 1 and 3 settings on 196 integrations, each judged by whether it brings our white light
    curve nearer to theirs (read from their figure). Theirs differs from ours by 77 ppm rms an integration there, and the nearest variant, a mean
    background in Stage 3 (the template default of Eureka! 1.1), leaves 71. In full it gives -54.9 +- 13.9, and all of that template's defaults together
    -61.8 +- 16.6.
  - Not chance: raw counts changed at random by 1, six times, move the slope by 4 ppm/um rms and a bin by 11 to 15 ppm.
  - Not the fit: 17 choices of limb darkening, orbit, transit time, trend, clip and stretch refitted on the replica; none follows the published
    difference from bin to bin and closes the slope. Freeing orbit and limb-darkening shifts together leaves +30 to +50 of the 56 with chi-square down by
    1. Not the bins: a shift by one column makes the match worse (47 to 60 ppm rms).
  - Linearity correction off: -13.8 +- 15.6. Their white light shows that they applied it, so it is not the cause.
  - What points at the published spectrum [I]: it is the outlier of its own paper's three reductions (replica minus each: Eureka! -64.5 +- 15.7,
    second Eureka! -41.6 +- 13.3, Tiberius -9.1 +- 20.4). Its white light curve holds 84 ppm rms an integration that no setting reproduces, against 22
    for chance. Its errors jump by 10-35 % in nine NRS2 bins, where no variant moves ours by more than 2 %; without those bins the slope is -54.3 +- 14.7.
  - Verdict: CAUSE OPEN. Every stated setting, the software, the reference files, the bins, the fit and the likely unstated settings are tested. What
    would settle it is their Stage 1 and 3 control files, or their NRS2 light curves and fit chains; none is public.
- **HAT-P-1b NRS2 slope trace** [M, `records/reduction_checks/HAT-P-1b_checks/nrs2_slope/` (`fitlib.py`, `s0`-`s6`,
  `logs/`); least-squares refits of our 65 Stage 4 pub light curves that reproduce production to 1.6 ppm rms;
  products of the refit on `66d4a26`]. Against Ashtari et al. 2026's Eureka! spectrum NRS1 passes (slope 0.68)
  and NRS2 fails only the slope: +52.0 ppm/um, 4.30 scaled errors; median 0.21, none beyond 2 sigma, ratio 1.04.
  - Their stated choices move nothing: MPS-ATLAS set 2 at 6000 K, log g 4.5, fixed +51.9 (4.33); their joint orbit
    (Table A1) +52.2; both +51.7. Free limb darkening U(0, 1) +70.0 (4.40), Gaussian priors of 0.05-0.20 +64.6 to
    +73.3 (2.8-4.8). Not stated and not the cause: a quadratic baseline +108.7, start trims of 0-3600 s and 3-4
    sigma clips +52 to +59. Bins identical.
  - Our data do not separate our coefficients from theirs (within 0.005; chi-square +0.4, 33 of 65 channels);
    freeing them lowers chi-square by 99.7 for 130 parameters. Injections show no estimator makes a slope near +52.
  - Against their other two reductions NRS2 passes: FIREFLy +15.3 (0.55), Tswift -11.4 (0.54); NRS1 against
    FIREFLy 0.06. The FIREFLy column of their table is not independent: its errors copy the Eureka! lower errors,
    and past 4.45 um its depths match Eureka! one bin bluer (`errors_found.md` item 32), so Tswift alone is the
    independent check. Their Eureka! against the mean of FIREFLy and Tswift -50.3 (2.77); Tswift minus Eureka! +64.2
    (3.28). Ours, Tswift and FIREFLy minus their Eureka! each fit a single step best at 4.64-4.66 um, only slightly
    better than a line.
  - Verdict: INCONCLUSIVE on the cause; the tilt belongs to their published Eureka! NRS2 spectrum (Stages 1-4 tuned,
    no public control files), not to any stated choice or to ours. It was accepted before
    the full rerun on agreement with their other two reductions, and is accepted again since with the cause unknown (next entry).
- **HAT-P-1b NRS2 slope: extraction window, background, ramp readings and flat field** [M, `records/reduction_checks/HAT-P-1b_checks/nrs2_slope/window_ramp_flat/`; box extraction from our images, each published
  bin fitted by least squares with our orbit and limb darkening; the error is the slope's own]. On the new spectrum ours minus the published Eureka! spectrum is +52.6 ppm/um (4.4 scaled errors), about 70 ppm from end to end. None of these is the cause.
  - Extraction window: half-widths of 2 to 5 rows, on images made with our Stage 1 settings and with theirs, leave +41 to +60.
  - Background: of 36 windows only those touching the trace cancel the slope, and they add scatter the published spectrum does not have (48-50 ppm rms about the line against 31).
  - Ramp readings: all 19 give +49 +- 9, without the first +38 +- 10, without the last +47 +- 12, the first 16 +25 +- 17, the first 13 -23 +- 25, 1-9 +19 +- 34 and 11-19 +182 +- 36. So the slope does depend on the part of the ramp
    used ("NIRSpec G395H: the depth depends on the part of the ramp used"), but the change does not follow the published pattern from bin to bin (correlation 0.12 with a line taken out), and the paper says that all
    three of its reductions fit the ramp the standard way. One of the three (Tswift) agrees with ours.
  - Flat field, which the paper applies to its Eureka! spectrum and we do not: +40 +- 10 with it, +41 +- 10 without, no background taken off. The flat leaves only 7 to 8 lit rows each side of the trace; a background from those rows raises the scatter
    about the line from 20-40 to 60-110 ppm, which the published spectrum does not show.
  - An outside review that rebuilt the reduction with the paper's settings left +49 +- 7 and also finds the published Eureka! spectrum the likelier outlier: Tswift minus Eureka! is +64 +- 20.
  - Verdict: CAUSE NOT KNOWN; accepted by the maintainer as such. Every step the paper states is tested. What would settle it is their NRS2 light curves (`S4_*_LCData.h5`), then their Stage 3 spectra, control files and fit chains.
- **WASP-107b G395H slope trace** [M, `records/reduction_checks/WASP-107b_checks/g395h_slope/` (`fitlib.py`,
  `s0`-`s6`, `summarize.py`; `logs/summary.csv`); a least-squares refit of our Stage 4 pub light curves that
  reproduces production to 2.6 and 3.9 ppm rms; products `34d272c`]. Against Sing et al. 2024's table (FIREFLy; it
  equals the record's Fig. 2 to 0.05 ppm) both detectors fail only the slope: NRS1 -71.7 ppm/um (3.65), NRS2 +82.1
  (4.48), with opposite signs; medians 0.33 and 0.35, ratios 0.95 and 0.82.
  - Their limb darkening is Stagger 3D with fixed q offsets (-0.0378, +0.175); their white light minus white-band
    Stagger gives those offsets only at mu_min 0, so mu_min 0 is theirs [I]. Slopes (NRS1; NRS2, scaled errors):
    Stagger with their offsets +12 (0.6); +90 (5.0); their whole recipe (with their orbit [E], fitted to their
    record, and the 3-integration trim) +9 (0.5); +86 (4.8); with a spot template -4; +77 (4.3). Stagger without
    offsets -86 to -91; +3 to +6. Free q per channel -64 (2.6); +1. Their orbit, our spot treatments, a quadratic
    baseline, position and width terms, a wavelength shift of up to 30 A and bin matching (edges agree to 0.23 A)
    do not remove either slope.
  - So NRS1 traces to their stated limb darkening. NRS2 is not explained by any stated choice: their recipe leaves
    +77 to +90 ppm/um. Left for NRS2: an additive flux difference of about 0.3 % at the red end (not separable from
    a slope there; our background is 0.02-0.24 % of the flux; FIREFLy's group-level destriping would need Stages
    1-3 to test), and 20-46 ppm of time structure in our NRS2 white light against theirs (NRS1 flat).
  - NRS2 behaves as a fit with free limb darkening, not the fixed one the text describes [M,
    `records/reduction_checks/paper_differences/wasp107b_nrs2/`; recomputed by an outside review,
    `records/reduction_checks/cause_reviews/review_w107_injection.txt`]. Their Extended Data Fig. 3 (publisher's
    full-size image) was digitised: fitted q1 and q2 per bin, 262 and 256 of 288 bins clear, and its model lines
    equal our Stagger mu_min 0 set to 0.0002.
    - The published depths follow their own fitted q1 on NRS2 (correlation -0.30, 95 % -0.41 to -0.19) and not on
      NRS1 (+0.08, -0.06 to +0.23). Our light curves give +0.01 and -0.03 with fixed limb darkening, -0.18 and -0.25
      with free. Extra independent noise gives -0.07 to +0.06.
    - Error ratio, ours over theirs: NRS1 0.958 fixed and 1.165 free; NRS2 0.832 fixed and 1.003 free.
    - Slope of ours minus theirs: NRS1 +12.6 with their recipe; NRS2 +89 with it and +1.3 +- 12.5 with free limb darkening.
    - Against: the text says the final fit fixed it (Methods, "re-fit ... with fixed limb-darkening") and names no
      exception; the NRS2 depths carry only about 0.57 of the slope with q1 a free fit at the plotted values would
      have; noise that hits depth and limb darkening together in their own light curves cannot be excluded.
    - So: a strong mismatch between text and table, not a demonstrated error. Missing: their per-bin fit files.
    - Ruled out as well: common-mode division, wavelength shifts of +-4 columns, our trace mask and the jump step.
      Group-level 1/f removal off tilts our NRS2 by -108 +- 46 ppm/um, so two sound reductions can differ there by
      about 40 ppm/um, twice the bar's error.
  - Not checked: TEATRO's spectrum (not on disk), their Extended Data Table 1 (missing from the saved text),
    FIREFLy's baseline (not stated), other Stagger nodes, Stages 1-3. No error found in their work; their record
    drops the first 3 integrations without saying so, which changes nothing.
  - Verdict: NRS1 TRACED (stated limb darkening), accepted by the maintainer; NRS2: free limb darkening strongly
    supported, not demonstrated; still left out (`targets.toml` `not_compared`).
- **WASP-80b F322W2 slope trace** [M, `records/reduction_checks/WASP-80b_checks/f322w2_slope/` (`logs/`, the
  scripts); least-squares refits of our 100 Stage 4 pub light curves that reproduce production to 1.24 ppm rms;
  products of the refit on `8834282`]. Against Triantafillides et al. 2026's Eureka! table (equal to the record's
  `Bell_WASP80b_F322W2_dl015_Bell_v2.dat`) the visit fails only the slope: +64.1 ppm/um, 7.27 scaled errors;
  median 0.29, none beyond 2 sigma, ratio 0.99.
  - Slope by step (ppm/um, scaled errors): their poly-shifted MPS2 limb darkening +10.0 (1.13, passes); their
    fit-file orbit +61.5 (6.96); their Table 1 orbit +57.3 (6.49); position and width terms +62.5 (7.08); their
    100-integration trim +63.7 (7.23); no spot window or spot model on either side. All theirs +5.8 +- 8.7 (0.67);
    all theirs but our limb darkening +59.8 (6.81).
  - Which limb darkening the data prefer depends on the orbit: with one orbit refitted per table, ours by a
    chi-square of 45 (40 of 100 channels prefer theirs). Their q1 is 23-31 % below MPS-ATLAS; their shift was
    tuned on these light curves.
  - Against their fiducial Pegasus spectrum (Zenodo 24953069) production passes all four checks: slope +30.0 +-
    11.6 (2.59), median 0.33, ratio 1.27; not an independent test of the cause (same limb darkening). Their own
    Eureka! and Pegasus tables differ by -34.5 +- 10.6 (3.27).
  - Their record: the fit file holds the tshirt ephemeris while the text says Table 1 (as on F444W,
    `errors_found.md` item 11; -3.8 ppm/um); a trim is stated only for F444W, while the F322W2 fit removes 100
    integrations.
  - Verdict: traced to their limb darkening, a stated difference of choice. Accepted as WASP-80b F444W was
    (`accepted_comparisons.csv`; confirmed by the maintainer).
- **GJ 3470b F444W slope trace** [M, `records/reduction_checks/GJ3470b_checks/f444w_slope/` (`logs/summary.log`,
  the scripts); least-squares refits of our 72 Stage 4 pub light curves with the production errors held, which
  reproduce production to 1.46 ppm rms; products of the refit on `66d4a26`]. Against Beatty et al. 2024 Table 4
  the visit fails only the slope: +86.8 ppm/um, 4.28 scaled errors; median 0.33, none beyond 2 sigma, ratio 1.04.
  - Slope by step (ppm/um, scaled errors): ours +87.2 (4.29); their Kurucz ATLAS9 limb darkening (Zenodo file,
    Kipping q) +40.1 (2.03, passes); their Table 2 orbit +88.1 (4.33); their Eureka! fit-file orbit +87.0 (4.28);
    their trim of 150 integrations +98.6 (4.93); trace position and width terms +87.2; bins identical. Their whole
    Pegasus recipe +50.0 (2.59) with the trim, +23.5 (1.11) without; their Eureka! recipe +51.2 (2.65).
  - Our data prefer our limb darkening weakly: summed chi-square 38.5 lower, 53 of 72 channels; freeing the
    coefficients lowers it by 110 for 144 parameters. Free coefficients give +46.3 (1.99).
  - The slope moves by -16 to +59 with the start trim (0-300 integrations) and by +89 with a quadratic trend, which
    the data and the paper reject (BIC +429 over 72 channels). A ramp of +90 to +200 ppm in the first 90
    integrations at 3.90-4.60 um is not the cause (trimming it raises the slope).
  - Their record: the fit-file orbit (a/R* 13.495, i 88.47, omega 53.65) differs from Table 2 (14.05, 88.7, 347)
    with the same e cos omega, perhaps a best-fit point; their limb-darkening file clamps its end rows (no effect
    here); App. B.2 lists the period twice and leaves out inclination (`errors_found.md` item 30).
  - Verdict: traced to their limb darkening; the remainder (1.1-2.6 scaled errors) is not significant. Joins the
    F322W2 acceptance (`accepted_comparisons.csv`).
- **GJ 3470b F322W2 slope trace** [M, `records/reduction_checks/GJ3470b_checks/f322w2_slope/` (`logs/summary.log`,
  the scripts); least-squares refits of our 100 Stage 4 pub light curves with the production errors held; refit on
  `34ffc2e`]. Against Beatty et al. 2024 Table 3 (Pegasus) the refit fails only the slope: +66.6 ppm/um, 8.0 scaled
  errors (3.25 unscaled; the reduced chi-square about the line is 0.165, so the scatter is 0.41 of the errors); median 0.33, none beyond 2 sigma.
  - Spread across the band: residuals in 0.15 um blocks run from -30 to +62 ppm blue to red; without the bins
    below 2.6 um 7.8 errors, without those above 3.7 um 4.2. The reference equals Table 3 and its bins ours; Table 3
    carries the -163 ppm offset (a constant). The wavelength scale is not the cause (+66.3 at the best shift).
  - Limb darkening is most of it: their fixed quadratic coefficients (Kurucz ATLAS9, Zenodo 10779292
    `LDCoeffs_ATLAS_F322W2_nl100.txt`) move the slope by -41.7, to +24.7 +- 8.1 (3.04). Our light curves prefer
    ours (chi-square 620 lower; 94 of 100 channels). Their Table 2 orbit -0.2; their Eureka! epf orbit -8.4;
    position and width -0.8; start trim under 3. Their full Eureka! recipe gives +22.0 (2.70); with their limb
    darkening and epf orbit +22.9 (2.82).
  - A remainder of +23 to +25 +- 8 ppm/um is not explained (readings of Pegasus' background and a reference-pixel step were
    tested later, below; its extraction is not). It is within the 38-60 ppm/um seen between published reductions of the same visit (HD 189733b F444W,
    WASP-80b F444W). Our background subtraction transits at 1.05 of the depth (stellar wings). The bound of 2.3
    ppm/um once drawn from that is withdrawn: `s_remainder_bg.py` combined the 100 sky channels as independent, and
    they are not (median correlation 0.80 between channels, an outside review's measurement), and the ratio bounds
    only a static dilution. Re-extractions with other background treatments move the slope by -17 to +23 ppm/um,
    paired block-bootstrap errors 13-45 [M, `scratch/nircam_miri_diffs/item2/logs/summary_full.log`,
    `paired_err_main.log`], so background and row-noise removal is not ruled out as the remainder's cause.
  - Not the baseline form: Beatty et al. fit a linear trend (App. B.2: a quadratic rejected at delta BIC >= 6 in
    every channel; B.2.1 Pegasus linear). A quadratic term on ours moves the slope by +3 to +5 and is rejected by
    BIC (+7.3 white light, +650 over the 100 channels, none preferring it) [M, `logs/s_quad.log`].
  - Their full Eureka! recipe from our raw files leaves +11.1 +- 7.7 ppm/um against Table 3 (Pegasus) and +7.3 against
    their own Eureka! curve digitised from Fig. 7; their two pipelines differ by +9.1 [M,
    `records/reduction_checks/paper_differences/gj3470b/`]. The group-level reference-pixel correction (hxrg) that Pegasus states moves our slope by -29
    to -37 +- 21, and about 25 readings of the Pegasus background give -36 +- 21 (named before the run): no step
    is significant. The hxrg test is not the paper's operation: ours replaces the pipeline's reference-pixel step on
    the group images, theirs acts on the rate images after the spline background is removed, so their step is not
    tested. What is left is the size of the difference between the paper's own two pipelines; its cause is OPEN.
  - The paper's pipeline version, jwst 1.10.2 with the same reference files, is not the cause: it moves the slope by +8 to +18
    ppm/um for box extraction (about 1 sigma), by under 3 for our closest reading of Pegasus (-8.6 +- 8.2 against Table 3), and by about -5
    on F444W [M, `records/reduction_checks/paper_differences/gj3470b/jwst1102/`]. Its reference pixels are blank in the rate images, so
    a correction there has nothing to act on. That reading of Pegasus is unstable on F444W and is no
    basis for a cause. Missing: the Pegasus code; its public repository holds a licence, a README and one figure.
  - Their record: App. B.2 says Table 3 is not offset, note G1 and the overlap say it is (`errors_found.md` item 30).
  - Verdict: limb darkening for -42 of +67 ppm/um; accepted by the maintainer on that cause
    (`accepted_comparisons.csv`).
- **WASP-80b F444W slope trace** [M, `records/reduction_checks/WASP-80b_checks/f444w_slope/` (`report.txt`,
  `fitlib80.py`, `run_cases.py`, `logs/`); least-squares refits of our 73 Stage 4 `pub` light curves, production
  errors held]. The only failed check against Triantafillides et al. 2026 (their Eureka! table): slope +133 +- 32
  ppm/um, 4.1 scaled errors; the refits reproduce it (+133.3, 4.09).
  - One change toward their record at a time, in ppm/um: their poly-shifted MPS2 limb darkening -70 (q1 alone -76,
    q2 +6; q1 free -92); their three fleck spots instead of our time mask -38 (spot window unmasked, no spot model,
    -59); their orbit +3; position and width terms -5; their 75/75 trim +3. Their bins equal ours.
  - All at once: -2.0 +- 17.7 (0.11 scaled errors), median |resid| 0.10: their table follows from their record.
    Without their limb darkening +95; without fleck +63. Limb darkening is necessary and sufficient; spot
    treatment is the remainder.
  - Their q1 is 14-30 % below our MPS-ATLAS set-1 q1 along a smooth curve; q2 is within 0.013. With q1 free our
    light curves follow their trend (+0.0123 +- 0.0035 per um against ours), but their shift was tuned on this
    visit, so it is not independent. The fixed MPS-ATLAS limb darkening stays (settled; the same gap is under
    "Outside reviews", NIRCam grism baseline, as 83 ppm across F444W).
  - Against their fiducial Pegasus spectrum (Zenodo 24953069) the slope check passes: +76 +- 40, 1.9. Their own
    Eureka! and Pegasus tables differ by -60 +- 28.
  - Verdict: explained, a stated difference of choice (their shifted limb darkening and fleck spots). Accepted as
    HD 189733b F444W was: it passes against the paper's other reduction of the same visit
    (`data/inhouse_reductions/accepted_comparisons.csv`; confirmed by the maintainer).
- **HD 209458b F444W error-ratio trace** [M, `records/reduction_checks/HD209458b_checks/f444w_errors/`
  (`decompose.log`, `ld_posterior.log`, `scatter_vs_maguire.log`); against Xue et al. 2024, Zenodo 10557924].
  - The refit fails only the error ratio: ours are 0.66 of the published errors (limit 0.7); median 0.13, no bin
    beyond 2 sigma, slope 0.29. The ratio is 0.61-0.68 in every bin, so the wavelength-map shift
    (`errors_found.md` item 21) is not its cause. The reference errors match their record exactly.
  - Our errors are right for our data: scatter per integration 982 ppm against 680 ppm photon noise, and our fitted
    `scatter_mult` (median 1.447) matches scatter over photon noise (1.456). A second Eureka! reduction of this
    visit (Zenodo 22896242) has less scatter: on identical wavelength edges ours is 1.13-1.14 times theirs (an outside
    review: 1.141 +- 0.009). The 0.994 first recorded scaled the scatter by the square root of the bandwidth, which
    fails when noise is shared between columns. Least-squares and emcee refits
    reproduce our errors to 1-2 %. Their trim and orbit change them by 1.006; correlated noise (beta median 1.15)
    is applied by neither reduction.
  - Their stated fit frees quadratic limb darkening (Kipping q1, q2). Emcee with it free, channels 0, 12, 24:
    errors wider by 1.11-1.14, ratio 0.74-0.75 (passes); depths move -9.7 to +5.9 ppm. A factor of 1.34 is left.
  - Why the rest points to their fit: their SPARTA errors are 0.897 of their Eureka! errors, still 1.36 of ours,
    while their SPARTA drops channels with scatter above 1.35 times photon noise, below our 1.45; their light
    curves and fit files are not in the record. No error found in their record or ours.
  - All 25 channels with free limb darkening (`ld_posterior.py all`, `ld_posterior_all.log`): errors wider by a
    median 1.14; median ratio 0.656 fixed, 0.753 free (passes; 0.69-0.80, one channel under 0.7); depths move by a
    median -4.6 ppm (-24.9 to +9.4).
  - Their Stage 1-3 settings rerun from the raw files, all 10 segments (Eureka! group-level background, a
    background window of +-13 rows, aperture half-width 8, median threshold 10), fitted as production: the aperture
    of 8 raises our errors by 13-15 % (ratio 0.66 to about 0.75 with fixed limb darkening; it adds correlated noise),
    the other settings by at most 1 % [M, `records/reduction_checks/HD209458b_checks/f444w_group_background/` (`fit_glbs.log`, `run_glbs.log`)]. With their free limb darkening as
    well the ratio would be about 0.85 [E, the two factors multiplied]; a factor of about 1.16 is left.
  - Offset against Xue: ours sits -10.4 +- 2.5 ppm; group-level background alone moves it +6.3 +- 0.6, all their
    settings +12.7 +- 1.0, to +2.3 +- 2.9 [M, `records/reduction_checks/HD209458b_checks/f444w_group_background/fit_glbs.log`]. That agreement holds with our orbit, trim and fixed
    limb darkening only: on the same light curves an outside review's joint posterior fit with free limb darkening
    gives -4.3 ppm, and with their orbit and trim as well -19.1, with their errors still 1.18 and 1.16 of the refit's
    [M]. So the offset is not explained.
  - All 25 channels sampled with every stated Xue choice together (their Stages 1-3, orbit, trim, free Kipping
    limb darkening, dynamic nested sampling, 9 sigma clip; their cut at 1.6 times photon noise is not applied: 17 of the 25
    channels exceed it, and the 8 that do not give 0.843) [M, `records/reduction_checks/paper_differences/hd209458b/`]: ratio
    0.852-0.855, offset -19 +- 10 ppm. Error conventions (half width, larger side, standard deviation, both sides in
    quadrature) and a quadratic baseline do not give the last factor 1.17. Its cause is OPEN: Xue et al.'s channel scatter
    is not in their record. Missing: their light curves and Stage 5 fit tables.
  - Their SPARTA column has no gap of its own [M, `records/reduction_checks/paper_differences/hd209458b/sparta/`]. SPARTA at its
    last commit before the paper, run from the raw files, gives 0.94 of their SPARTA errors with the fit the paper
    states and 0.989 (16-84 %: 0.93-1.06) with SPARTA's own fitter, which adds a ramp and position terms. So most of the factor 1.17,
    about 1.10, is in their Eureka! column alone: it is 1.115 of their SPARTA column, where our two pipelines give 1.01.
    SPARTA's error formula is not the cause: scaling the errors by 1.37 moves the depth errors by at most 2 %. Against it: their stated
    scatter factors, 1.0-1.35, are matched by none of our fits (1.41-1.78). OPEN for the Eureka! column: their
    light curves, chains and control files are not public.
  - Unstated choices tried on every channel of both filters: none gives it, so it stays OPEN and is not shown to be an error
    [M, `records/reduction_checks/paper_differences/hd209458b/error_factor/`; one analysis, not checked independently]. Their Eureka! errors are
    1.174 +- 0.006 (F444W, 25 channels) and 1.191 +- 0.005 (F322W2, 37) times those of the fit the paper states on our light curves,
    nearly the same in every channel (2.4 % scatter), while the depths agree to 11 ppm after a line.

    | Choice | Errors times, F444W and F322W2 | Against it |
    |---|---|---|
    | Exponential ramp | 1.160, 1.129 | depth scatter against theirs doubles, 11 to 20 and 24 ppm |
    | Limb darkening not held to the Kipping square | 1.095, 1.075 | half the size; F444W depths 21 ppm further off |
    | y position and width | 1.019, 1.011 | too small |
    | Gaussian limb-darkening prior, 0.1 | 1.043, 1.048 | too small |
    | Quadratic baseline | 1.473, 1.409 | too large |
    | Orbit free in each channel (3 channels) | 1.6 to 2.0 | too large |
    | Eureka! 0.10.dev, jwst 1.12.2 in place of 1.4, 2.0.1 (F444W, one segment, light-curve scatter) | 0.988 | none |

    A factor on the errors alone fits best: extra freedom should scatter their F444W depths by about 22 ppm around ours, and they scatter by
    11.5 [I]. Their scatter factors of 1.0-1.35 equal ours over the square root of the gain (1.06-1.37), as if photon noise were
    counted without it [I]; that cannot raise a depth error, since the multiplier is fitted.
  - Their software and sampler, their Stage 1 and extra noise are ruled out too [M, `records/reduction_checks/paper_differences/hd209458b/error_factor_code/`; light curves without the row
    step]. The fitting code of Eureka! 0.9 on our light curves gives the errors of our own sampler; five channels with four other samplers and bounds give 0.95 to 1.06 of it.
    One segment of each filter through six Stage 1 variants: the channel noise changes by 1.8 % or less (group-level background off, order 1, or standard-deviation clipping; no jump step), and by 7 and 8 %
    without the reference-pixel step. Noise large enough for the factor and shared by the channels would also widen the mid-transit error of their Table 1 past its last digit (32 and 41 microdays
    against the 20 and 30 printed; our light curves give 22 and 28). So the factor is in their spectroscopic fit or in how the errors were quoted [I].
    Missing: their Stage 4 light curves (`S4_*_LCData.h5`), the Stage 5 control and parameter files, and the result tables and samples of a few channels.
  - Offset against Maguire et al. 2026 (Zenodo 22896242), -20.0 +- 5.0 ppm: their background window is enough to make
    it. Moving ours from beyond 15 rows (F322W2 14) to their stated 8 moves F444W by +35 +- 2 ppm; the F322W2 shift, predicted beforehand as +23
    (+15 to +30), came out +26.7 +- 2.4. With all their stated Stage 3 settings +8.3 +- 1.1 (F444W) and -8.8 +- 1.5 ppm
    (F322W2) are left, not traced (their calibration context 1364 not run; jump threshold 10 changes nothing); on F322W2 the
    window alone overshoots, -13 to +14, so the mechanism is shown and the attribution is not complete [M, the same folder;
    `records/reduction_checks/cause_reviews/review_nircam_round4.txt`]. The star's wings still dim at 16-21 rows, so the wider window is the safer one; which depth is
    nearer the truth is not measured.
  - A dip inside the transit, not the cause of the error gap [M, `records/reduction_checks/HD209458b_checks/f444w_transit_dip/`]. From 0.83 to 1.08 h after mid-transit (15 min) the white light curve is 249 ppm low, 8.8 times its white noise; the
    next strongest window is -154 ppm (4.9), 3.3 h before mid-transit. The dip is the same in all 25 channels (-275 +- 11 ppm, chi-square 26 for 24). Trace position, width and background do not change then. Maguire et al. 2026's light curves of
    the visit have it too (-212 +- 34 ppm), so it is in the data and not made by our reduction. Most likely the long-wave detector made it [I]: the short-wave channel, which images the same star at 2.12 um at the same time, shows
    -59 +- 81 ppm in that window against the data on either side, where F444W shows -302 +- 60 by the same measure (errors: scatter of 57 other windows); a dip of the star or the planet would be about as deep in both
    (3 sigma apart) [M, `records/reduction_checks/unexplained_features/f444w_dip/`; light curve made from the archive's raw readings, 540 ppm per integration].
    Leaving it out moves the depths by -27 ppm together and no bin's shape by more than 0.54 of its error, the mid-transit by 0.2 s, and the channel scatter by 0.1 %. Our errors grow by 3 %, from the lost integrations, and the ratio to Xue et al. goes from 0.58 to
    0.60. Both reductions hold the same integrations, so it cannot give the factor of 1.17. No mask and no refit.
  - Verdict: their stated aperture and free limb darkening bring the ratio to about 0.85; a factor of about 1.17
    stays unexplained (OPEN; our errors match our own scatter). On the new light curves their free limb darkening, orbit and trim together
    give 0.74, which passes all four checks; the gap that their aperture does not close is the factor above. Kept on the spectrum of the full rerun
    (ratio 0.58) by the maintainer's decision, with the cause recorded as unknown.
- **HD 209458b F322W2 error ratio after the full rerun** [M, `records/reduction_checks/HD209458b_checks/f322w2_errors/` (`row_step.py`, `.log`)]. The new spectrum
  fails only the error ratio against Xue et al. 2024: 0.62 (limit 0.7); median 0.26, none beyond 2 sigma, slope 1.8 scaled errors.
  - Cause: the NIRCam row-by-row noise step. The earlier light curves, made without it, fitted with the same code, orbit and trims, give 0.71 and pass all four checks. The step
    lowers the scatter over the given errors from 1.51 to 1.30 and the depth errors by 13 % (9 to 15 % over the 37 bins).
  - The rest of the gap to 1 was there before and is that of F444W (above): their free limb darkening would widen our errors by 1.26 (least squares); the remainder is not traced.
    F444W itself went from 0.66 to 0.58, from the same step.
  - Verdict: the new failure is traced and tested.
- **NIRCam row-by-row 1/f subtraction, measured on three visits** [M, `records/reduction_checks/paper_differences/hd189733b/item4_rowstep.py`,
  `logs/item4_*.log`]. The median of each row's unlit columns, subtracted per integration before our column background
  (SPARTA's step; Eureka!'s `bg_row_by_row`, off in our control files). Visits: HD 189733b F444W and F322W2, HD 209458b F444W.
  - White-light scatter falls by 32-37 % (HD 189733b F444W 561 to 356 ppm, F322W2 616 to 391; HD 209458b F444W 664 to
    449), per-bin scatter by 11-18 %, and the noise shared across channels from 0.45-0.61 to 0.29-0.50 of the variance.
  - The spectrum moves smoothly: mean -11 to +9 ppm, slope -4 to +27 +- 18 ppm/um, bin to bin 2-3 ppm.
  - It takes no transit signal: a 1 % transit injected into HD 209458b's frames comes back to 0.2 ppm; the
    transit-shaped part over the three visits is +0.1 +- 10.1 ppm.
  - Limits (outside review, `records/reduction_checks/cause_reviews/review_nircam_round4.txt`): the injection dimmed the whole frame, so it does not show how real
    scattered starlight in the unlit columns would behave, though none is seen there; box extraction only; a common
    transit-shaped bias under about 10 ppm is not excluded.
  - With optimal extraction and a wavelength-dependent injection from raw data [M, `records/reduction_checks/nircam_row_median/`]:
    the row median passes the rule written beforehand on HD 189733b and HD 209458b F444W. On an injected transit, step on minus off is
    -0.04 and +0.12 ppm/um in slope, +1.2 and +0.1 ppm in the mean, +0.8 and 0.0 in the band. With extra star light put in the unlit columns
    (HD 209458b only) it is +0.07 ppm/um and 0.0 ppm; not run on HD 189733b, expected under 1 ppm [E].
    - Errors by 15 min block bootstrap, HD 189733b then HD 209458b: slope 33.9 to 31.0 and 31.6 to 26.3 ppm/um; offset 26.4 to 22.2 and 29.3 to
      25.9 ppm; SO2 band 18.4 to 16.3 and 17.5 to 15.5; CO2 band 9.8 to 10.0 and 15.0 to 14.3.
    - Change of the spectrum: +23.9 +- 15.9 and +3.0 +- 17.9 ppm/um, +15 +- 15 and +3 +- 16 ppm in the mean.
    - Eureka! 1.4's own row fit fails: it runs before bad pixels are masked, so the frame comes out NaN; with that repaired it moves
      the injected mean by -8.5 ppm.
  - Effect on finished fits, by reweighting with the slope change measured on HD 189733b (-3.6 ppm/um in F322W2, +24 in F444W, errors as they are or x 0.9) put on each planet
    [M, `nircam_row_median/retrieval_shift/`]: at most 0.39 sigma on HD 189733b (O/H), 0.14 on GJ 3470b and 0.37 on WASP-80b (C/O). Every visit's own slope change is measured since (below).
  - Adopted and run on all 11 visits in the full rerun (`nircam_rows.py`, NIRCam `stage3_revision` 2).
  - Not a bias [M, `nircam_row_median/rerun_check/`]. The step lowered two F322W2 visits more than the injections led one to expect: WASP-107b by 60 +- 23 ppm and WASP-80b by 55 +- 36, on average. The row levels
    read from the raw images without Eureka!'s Stage 3 give the same thing: the step changes the light curve by a transit part of +69 ppm (WASP-107b) and +64 (WASP-80b), and the levels at the trace alone give +71 and +50
    (correlation with the light-curve change -0.99). Levels of the other rows of the same images give the same kind of part by chance: standard deviation 38 and 25 ppm, range -64 to +66 and -68 to +40. So it is ordinary
    slow row noise that happened to line up with the transit, and it is removed. The share of the level present in the lit columns, over blocks of 40 integrations:
    0.97 +- 0.16 (WASP-107b), 1.00 +- 0.13 (GJ 3470b), 0.80 +- 0.08 (HD 209458b), 0.63 +- 0.33 (WASP-80b), against the 1 the step assumes.
    The slope change of all 11 visits is within 1.8 sigma of zero (`rowstep_slope.csv`).
  - The driver's step on 16 real integrations each of HD 189733b F322W2 and HD 209458b F444W, Stages 1-3: equal to the tested step to 0.0005 DN/s
    in the frames and 1.5e-7 in the spectra, with the same errors and masks [M, an outside review, `records/reduction_checks/nircam_row_median/driver_step/`].
    The 0.39 % column error of `extra_errors.py` was measured again on the new spectra and holds ("NIRCam depth errors of single detector columns").
- **HD 189733b F322W2 slope trace** [M, `records/reduction_checks/HD189733b_checks/f322w2_slope/`: `fitlib322.py`,
  `s1_baseline.py` to `s12_r1fixed.py`, `s4run.py`, `run_s4.sh`, `summarize.py`, `logs/`; products of `b3d73cc`].
  Against Zhang et al. 2025 the visit fails two checks: median 0.81 and slope +55.5 +- 8.9 ppm/um (6.2 scaled
  errors); none beyond 2 sigma, error ratio 1.22. A least-squares refit of our Stage 4 published-grid light curves
  gives +56.6; each toggle below is its change of the slope, added to the production depths.
  - Toward Zhang's stated recipe: Stagger limb darkening with u1 fixed and u2 free -8.4 (median 0.67); their orbit
    (a/R* 8.884, b 0.667) -7.7, though our light curves reject it (summed chi-square +414); ramp form 0, r1 fixed at
    the white value -5.9, ramp off -10.1; start trim 0-60 min -0.5 to +7.3; spot mask at Zhang's or Fu's phases
    +1.2 (the windows agree with ours to 1-2 integrations); position terms under 0.5; their wavelength map -0.1.
    All of their choices at once: -20.9, leaving +34.7 +- 7.8 (4.44 errors), median 0.52.
  - The rest is a step, not a slope: ours minus Zhang is fitted by a +56 +- 6 ppm step at 3.05 um (chi-square 4.8
    against 8.8 for a line). Fu et al. 2024 analysis A of the same visit (Zenodo 11459715, rebinned to Zhang's
    50 nm bins) shows the same step against Zhang (+55 corrected, +40 +- 5 without its nightside and 1 % spot
    corrections [E]). Ours minus Fu: -9.7 +- 8.9 ppm/um (1.1 errors), median 0.45, no step. Zhang et al. write that
    their SPARTA spectrum "is slightly higher at the shorter wavelengths (2.4-3.0 um)" than Fu's.
  - The median fails for the same reason: 0.26 after the fitted line is removed. Our errors over theirs, 1.22, come
    from our scatter multiplier (median 1.67): channel residuals share 0.63-0.75 of their noise across wavelength
    (the NIRCam limitation in `extensive_methods.md`).
  - A break at 3.05 um is significant against a constant (global p 0.0013 over 28 breaks) but not against a straight
    line (p 0.48), so it is "a slope or a step" (outside review, `records/reduction_checks/cause_reviews/review_nircam_round3.txt`).
  - SPARTA run end to end from the raw files (commit 5254ab5, the last before the paper; `X_MIN` 4, because the
    coded 50 cannot fill Zhang's bluest bin) with the paper's stated fit comes much closer to Zhang's table [M,
    `records/reduction_checks/paper_differences/hd189733b/`]: slope left +19.9 ppm/um, step +15.6 ppm, rms 13.3 ppm, against +35.7, +41.8 and 27.8
    for our products through the same fit. Split of the step: their calibrated images -8 +- 5, their background and row 1/f
    subtraction about -5 to -9, our test chain against production -12 +- 5, their extraction +1 +- 15; no single stage passes about 2
    sigma. Emulating single steps on our own images (two-pass ramp fit, reference files, row subtraction, windows) moves it
    by 5 at most. Withdrawn: "SPARTA's own coded fit gives errors 2.3-2.6 times the published ones". That test freed both
    limb-darkening coefficients; the code at that commit fixes both (`emcee_methods.py` `lnprob_transit_limited`), and then
    the errors are 0.99 of the published ones.
    An outside review (`records/reduction_checks/cause_reviews/review_nircam_round4.txt`) confirms the numbers: every bin agrees within its error, a coherent remainder
    survives (slope 3.1 and step 4.0 on bin scatter, 16 and 14 on the independent errors), and with `X_MIN` at the coded
    50 the first bin moves by +91 ppm and the remainder falls to +13.8, +12.1 and 18.6.
  - The last +20 ppm/um is how the ramp timescale is handled [M, `records/reduction_checks/paper_differences/hd189733b/ramp_sampling/`, predicted by an
    outside review, `records/reduction_checks/cause_reviews/review_hd189733b_open.txt`, before it was run]. The scores above take the best-fitting
    timescale, up to 0.2 d. SPARTA samples it uniformly in 0 to 0.1 d and quotes posterior medians. On the end-to-end SPARTA light curves,
    against Zhang's table (slope, mean, rms, error ratio): best fit to 0.2 d +19.8, -17.7, 13.3, 0.98; best fit to 0.1 d
    +10.5, -7.3, 8.7, 0.96; posterior median +4.1 +- 2.1, -1.9, 5.1, 1.02. A 1122-integration start trim gives +3.5, and
    both limb-darkening coefficients fixed +2.5. Our own light curves through the same sampling keep +33.3.
  - Verdict: TRACED. Their pipeline and their stated fit, sampled as their code samples it, give their table to 5 ppm rms. The
    slope splits into about 22 ppm/um from the fit and 29 from the pipeline (several small steps). No error shown on either side. Accepted on agreement with Fu et al. 2024 by the F444W precedent
    (`accepted_comparisons.csv`; confirmed by the maintainer). No error found in Zhang's record.
- **HD 189733b F444W slope trace** [M, `records/reduction_checks/HD189733b_checks/f444w_slope/`: `fitlib.py`,
  `s1_baseline.py` to `s9_bg.py`, `s4run.py`, `run_s4.sh`, `logs/`]. The pass bar's only failure against Zhang et
  al. 2025: slope of ours minus theirs -48.3 +- 8.5 ppm/um with the scaled error (5.7 errors; 1.7 with the unscaled
  27.9). Least-squares refits of our Stage 4 published-grid light curves reproduce it (-46.4 +- 8.1); each part
  below is the change of that slope, positive toward passing.
  - Toggles toward Zhang's fit recipe, in ppm/um: limb darkening as theirs (Stagger u1 fixed, u2 free) +1.4
    (Stagger with both fixed +11.2; MPS-ATLAS u2 free -11.4; Stagger at mu_min 0, u2 free, +12.9); their orbit
    (a/R* 8.884, b 0.6665) +6.2; T0 +-3.75 s +1.7 and -1.9; ramp off -0.9, r1 fixed at the white value -7.9, no start
    trim +1.1 to +2.6; x and y position terms -0.4; their wavelength map (SPARTA 2024) +1.4 (the pre-September-2023
    map would give +7.6). All of their fit recipe at once: +1.2.
  - Background: the fitted background at the trace is mostly the star's wings (its in-transit dip is close to the
    planet's depth). The bound of about 9 ppm/um once estimated for a background difference is withdrawn (below).
  - Fu et al. 2024 analysis A of the same visit (Zenodo 11459715), rebinned to Zhang's 50 nm bins: Fu minus Zhang
    -38.0 +- 13.1 (2.9 errors; about -63 +- 13 with Fu's nightside and spot corrections removed [E]). Ours minus Fu:
    -9.5 +- 11.4, inside the slope limit (about +15.7 +- 11.4 against Fu without its corrections [E]). The two [E]
    numbers use Fu's 2.7 % dimming for this visit; `s5_fu.py` used 1 % (-54 and +6.3).
    Per-bin rms: ours-Fu 15.9 ppm, ours-Zhang 18.0, Fu-Zhang 21.0.
  - So the tilt is upstream of Stage 4 and lies between Zhang's reduction and the two that share the default jwst
    Stage 1 ramp fit (ours and Fu A). The difference fits a line in column flux as well as in wavelength (chi2/dof
    0.094 against 0.093).
  - The ramp refit is ruled out: Stage 1 rerun from the raw files on all 11 segments, Zhang's second ramp fit moves
    the slope -0.9 +- 1.9 ppm/um and SPARTA's one-pass fit -5.0 +- 2.7 [M, `records/reduction_checks/HD189733b_checks/f444w_background/`].
  - SPARTA's background step, applied to our own frames, makes most of it. As coded (`remove_bkd_nircam`,
    unchanged since February 2023; the column median is taken before the row 1/f median is removed, and both are
    subtracted) it moves the slope +41.8 +- 4.1, leaving ours minus Zhang -8.4 +- 9.7 (0.87 errors, passes); read
    as the paper describes it, +31.7 +- 4.8 (left -19.5 +- 10.3). Parts: the row 1/f offsets from columns 4-599
    about +25, the double subtraction in the code about +10, their column median about -5 [M, `records/reduction_checks/HD189733b_checks/f444w_background/outbg/`
    `fit_bg_summary.csv`, `logs/fit_bg_11seg.log`]. It is not a background level (a level that does not transit
    predicts +3.4 for the row step): the row offsets change from integration to integration (common-mode 1/f
    noise), and removing them changes every column alike, which becomes a depth change as 1/flux, largest at the
    faint red end, as on GJ 3470b. So its size belongs to this visit's noise: a block bootstrap of the integrations
    gives a spread of about 18 ppm/um (`outbg/bootstrap_summary_eu_b20.csv`), and the paper reading gave +14 on
    the first 9 segments. The emulation fills flagged pixels by scaling and uses box extraction; Zhang used optimal
    extraction. Open: by the same recipe, Fu A (a row offset from columns 0-512, no column background) would sit
    about -17 from Zhang, against -38 +- 13 in their tables.
  - An outside review reproduced the numbers from the segment arrays and reads them as a match, not a demonstrated
    cause: with the pass bar's own weights the change is +40.0; its 95 % bootstrap interval is +4.7 to +73.7 (blocks
    of 20; -0.7 to +79.6 with blocks of 100); the coding choice itself (the double subtraction) is only +11 +- 13;
    and the emulation masks flagged pixels and uses a box where SPARTA interpolates and Zhang extracts optimally [M].
  - Repeated through the production optimal extraction [M, `records/reduction_checks/paper_differences/hd189733b/`; outside review, `records/reduction_checks/cause_reviews/review_nircam_round3.txt`]: +36 +- 17
    as coded and +27 +- 17 in the paper's reading, 56-75 % of the -48; the row 1/f subtraction alone gives +25. With
    Fu's stated 2.7 % dimming and amplifier common mode the Fu check neither contradicts nor supports it.
  - SPARTA run end to end from the raw files (commit 5254ab5, its own F444W constants) reproduces the shape of Zhang's
    table [M, `records/reduction_checks/paper_differences/hd189733b/sparta444/`; the slope change of +27 to +36 was written down before
    the run]: published-grid slope left +2.3 ppm/um and rms 5.5 ppm with Zhang's fit, against -45.0 and 16.3 for our
    products through the same fit; with our fit +5.1 against -46.6. SPARTA minus ours, paired: +44 +- 24. It does not
    reproduce the level (+32.5 ppm with Zhang's fit, against +4.7 for ours), which a detector offset absorbs. With the ramp
    timescale sampled as SPARTA samples it (F322W2 entry above, `records/reduction_checks/paper_differences/hd189733b/ramp_sampling/`) the slope left is -2.1 +- 3.9, the errors are 0.99
    of theirs and the level is +24.6 ppm; their averaged transit time (3.75 s either way) makes it +21 to +28. Their exact
    first limb-darkening coefficients are not published, and 0.01 in u1 moves the level by 13 ppm (outside review).
    By stage: calibration +7 to +28 and background with row 1/f +16 to +37 (the split depends on the order, errors 15-24);
    extraction -6 +- 14. SPARTA's reference-pixel step also corrects row by row, so the two overlap [I].
    An outside review (`records/reduction_checks/cause_reviews/review_f444w_sparta.txt`) reproduces these numbers from the light curves and
    finds nothing tuned to the table; the paired change has a 95 % interval of -4 to +91 ppm/um.
  - Verdict: their pipeline largely gives the published shape and ours does not, so the tilt is a difference between the two pipelines
    before the fit, on this visit's noise. Which step makes it is not separated, and a flat +21 to +28 ppm is left. No error shown on either side.
    Accepted by the maintainer on agreement with Fu et al. 2024
    (`data/inhouse_reductions/accepted_comparisons.csv`).
- **MIRI LRS past 10 um: the WASP-39b drop** [M, `records/reduction_checks/baseline_miri/red_drop/`; our Stage 2-3
  products of WASP-39b, HAT-P-12b and WASP-80b and 20 published spectra]. Two effects. Verdict: partly
  explained; the 5-10 um rule stands.
  - Rows 156-220 (10.55-11.8 um) are the shadowed region (Bell et al. 2023, arXiv:2301.06350): the background's
    early ramp turns at row 218 in all three visits. With the ramp timescale fixed, WASP-80b gets a -1498 ppm
    step (4.9 errors) at row 218; the survey's free timescale removes most of it (10-11 minus 9-10 um -247 +- 98
    ppm). WASP-39b 11-12 um moves by over 1000 ppm with the baseline model. Powell et al. report no shadowed
    region in this visit: true of the star's light curves, not of our background.
  - From row 242 (10.0 um), WASP-39b alone: 10-11 minus 9-10 um is -978 +- 205 ppm (4.8 errors), transit-shaped,
    -864 to -1252 over aperture, background-region and baseline arms; -740 +- 220 after a +0.6 % background
    residual. The three published reductions show it (Eureka! -1192 +- 331, SPARTA -1029 +- 295, Tiberius -1211
    +- 419 ppm). Ruled out: odd-even rows, low flux (HAT-P-12b crosses the same ratio with no drop), the
    shadowed region (23 rows redder), circumstellar emission (would need 4.7 % extra flux; +0.1 % seen), the
    wavelength map and flux calibration. Five other planets' spectra stay within 1.5 % of the depth at
    10.0-10.5 um; WASP-17b -3.1 % (1.8 errors).
  - Second trace [M, the same folder: `scripts/inject.py`, `inj_analysis.py`, `s3_splits.py`, `blocks.py`,
    `counts.py`; `logs/inj_recovery.log`, `s3_splits.log`, `blocks.log`, `counts.log`, `refscan.csv`]:
    - Eureka! Stage 3 and our fit make no step. Spectra injected into our calints and run through Stage 3 come
      back with 10-11 minus 9-10 um of +282.7 ppm against +280.2 injected (smooth) and -994.4 against -978.0
      (a step at 10.0 um); per bin, recovered minus expected is 25-28 ppm rms, at most 49 ppm (bin errors
      73-973 ppm). The test cannot see dilution by a background residual or anything made in Stage 1.
    - The step is in both halves of the visit (-1237 +- 581, -1370 +- 595 ppm) and in odd and even integrations
      (-800 +- 286, -1169 +- 291 ppm).
    - No count-level explanation: the counts and the background per pixel rise smoothly across row 242. Across
      row 242 (24 rows each side, % of the depth), WASP-39b gives -3.8 +- 1.3, WASP-80b -1.16 +- 0.36 (a smaller
      step at the same row, 3 sigma), HAT-P-12b -0.7 +- 1.4. HAT-P-12b and WASP-80b at the rows that match
      WASP-39b's counts per integration or per group lie 1.6 to 4.1 sigma from WASP-39b.
    - No brighter-fatter sign in the profile (not an exclusion, "Mismatches not shown to be errors"): the per-column step is negative in the core and every wing, with no aperture
      dependence. No Stage 1 reference file has a feature at row 242 (CRDS context 1535): linearity 0032 is the
      same in every pixel, reset 0080 is all zeros, dark 0102 changes the trace slope by about 0.2 % of the
      aperture flux (4.6 % needed), gain 0042 is flat. CRDS has no brighter-fatter MIRI linearity file.
    - Group trimming was not rerun (the uncal files are deleted). The three published reductions trim groups
      differently (Eureka! drops the last group, Tiberius keeps all, SPARTA drops the first 5 and the last) and
      all show the step.
    - Literature since 2024: no explanation found (Calamari et al. 2026, arXiv:2603.12479: "remains
      unexplained").
  - Third trace [M, `records/reduction_checks/baseline_miri/mismatch_trace/item1/`]: no trend with background over
    star flux across the five visits (chi-square 16.1 and 57.7 for 4 dof); a uniform additive background at
    10-10.5 um fits +0.4 +- 0.8 % of the flux (the step needs +4 to +4.7 %; method floor about 1 %); the CRDS flat
    (0789) has no feature at row 242; raw ramps with no dark, linearity, reset, jump, flat or gain give the same
    contrast (-1072 +- 423 against -1041 +- 314 ppm), which excludes a calibration effect of 500 ppm or more; late
    groups 60-99 alone give -4 +- 604 (not significant either way). A change-point scan does not put the best edge
    at 10.0 um (-741 +- 419 ppm at 10.03 um, delta chi-square 4.1 over a line), so abrupt at 10.0 um is weakly
    established against a gradual decline.
  - Verdict on the step at 10.0 um: unexplained. Tested later: a steady source at the star's position, excluded
    ("Mismatches not shown to be errors"). Not tested: a brighter-fatter correction, the glow artifact; a second WASP-39b MIRI visit or Powell et al.'s Stage 1-3 products would settle
    whether it is instrumental.
- **MIRI pilot: WASP-39b LRS (2783/1) from raw data against the record of Powell et al. 2024 (Zenodo
  10055845)** [M, `records/reduction_checks/baseline_miri/pilot_w39/`: `scripts/`, `logs/`; the fit tables
  stay in the work folder].
  Verdict: Eureka! 1.4 with the record's settings reproduces the record's light curves; five blue bins stay
  low and are not explained.
  - Software: Eureka! 1.4, jwst 2.0.1, CRDS context 1535, against the record's Eureka! 0.9, jwst 1.8.3. Every
    depth below is a least-squares fit at tolerance 1e-8, in units of the record's bin error where "err" is
    written. A "largest" value is the bin with the largest change in ppm, with that bin's change in err.
  - Light curves at the record's 28 bins, on the record's wavelength map (`logs/compare_lc_rec.log`): rms
    difference per point 749 ppm (0.30 err) in 5-10 um, 2369 ppm (0.24 err) in 10-12 um, 172 ppm (0.30 err) in
    white light. Our point errors are 12 % smaller (white 21 %) at the same gain: explained by rescaling. Eureka!
    0.9 writes the photon errors times the fitted `scatter_mult`, and the record's own residuals give chi2/N of 0.995 in
    the channels and 0.992 in white; raw errors rebuilt from 200 integrations of its Stage 2 file are lower by
    1.11-1.14, though per channel the match is loose (correlation 0.7) [M,
    `records/reduction_checks/paper_differences/wasp39b_miri_errors/`].
  - Depths, 5-10 um, 20 bins:
    - ours against the record's light curves, both through the same fit (`logs/fit_noyp_vs_reffit2.log`):
      mean -7 ppm, rms 63 ppm, largest +164 ppm (0.50 err), median 0.25 err; the largest in err is 0.67;
    - ours against the published spectrum (`logs/fit_rec_vs_record.log`): mean -31, rms 170 ppm, median
      0.48 err, largest -1.87 err at 8.875 um. The record's own light curves through our fit give rms 150 ppm
      (`logs/fit_reffit2_vs_record.log`), so most of that is the fit (the record used NUTS and starry with
      free limb darkening), not the reduction;
    - against SPARTA and Tiberius: median 0.60 and 0.65 err.
  - Blue bins, explained [M, `records/reduction_checks/baseline_miri/blue_bins/`, least-squares steps in the
    driver's model family; err: the published Eureka! bin error, after the pass bar's -35 ppm offset]. The
    pilot's reduction-level gap at 5.1-6.6 um is gone under the jump step adopted since. In the current product
    the published-grid bins at 5.51-6.20 um read -0.34 to -0.72 err below the published spectrum. Split: our
    light curves against the record's, same fit, mean -0.02 err; fixed against the record's free limb darkening
    -0.37 (up to -0.62 at 6.2 um); our MCMC against least squares about -0.15; orbit -0.05; the rest of the
    record's fit (sampler, starry, trace terms, not separable) 0.00. The published Eureka! spectrum sits +0.42 err
    above its own light curves through our fit; SPARTA and Tiberius sit with ours (medians 0.20 and 0.36 err).
    The ramp setup moves both sets of light curves alike (ours minus the record's at most 25 ppm). Verdict:
    stated choices (the limb-darkening rule). Not chased: +98 ppm at 6.43 um and -240 ppm at 6.91 um (masked rows).
  - Stage 1-2 on the one segment the record publishes (`logs/compare_calints_seg2.log`): with today's
    reference files the science images differ by +0.13 % on the trace and the Poisson variance by +24 %, all
    from the reference files. With the record's gain, dark and mask files they match to 0.025 % and 96 % of
    the record's jump flags are reproduced. The record's whole context (1045) cannot run in jwst 2.0.1.
  - One step at a time from the record's settings, 5-10 um, mean / rms / largest (`logs/step_*.log`):
    - jump step clipping across integrations (the jwst 2.0.1 default for 100 or more integrations in a file)
      against the record's two-point difference: +53 / 70 / +137 ppm (1.08 err). Two-point flags 3.7 % of
      trace pixels and 0.7 % of background pixels; clipping flags 0.53 % and 0.56 % (`logs/jump_stats.log`).
      Threshold 6 against 7: 7 ppm rms under clipping, 37 ppm under two-point;
    - first group dropped (the record keeps it): +42 / 63 / +135 ppm (1.06 err). It removes about 74 % of
      two-point's trace flags;
    - last group kept (the record drops it): +4 / 10 / +39 ppm. Two-point flags it in 94 % of pixels, so the
      ramp fit stops before it;
    - trace position and width terms removed: +0.2 / 7 / -16 ppm (0.08 err). BIC prefers the fit without
      them: white light by 7.5, 25 of 28 channels by more than 10, no channel the other way
      (`logs/bic_yp.log`);
    - today's wavelength map against the record's: -6 / 70 / -187 ppm (1.02 err). It moves 5.00 um to 5.17 um
      at the blue end, and 20 of 28 bins then hold different detector rows (`logs/wavelength_shift.log`);
    - background from one row closer, as Eureka! 0.9 did: +9 / 17 / +40 ppm;
    - 10 integrations trimmed against 9 (145 s is 9): -1 / 7 / -18 ppm;
    - Stage 4 column test at 7 sigma: +6 / 27 / +123 ppm (0.49 err);
    - Stage 3 gain (3.1, the CRDS file Eureka! finds, the file jwst uses): 11 ppm rms, nearly all one bin
      (+50 ppm at 8.875 um); errors change by -25 % and -15 %;
    - both driver repairs: at most 3 ppm.
  - Past 10 um (`logs/red_table.log`): every arm, and the record's own light curves through our fit, keeps a
    drop of 876 to 1008 ppm from 9-10 um to 10-12 um; the published drops are 1140 (Eureka!), 989 (SPARTA)
    and 1230 ppm (Tiberius). No setting removes the drop or makes it. Our red end sits about 400 ppm above
    the published Eureka! one, and so do the record's light curves through our fit: that offset is the fit.
  - Fitter limits found on the way: least squares at tolerance 1e-6 is not converged for this model (up to
    110 ppm, 0.37 err, in 5-10 um; 1e-8 agrees with 1e-10 to 1.2 ppm rms). At 10-12 um, with free limb
    darkening and a ramp, least squares has several minima: light curves equal to 1 ppm give depths 585 ppm
    apart (0.70 err), so no red-end change below that size is assigned to a setting.
  - What Eureka! 1.4 does on MIRI: it turns the frame, so its x axis is detector rows. The Stage 4 column
    test and `mask_columns` act on detector rows, which is right. The driver's gain-map repair is right on
    MIRI. The driver's static-flag rule returned nothing on MIRI at the time; it now reads the dispersion axis and
    masks only the flagged rows, 193 and 352 (11.06 and 6.86 um; "MIRI neighbour rows of the static-flag rule"). The median-frame test leaves 43 of the 49 window rows untested.
  - Cost: download 3.1 h (one segment needed a resumed download); Stage 1 1.2 min and Stage 2 0.7 min a
    segment, Stage 3 under 1 min, the fits about 22 min on 7 CPUs; disk peak 39 GB.
- **MIRI start trim: WASP-107b** [M, `records/reduction_checks/miri_start_trim/` (`summary.txt`, the scripts and
  each variant's orbit, fit parameters and logs); white-light fits on copies of the visit's Stage 4 output, driver
  `66d4a26`, one seed each].
  - With the mode's 144 s trim (23 integrations), the white fit fails: the ramp rate r1 sits at its 100 per day bound
    (99.61, 1st-99th percentile 97.5-99.99). The white flux right after the start lies 4204, 2039, 1019, 523 and 180
    ppm above its late level at 0.02, 0.11, 0.25, 0.38 and 0.57 h: a settling over about half an hour, as Dyrek et al.
    2024 describe for CASCADe ("Apart from the first half an hour, no substantial photometric or positional drifts",
    `dyrek.txt` lines 1073-1074). r1 does not trade with the transit (|correlation| with Rp/R*, t0, a/R* and
    inclination 0.019-0.043); the transit is complete (ingress 3.41 h, egress 6.14 h).
  - The published reductions of this visit trim more: Dyrek et al. 2024 Eureka! 250 integrations (1630 s), CASCADe
    744, TEATRO 1.4 h; Welbanks et al. 2024 800 (`manual_clip [[None,800]]`, r1 U(15, 100); Zenodo 10780449).
  - Depth (ppm) and the white fit by variant: trim 23 with r1 up to 500, 20489 +- 12, passes but leaves structured
    residuals at the start (+191, then -150 to -170 ppm to 0.16 h); trim 250, 20470 +- 14, r1 54, flat early
    residuals; trim 800, 20468 +- 14, r1 set mostly by its prior; trim 250 with r1 up to 500, 20470 +- 13 (the bound
    no longer matters).
  - Verdict: WORKED. The visit takes its paper's trim, 250 integrations (`targets.toml`; rule in `extensive_methods.md` "Where a setting comes from",
    MIRI LRS start of visit). The r1 bound stays 5-100 for every visit.
  - An independent review found the rule applied to one visit only. As one rule, every MIRI visit takes its compared
    reduction's trim where longer than 144 s: HD 209458b 10,000 integrations (Chubb et al.'s compared branch; first
    read as 2000, see "MIRI pass-bar traces: HD 209458b"), WASP-80b 800
    (Triantafillides et al.'s record; text 200), WASP-39b and HAT-P-12b unchanged. HD 209458b and WASP-80b are refitted (`d95db28`, `2d010fd`).
- **SOSS white-light screen: WASP-107b (1201/8)** [M, `records/reduction_checks/wasp107b_soss_screen/` (the
  scripts); white-light fit of the driver run on `c02a19f`].
  - The residual screen stops at 7.7 sigma (limit 7) at BMJD 60106.95943. It is a dip of about -200 ppm over 8 min
    at second contact, in both orders (order 1 -216, -208, -142 ppm; order 2 -191, -132, -104 ppm in 5-integration
    bins), recovering after; a bump of +150 to +250 ppm ends at third contact. The orders' residuals correlate at 0.47.
  - Not a tilt event (exoTEDRF's frame components 2-10 reach at most 4.8 there); not the limb darkening or orbit
    (free limb darkening matches Krishnamurthy et al. Table 1, u1 0.274, u2 0.205, b 0.122, and still reads 7.39);
    not a dark-spot crossing (a dip, not a bump). Phase-randomised residuals reach 7 in 7 % of 200 trials.
  - Krishnamurthy et al. 2026, the compared reduction, keep every integration and fit no term for it (their
    lines 441-448). Murphy et al. 2025 (lines 730-731) call both features potential spot crossings, with no times;
    `extensive_methods.md` already leaves them unmasked under the spot-window rule.
  - Verdict: INCONCLUSIVE on the cause (a bright region at the limb, or correlated noise). No tilt event or spot
    window applies. Decided by the maintainer: the step is kept as Krishnamurthy et al. keep it, through a
    per-visit `screen_cleared` record (largest score 8.0), and the visit is refitted.
- **SOSS pass-bar trace: WASP-107b (1201/8); integrations with near-zero errors** [M,
  `records/reduction_checks/WASP-107b_checks/soss_bar/` (`fitlib.py`, `s1`-`s7`, `logs/`); products of `f95bd2e`;
  least-squares refits that reproduce every production depth to 3.2 ppm].
  - The refit failed badly: order 1 median 1.01, 26 % of bins beyond 2 sigma; order 2 median 2.41, 63 %.
  - Main cause: integration 443 (0-based, 0.2 h after mid-transit). In the raw ramps every pixel jumps by a median
    1779 DN between groups 1 and 2 (other group steps about 47 DN); exoTEDRF's first-pass flags hold 523,733 of
    524,288 pixels there (about 21,700 elsewhere). Its Stage 3 errors are 0 in 510 (order 1) and 726 (order 2)
    columns and near zero in most others, with ordinary fluxes. [I] Only group 1 survives the jump flags, and a
    one-group ramp fit returns a near-zero error.
  - Eureka! 1.4 masks an error of exactly 0, but an error of 1e-4 of the median gives that point about 1e8 times
    the normal weight; `scatter_mult` multiplies the errors and cannot dilute it. 13 order-1 and 8 order-2 compared
    bins were 400-4100 ppm too deep, and the weighted offset pushed every other bin by about -100 and -200 ppm.
    The science grids had the same defect, so the R100 files of this visit were wrong.
  - No other visit on disk has such an integration: over every Stage 4 light curve of every mode, the smallest
    error is at least 0.908 of its channel's median; WASP-107b SOSS reaches 0
    (`all_visits_error_floor.py`, `logs/all_visits_error_floor.log` there); the driver now records it per visit.
  - Without it, by least squares: order 1 median 0.51, 0 % beyond 2 sigma, slope 6.5 scaled errors; order 2 0.54,
    0 %, slope 3.1. With their free limb darkening as well: 0.42 and 0.44, slopes 1.7 and 0.0, both pass. Their
    orbit (Table 1) and their lack of detrending each move the order-1 slope by under 1 scaled error. Masking the
    second-contact dip and the third-contact bump makes the match worse (order 1 0.61, slope 7.3). The reference
    file is right (units, orders, bins).
  - Verdict: WORKED. One rule for every visit (`5105675`): an integration whose Stage 4 error, in any channel or
    the white light, is under 0.5 of its channel's median is removed from the white fit and both grids, listed in
    `orbit.json` `low_error_integrations`; more than 3 such integrations stop the visit. The remaining slope is the
    limb-darkening cause already seen on WASP-166b; the visit is refitted on `5105675`.
  - Refit on `5105675` (integration 443 removed in both orders, `orbit.json`; the second-contact step still clears
    at 7.74 against its listed 8.0): order 1 median 0.52, none beyond 2 sigma, ratio 0.94, slope +50.6 ppm/um, 6.43
    scaled errors; order 2 median 0.52, none beyond 2 sigma, ratio 0.93, slope 2.89. As the refits predicted, it
    fails only on the limb-darkening cause (with their free limb darkening: 0.42 and 0.44, slopes 1.7 and 0.0).
  - One independent review: correct; the axes, the 0-based counting `manual_clip` uses and the margin were checked
    by runs. Its one caveat is taken: a point Eureka! masked has an error of 0 and is now left out of the rule, so
    a fully masked bin cannot remove an integration (same result on every visit: only integration 443).
  - After the full rerun (revision 3, one orbit for the planet) order 1 fails the median as well as the slope: 0.538 (limit 0.5; 0.496 before) and +59.7 +- 6.8 ppm/um (8.7 scaled errors;
    7.7 before). Same cause, tested on the new light curves: with the paper's free limb darkening all four checks pass (0.456, slope 1.4) [M, `redo_median/` in the same folder].
    Order 2 passes either way.
- **MIRI: HD 209458b ramp** [M, `records/reduction_checks/miri_hd209458b_ramp/` (white-light logs of two
  variants on the 2000-integration cut, code of 87bbd8c); Chubb et al.'s record, Zenodo 20089901]. With the ramp
  and r1 bounded at 5-100 per day the white fit stops: r1 5.26 at its lower bound.
  - r1 bound 1-100 per day: r1 3.0 (+0.7 -0.4), r0 0.005, slope c1 0.012 per day, Rp/R* 0.11973; the chain reaches
    20 autocorrelation times, at the floor. No ramp: c1 8.8e-4 per day, Rp/R* 0.11871 (+-0.00005), chain 99 times.
    Scatter 388 against 394 ppm. The visit covers 0.28 of the transit (fixed orbit), so a slow curvature and the
    depth are not separable.
  - Chubb et al.'s branch 2 ("Linear+exp", the netCDF light curves; first read as leaf 3): r0 2e-4 to 1.7e-3,
    r1 0.8 to 170 per day with errors near 60 (free and
    unconstrained), c1 -9e-4 to 4e-3 per day, by channel. Their model is linear in effect.
  - Verdict then: linear baseline, no ramp. Superseded: with the 30 min cut every MIRI visit takes the ramp, this one included ("MIRI: one settling rule, trace terms and extraction width"). The reason then was that the compared branch fits
    a linear baseline only ("MIRI pass-bar traces: HD 209458b"); the branch-2 coefficients above are not negligible
    (column 2 is reproduced to 16 ppm rms with them, 40 without).
- **MIRI pass-bar traces: WASP-107b** [M, `records/reduction_checks/miri_pass_bar_traces/wasp107b/` (`mcmc.py`, a
  batman and emcee copy of the production model that reproduces it to 3.3 ppm rms, ratio 0.997; `harness.py`,
  `quad_refs.py`, the CSVs)]. Compared with the Eureka! column of Dyrek et al. 2024 (Extended Data Table 1; the
  1630 s trim is theirs); production fails the median (0.571) and the 2-sigma fraction (2 of 34); ratio 0.82,
  slope 0.62, offset -141 ppm.
  - One change at a time (median, beyond 2 sigma, ratio, slope, offset): Dyrek's c2 term 0.570, 0.029, 0.99, 0.12,
    -140; his free limb darkening 0.637, 0, 0.99, 1.21, -142; his white orbit 0.620, 0.029, 0.85, 0.52, -145; all
    three 0.584, 0, 1.14, 0.43, -75; Welbanks et al.'s record (trim 800, decorrelation, orbit, r1) 0.472, 0.059,
    0.86, 0.43, -126. Dyrek's own reductions fail this bar against his Eureka! column: CASCADe 0.597, TEATRO 0.633,
    Welbanks 0.760. A one-row shift of every bin gives 1.10-1.31, so the row pinning holds.
  - The 5.09 um bin (+2.43) is one detector row where Dyrek's Eureka! value sits 159 ppm below the mean of his
    CASCADe and TEATRO; ours agrees with both (0.49, 0.11). The 7.62 um bin (-2.05) comes to -1.0 to -1.3 with his
    choices and is low against CASCADe and TEATRO too. Free limb darkening with his orbit explains +61 ppm of the
    offset; his reductions differ among themselves by 42-54 ppm.
  - Not traced: a curve across the band specific to ours (a quadratic in wavelength improves the residual
    chi-square by 14.5, 8.3 after his choices; 0.2-3.3 between published pairs), and our features at 0.80-0.84 +-
    0.05 of every published amplitude (0.90-0.97 between published pairs), which no fit choice changes. So it is
    probably upstream of the fit, in Stages 1-3.
  - Stage 1-3, one of Dyrek's stated choices at a time [M, `stage13/` (`stats13.py`, `stats13.log`); our Stages 1-4
    rerun in scratch match production exactly; fit by the trace's emcee copy; b and b_line are the feature
    amplitude against his Eureka! column without and with a line in wavelength] (median, beyond 2 sigma, ratio,
    slope in its scaled error, offset ppm, quadratic delta chi-square, b, b_line): production 0.571, 0.059, 0.82,
    0.62, -141, 14.5, 0.80, 0.74; two-point jump step at 5 sigma 0.745, 0.147, 0.93, 3.47, -314, 2.2, 0.93, 0.74;
    first four groups flagged (reset effect) 0.721, 0.029, 0.83, 1.98, -95, 16.4, 0.78, 0.75; the record's custom
    linearity file 0.739, 0.059, 0.82, 3.70, -95, 3.9, 0.96, 0.81; half-width 4 0.542, 0.088, 0.81, 0.42, -135,
    13.4, 0.81, 0.74; background from the 7 outermost columns each side, median 0.561, 0.029, 0.83, 0.92, -150,
    14.5, 0.81, 0.76. The three Stage 1 choices together: 0.494, 0, 0.85, offset -60, delta chi-square 3.4, b 0.96;
    with his fit choices too, offset +3 ppm and delta chi-square 0.8, but the slope fails (+36.6 ppm/um, 3.45),
    which production passed; his Stage 3 choices do not remove it.
  - So the curve comes from Stage 1, and the -141 ppm offset from Stage 1 and the fit together: the three Stage 1
    choices bring it to -60 (+81), his three fit choices (c2 term, free limb darkening, orbit) to -75 (+66), and all
    of them to +3. The linearity
    file moves our fitted 8.4-10 um depths by +141 ppm (the raw-flux diagnostic `lc_lin_vs_ctrl.log` gives +122 over
    7-10 um; 108 ppm rms over the band from the fits; Welbanks et al. found "no clear impact"), and the jump and
    linearity choices each turn the curve into a tilt. No mirror tilt event is involved: our screens find none
    (`orbit.json` `tilt_events` empty; residual-step statistic 4.60 against 7) and Dyrek et al. report none. With the tilt removed, our features (0.74 +- 0.05) are within
    one error of CASCADe against his Eureka! (0.79). Not tested: gain 3.1, jwst 1.8.5's dark and flat, his hot-pixel
    filter, his exact background columns.
  - None is adopted: the linearity file was fitted to this visit's own ramps, so no other visit has one, and the
    jump and first-groups choices each make this visit worse alone; adopting any reruns all five MIRI visits from
    raw data.
  - Reference grid: the Dyrek reference is rebuilt on the uniform grid its rounded centres allow (step 0.150250 um,
    `make_references.py`); in the fit band only the last two bins change, by one detector row each.
  - Refit on the rebuilt grid (products `34d272c`): median 0.515, 2 of 34 beyond 2 sigma, ratio 0.81, slope 0.54,
    offset -140 ppm. It failed the median and the 2-sigma fraction. On the full rerun it passes all four checks
    (median 0.45, offset -106.5 ppm).
  - The +37 +- 15 ppm/um tilt (2.5 sigma) [M, `records/reduction_checks/paper_differences/wasp107b_miri/`]: the four
    published columns of this visit differ from each other by 2 to 43 ppm/um, and ours minus CASCADe is +7 +- 14, TEATRO +34
    +- 14, Welbanks -3 +- 15. It follows the custom linearity file: kept only at rows 305 and up it leaves +12 +- 12. jwst 1.8.5
    (-4 +- 9) and gain 3.1 (+0.2) are excluded. The file we have is Welbanks et al.'s release; the one Dyrek et al. used is not
    public, so this is a match.
  - Verdict: PARTLY EXPLAINED (Stage 1 choices of the paper); the tilt is no larger than the spread of the published
    reductions.
- **MIRI pass-bar traces: HD 209458b** [M, `records/reduction_checks/miri_pass_bar_traces/hd209458b/`
  (`lsq.py`, `cut_scan.log`, `bin692.log`, `rows_692.log`); least-squares refits of our Stage 4 light curves, which
  reproduce the production emcee depths to 0.78 ppm rms and errors to 1.002; refit on `4aad63e`].
  - The refit with a 2000-integration cut and no ramp fails: median |r| 0.57, fraction beyond 2 sigma 0.05, error
    ratio 0.79, slope 0.5.
  - The compared spectrum (column 3 of the released table, the paper's main result) is the last-group-masked,
    short-baseline branch with a linear baseline, not the 2000 cut with an exponential the paper's Fig. 3 labels.
    The evidence is their record (`errors_found.md` item 29): the netCDF light curves start at integration 2000,
    fit exponential terms and give column 2 exactly; cut at 10,000 and linear they give column 4 to 2.8 ppm; Fig. 11
    puts L3 on column 3 and 92 ppm is column 3's mean error. The 10,000 count for column 3 is the text's [I].
  - A cut scan with a linear baseline (`cut_scan.log`, median against column 3: ours 0.557 at 2000, 0.355 at 8000,
    0.190 at 10,000, 0.226 at 11,000, 0.369 at 12,000) agrees but does not identify a cut on its own: the minimum is
    shallow, and it was not used to choose the value.
  - With only the cut changed to 10,000 (least squares): with the fit's own errors median 0.251, none beyond
    2 sigma, error ratio 0.994, slope 0.84 (`lsq_own_errors.log`); with the production errors 0.286, 0.05 (the
    6.92 um bin), 0.786 (`lsq.log`). Their t0, a/R* and limb darkening each move the bins by under 0.08 of the
    bar's error; their exponential with their r1 gives 0.637.
  - The one bin beyond 2 sigma, 6.92 um (-2.36), is half masked by our column rule (rows 351-353 of its 6); at the
    10,000 cut it is -1.91, a 0.09 margin.
  - Our fixed catalogue t0 is 110 s earlier than our white light prefers (Chubb's is 23 s from that fit); it moves
    every depth by +326 ppm and bins by 7 ppm rms, which the bar's offset removes. Our full NIRCam transits of the
    planet sit +94 s after the same ephemeris, so the ephemeris is stale.
  - Decided by the maintainer: a partial transit holds the mid-transit of our own full transits of the planet, the
    weighted mean of the two NIRCam fits, +94.1 +- 1.5 s after the catalogue (`targets.toml`, `bd02473`).
  - Verdict: the visit takes the 10,000 cut and the NIRCam mid-transit; refitted, passes (`d95db28`).
- **MIRI pass-bar traces: WASP-80b and HAT-P-12b** [M, `records/reduction_checks/miri_pass_bar_traces/`
  (`results_*.csv` with per-bin `_bins.csv`, `decompose.log`, `h12_map_alt.log`, the scripts); our Stage 4 `pub`
  light curves refitted with Eureka! Stage 5, one change at a time, production seeds and walkers, statistics from
  `compare.group_bar` unchanged; channel 0 with nothing changed reproduces production exactly; driver `cf32f25`,
  before the per-visit MIRI trims].
  - WASP-80b (20 bins; median |r|, error ratio): control 0.563, 0.671 (fails); free limb darkening as in their
    record 0.576, 0.742; r1 bound 5-500 per day 0.453, 0.665; their 800-integration trim in the channels only
    0.647, 0.772; position and width decorrelation 0.539, 0.656; their Matern-3/2 GP 0.394, 0.893 (passes the four
    statistics; chain 19.6 autocorrelation times); everything of theirs but the spot model 0.329, 1.140.
  - The GP is the cause: it raises our errors 39 % and moves depths 26 ppm rms, and only it makes our per-bin errors
    follow theirs (correlation 0.50 to 0.72). Its depth change alone gives 0.464, its error change alone 0.481.
    Rescaling our errors to theirs bin by bin gives 0.428, one uniform scale 0.523. Out of transit our white-light
    scatter equals theirs (332 ppm), so the difference is in the fit, not Stages 1-3. The GP is in their Sec. 3.8.1
    and record (`run_myfuncs` with GP).
  - Our r1 bound bound in the control channels (9 of 20 at medians of 88-97 against 100 per day). After the
    per-visit trim refit no channel of any MIRI or NIRCam visit is within 1 % of the prior width of a bound (largest
    median: WASP-80b 70 per day). `compare.py` now refuses a channel whose r1 sits there, by the white-light rule.
  - Their LD: the record frees u1 and u2 (U(-1, 2)) while the paper says fixed (`errors_found.md`); free LD alone
    adds 12 % to the errors and moves depths 69 ppm rms, and does not explain the failure.
  - HAT-P-12b (25 bins, against CASCADe, whose MIRI method is unpublished): control slope 3.51 scaled errors (+121
    ppm/um ours minus theirs); no ramp in the channels -130 ppm/um (3.35); r1 fixed 3.18; free LD 1.85; trim 50
    integrations 4.26. None passes. Each spectrum's own slope over 5.2-10 um: CASCADe -168 +- 24, TEATRO -68 +- 24,
    ours -29 +- 28 ppm/um. The two published reductions differ by about 100 ppm/um, and our ramp, chosen with no
    published answer, swings ours by about 125 ppm/um either way.
  - Verdict: WASP-80b traced to a stated difference of choice (their GP); HAT-P-12b's gap is mostly the
    start-of-visit model and the sky under the trace. Both are measured on our side; that the reference did so is inferred, since its method is not published (below). Decided by the maintainer: WASP-80b is accepted on that cause, with no GP
    added (one method for every planet); HAT-P-12b is compared with both CASCADe and TEATRO, and is accepted if it
    passes against TEATRO (as HD 189733b F444W against Fu et al. 2024).
  - HAT-P-12b against TEATRO [M, `records/reduction_checks/miri_pass_bar_traces/hatp12b_teatro/`; reference
    `data/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_TEATRO.csv`, TEATRO's own 23 whole-row bins,
    whose centres sit on our current wavelength map, not specwcs_0006]. With our production ramp: offset 222 ppm,
    median |resid| 0.562 (limit 0.5), none beyond 2 sigma, error ratio 1.15, slope +51 ppm/um (2.0 scaled errors).
    It fails the median only. Against CASCADe: median 0.583 and slope +121 (3.5). CASCADe against TEATRO, with no
    fit: median 0.617, slope -80 (2.9). The two published reductions fail each other's bar.
    After the full rerun, with the Gaussian process and trace terms, our light curves on TEATRO's 23 bins pass all four checks: median 0.46, none beyond 2 sigma, error ratio 1.32, slope 2.8
    [M, `records/reduction_checks/miri_pass_bar_traces/hatp12b_teatro_bins/`]. So the visit is accepted by the rule above. Against CASCADe it fails the error ratio (1.45), the slope (5.2) and has 2 of 25 bins beyond 2 sigma.
  - What makes our depth about 250 ppm larger than both published spectra (weighted mean +254 +- 53 against CASCADe, +267 +- 41 against TEATRO) [M,
    `records/reduction_checks/paper_differences/hatp12b_miri/start_of_visit/`, and an outside rebuild of both published recipes from the raw files, with Dyrek et al.'s MIRI recipe and Crouzet et al.'s
    orbits standing in for the unpublished settings]:

    | Taken over from the published side, ppm | CASCADe | TEATRO |
    |---|---|---|
    | A straight line after a cut of 1.3 or 1.4 h, for our exponential | +152 +- 21 | +90 +- 18 |
    | The sky left under the trace | +83 +- 17 | +90 +- 23 |
    | Ramp calibration and a wider aperture | -1 +- 15 | +1 +- 18 |
    | The orbit | -7 +- 8 | +69 +- 21 |
    | Left over | 35 +- 44 | 18 +- 38 |

    - The checks against CASCADe with a line on our light curves (`takeout.log`): slope 0.1, 0.7 and 2.0 scaled errors for a cut of 1.0, 1.3 and 1.6 h, error ratio 0.98-1.03. The bin at 5.26 um stays 2.5 to 3.2 sigma low in every
      fit, because the comparison bins sit on the wrong wavelength map. With the published bins as printed (`edges.log`, least squares) no bin misses by 2 sigma in any fit, and with a line after 1.0 h and
      the sky left in all four checks pass: median 0.45, slope 0.8 scaled errors, ratio 0.93.
    - The light outside the transit decides for the exponential: after a 1.3 h cut it still rises by +757 +- 96 ppm/h before the transit and is flat after it (-56 +- 61), which no line follows (chi-square 50 for 12 time
      bins, 8 with the exponential). The line puts the star +284 +- 39 ppm too faint under the transit, so the planet comes out too small.
    - Not the cause: optimal against box extraction (-2 +- 10 ppm), the Stage 3 products before the full rerun (-14 +- 2), the wavelength map (-21 +- 8).
    - What stays inferred: that the published fits used a line, and that they left the sky in. The paper defers its MIRI method to a paper in preparation. Its light curves with the fitted baselines would settle it.
  - The CASCADe slope matches a different start-of-visit treatment (CASCADe's own treatment of this visit is not
    published, so this is a match, not a demonstrated cause). Our light curves sit 2000-4200 ppm below the late baseline in
    integrations 6-50 redward of 6 um; our exponential ramp absorbs it, and its effect on the depths has a slope of
    +230 ppm/um. CASCADe's and TEATRO's documented recipe on WASP-107b MIRI (Dyrek et al.: a cut of 1.3-1.4 h and
    no exponential) applied to ours, a cut of 200 integrations with no ramp, brings the slope against CASCADe to
    +2.7 (0.09). But that fit still fails CASCADe on the median (0.564), is worse against TEATRO (-75, 2.1), has no
    stated source for this visit, and leaves the first 50 kept integrations 400-1000 ppm low red of 7.5 um. With
    no ramp the slope against CASCADe moves about 40 ppm/um per 50 integrations of cut, with no plateau.
  - CASCADe's method rebuilt on our light curves [M, `records/reduction_checks/miri_pass_bar_traces/hatp12b_cascade/` (`logs/variants.csv`, `pairs.csv`, `old_version.csv`,
    `alpha_scan.csv`, `inject.log`; `work/engine.py`)]. The visit's recipe is not published (Heinke et al. 2026 cite
    "Bouwman et al. in prep."; Zenodo 19356398 holds only the spectrum; the CASCADe repository at 46f9845, v1.2.14,
    has no JWST example). Its documented method is a common-mode channel regression: each 0.2 um bin modelled by
    the bins at least 7 away plus time, position and width terms, ridge-regularised by GCV, no exponential ramp, a
    start cut; the published bins are CASCADe's default MIRI file. Its regression routines taken verbatim from the
    source, the rest rebuilt from `cpm_model.py`, on our light curves: with the template's linear time term it
    matches CASCADe in all 10 settings tried (cuts 10-195, both regularisation modes; slope against CASCADe -66 to
    +21 ppm/um, against +130 for our replica, and the mean within 2 ppm at cut 195); with a quadratic time term it
    matches only from v1.2.12 and cuts of at least 75 integrations. About 50 ppm/um of the gap is box against optimal
    extraction (-51 +- 13, broad, not the bluest bins); the rest is the regression model. The early 5.3 um
    optimal-extraction transient is real but moves the slope only +8 +- 8. Both models recover an injected
    +-150 ppm/um depth slope (100 % and 98 %), so they differ in how they assign the chromatic early settling, not
    in response to a signal. An outside review found the match depends on free choices: with a linear time term the
    channels switched off match as well (-65 against -82 at cut 10), at cut 75 without the two bluest bins the
    channel effect is -4 +- 18, and the template default (time order 1, no width term) is not the main rebuild's.
    A blind test then fixed cut and time order by predicting held-out out-of-transit blocks, with no published depth
    read [M, `records/reduction_checks/paper_differences/hatp12b_miri/`]: it chooses a 120-integration cut with a
    linear time term. That frozen model gives -22 +- 30 ppm/um against CASCADe (box) and -55 +- 35 (optimal), where our ramp gives
    +130 +- 26; the channels change nothing in it (0 +- 15). Held-out prediction prefers our ramp to it (1.57 against 1.81, +0.24 +- 0.12).
    Box minus optimal is -51 +- 12 with the ramp but +33 +- 12 in the frozen model, so the earlier "box extraction for
    about 50 ppm/um" is withdrawn.
    With the channels off, the same test chooses a quadratic time term, and that frozen model fails (+145 +- 35 box,
    +194 +- 35 optimal).
    Verdict: the gap is the start-of-visit model. The blind test supports CASCADe's channel regression, but it stays a
    match, not a demonstrated cause, because CASCADe's recipe is unpublished. Not shown: the exact time order, cut and version CASCADe used, or which model is closer to
    the truth; an injection of the measured settling into transit-free data would decide the second.
  - The median is the start of the visit too [M, `start_treatment_spread.py`]. The pass bar applied between our own
    spectra from the same light curves, differing only in the start-of-visit treatment: ramp with 6 integrations cut
    against 200 cut with no ramp, median 1.03; cuts of 100 against 200, 0.25; 200 against 300, 0.34; 150 against 250,
    0.39. Limb darkening (0.04) and a quadratic term (0.06) barely move it. So any unstated difference in how the
    settling is handled moves bins by 0.25 to 1 of the bar's error, the two published reductions (which handle it
    differently) fail each other at 0.62, and ours sits between them (0.56 and 0.58). No error found in either
    published reduction or in ours: the visit's spectrum is uncertain at this level from the settling alone.
  - Smaller pieces (ppm/um): Stagger limb darkening -6.6, TEATRO's NIRSpec orbit +3.3, a quadratic time term +6.3,
    position and width -1.3; free limb darkening -37.5.
  - The public timing-control files of this visit (arXiv:2610.19328) use our exponential form (cut 50, expramp,
    r1 U(1, 150)); they hold white light only.
  - Verdict: the slope against CASCADe is a difference of the start-of-visit model, inferred from the same group's
    WASP-107b recipe, not stated for this visit; no error found in either reduction. It fails against both
    references on the median; it is accepted (`accepted_comparisons.csv`).
- **Robustness of every fitted spectrum to our own choices (26 visits)** [M, `records/reduction_checks/robustness/` (`nircam/final/`,
  `nirspec_a/summary.log`, `nirspec_b/out/verdict_table.csv`, `soss/category.log` and `soss/csv/`)]. Each visit's
  Stage 4 science light curves refitted by least squares (matching production to 0.4-1.8 ppm rms, WASP-96b 5-6 ppm
  and HD 189733b F322W2 3.7 with its ramp rate held), one choice changed at a time: limb-darkening grid (Stagger,
  Kurucz, MPS-ATLAS set 2 and node), free or prior-widened limb darkening, orbit (joint, literature, catalogue),
  baseline (quadratic, cubic, ramp, position terms), start trim, clipping, box against optimal extraction, spot and
  removed windows. A change counts when it moves the offset-removed shape by 0.3 of a median bin error or the
  errors by 10 %.
  - Every visit fails that rule as written, through the alternatives that add parameters: a quadratic baseline adds
    18-69 % to the errors on every visit and free limb darkening 7-550 %, mostly as scatter; the data do not prefer
    the quadratic (per-channel BIC prefers linear in most channels, except HD 189733b F444W). Coherent exceptions:
    the quadratic baseline on HAT-P-26b NRS1 (curvature 105 ppm) and WASP-166b (+30 +- 10 ppm/um, while the paper's
    own position-and-width baseline moves it 0.06), and free limb darkening on HD 189733b F444W, WASP-80b and
    WASP-107b F444W, where the data pull the same way as the cool-star grids.
  - With the same number of parameters, error bars move by at most 6 % (10 % for a 60 min trim or an orbit the data
    reject). Orbit choices the data accept move shapes by at most 0.11 of an error; the catalogue and literature
    orbits that move more are rejected by the white light (delta chi2 165 to 37,000), except HAT-P-12b SOSS (+6).
    Clipping, extraction, spot windows (except HD 189733b F322W2 and WASP-80b F444W unmasked) and trims of 15-30
    min stay inside the rule.
  - The limb-darkening grid is the one deterministic driver, and it is largest on the cool hosts. Grid minus MPS-ATLAS
    set 1, as a slope: WASP-107b NRS2 Stagger -78 ppm/um, NRS1 Kurucz -52 and Stagger -25, SOSS Stagger -46, F444W
    Stagger 1.8 errors across the band; WASP-80b F322W2 Kurucz 4.3 errors (+190 ppm offset); HAT-P-12b SOSS Stagger
    -31 and G395M Stagger curvature -37 ppm; HAT-P-30b NRS2 Stagger +28 (a hot host, 3D against 1D models, not the
    node); WASP-15b NRS2 Stagger -13; HAT-P-1b NRS1 Stagger -18. Elsewhere the grids move shapes by under 0.3.
    GJ 3470b has no other grid with a node near the star, so its grid choice is untested.
  - Robust in every fixed-parameter alternative: WASP-39b NIRSpec, HAT-P-26b NRS2, TOI-1130b NRS1 and SOSS,
    WASP-96b NIRSpec, WASP-166b SOSS, WASP-15b NRS1, HAT-P-1b NRS2 (one marginal trim), NGTS-2b NRS1, GJ 3470b
    F444W. Sensitive to a start trim or baseline at 0.38-0.69 errors, scatter-like: HAT-P-26b NRS1, TOI-1130b NRS2,
    WASP-166b G395M, NGTS-2b NRS2.
  - The retrieval copies carry the same depths as the science files (to 1e-10) and the mean of their lower and
    upper errors (to 1e-9), so a copy's error differs from either one by up to 13 %.
  - Verdict: WORKED. No choice of ours that the data accept changes a spectrum beyond its errors except the
    limb-darkening grid on cool hosts, which the survey fixes to MPS-ATLAS set 1 for every planet. What that grid
    choice does to the composition is in "How far a limb-darkening slope moves the composition (WASP-15b)".
- **A common depth shift of NIRCam and SOSS against published reductions** [M,
  `records/reduction_checks/shared_shift/` (`survey_after_recipe.py` and `.log`, `white.py` and `.log`,
  `w39_soss.py`, `soss_bgform.py`, `hd209_kappa.log`); the per-visit refits with each paper's orbit and limb
  darkening are in `records/reduction_checks/depth_offsets/` (`all_visits.csv`, `round2/`)]. Before those refits,
  NIRCam and SOSS order 1 sit 30 and 16 ppm shallower than the papers on average (inverse-variance means; reduced
  chi-square 209 and 140 about them, so no single shift fits). After them, the residuals by mode are NIRCam -3.6 +-
  4.9 ppm (11 detectors, 7 negative, rms 18), SOSS +1.5 +- 7.8 (5, rms 19), NIRSpec +3.3 +- 1.5 (10, rms 7), the
  errors scaled by the scatter. Since the full rerun the NIRCam residuals average about -16 ppm (rms 29), so "no common shift" still holds. WASP-96b SOSS order 1 (-24.3 before, -34.9 since) goes to +20.0 with the published orbit alone
  (inclination 85.343 against our 85.365), an outside review's refit [E]; that visit's 1.27-1.75 um bins sit about
  35 ppm below the rest either way, the band where a field star's first order falls (`extensive_methods.md` "Companions and field stars of
  the 15 hosts screened", WASP-96), which the paper removes and we do not.
  - Three light-curve-level comparisons (one fit for both reductions, error from the white residuals): HD 209458b
    F444W against the second Eureka! reduction (Zenodo 22896242) -19.8 +- 5.1 ppm, -16.6 +- 6.9 with a quadratic
    baseline; HD 209458b F322W2 -13.8 +- 7.0 and -1.3 +- 9.2 (a baseline-curvature difference, not transit-shaped);
    WASP-39b SOSS order 1 against the ERS box -23.9 +- 6.8 and -14.2 +- 9.0, with -68.7 +- 19.4 ppm in the faintest
    flux quartile (2.07-2.80 um) and -6 to -11 in the others. Our two exoTEDRF passes differ by +1.1 +- 1.1 ppm.
  - Background, HD 209458b: our fitted background is 1.06 % (F444W) and 1.48 % (F322W2) of the aperture flux and
    transits at 0.94 and 0.997 of the star's depth; adding all of it back moves the depths -10.4 and -0.7 ppm, so no
    plausible background error makes -20. On WASP-39b SOSS an additive term fits the faint-end pattern better than
    a constant (chi-square 126.9 against 132.6, 107 dof); read as background it is 1.07 +- 0.31 % of our own [E].
  - Verdict: no common shift. The survey-wide means are consistent with zero once each paper's orbit and limb
    darkening are used; what remains is per visit, of both signs, at 15-20 ppm. The free detector offsets of the
    retrieval absorb a constant per detector in any case. Per visit: HD 209458b F444W (-17 to -20 ppm): the
    background window is enough to make the part against Maguire et al.; against Xue's spectrum it is open ("HD 209458b
    F444W error-ratio trace").
  - WASP-39b SOSS, rerun from raw data one choice at a time (control bit-identical to production) [M,
    `records/reduction_checks/flat_offsets/soss/logs/` (`compare_batch1.log` to `compare_batch3.log`, `scales.log`, `box_width_check.log`)]: a
    background scale changed by 1-2.4 % moves nothing (the integration-level 1/f step absorbs it), so the additive
    term above is a pattern, not the cause. Two choices the ERS paper states make most of the mean offset, not the shape: a 25-pixel box (ours
    35; +26.7 +- 3.8 ppm, inferred for the ERS file from its absolute flux [I]) and the background subtracted at
    group level before the flat field (+5.0 +- 1.3, +13.8 in the faintest quartile). Together they take ours minus
    ERS from -21.3 +- 6.8 to +8.8 +- 6.6 and the faintest quartile from -68.7 +- 19.4 to -19.1 +- 16.1. Not emulated:
    their group-level 1/f method and their background model file. The before-flat part is band-limited (2.07-2.80
    um), so a detector offset does not absorb it; it is a stated choice of theirs, not ours to copy. After both the
    quartiles are -38.6, -4.7, +14.0 and +17.3 ppm and the slope is -40 ppm/um (-29 before), so these two do not
    explain the tilt (order 1's is traced to the box position, below); the box alone does as well on the mean (+5.4).
  - WASP-39b SOSS, the tilt [M, `records/reduction_checks/paper_differences/wasp39b_soss/`; outside review,
    `records/reduction_checks/cause_reviews/review_soss_miri.txt`]. The ERS background model is our file at 39.2 times
    its scale, and the paper states the 25-pixel box. With the paper's stated recipe (group background, 1/f at group
    level only, their jump step) ours minus ERS keeps a slope of -51 +- 11 ppm/um with a linear baseline and -39 +- 13 with a
    quadratic one (4.0 and 2.5 sigma with blocks of 120 integrations; with their hot-pixel fill -42 +- 13 and -28 +- 15).
    Singly, their group 1/f method, jumps, hot-pixel fill and 2022 reference files move it by under 7. Switching off
    our second, integration-level 1/f step moves it +21 +- 3, but not once their other choices are applied: a one-knob
    match. The four main ERS reductions agree within 11 ppm/um; two others are 84-108 steeper. Not the same as the
    paper: background-scale columns 250-500 for 300-500, and its two-pixel fits with limb-darkening priors.
  - WASP-39b SOSS, order 1: the tilt is where the ERS box sits, strongly supported [M,
    `records/reduction_checks/paper_differences/wasp39b_soss/aperture/`; outside review,
    `records/reduction_checks/cause_reviews/review_soss_aperture.txt`]. The 25-row box follows the CRDS reference trace (spectrace 0023, soss_transform
    0), up to 1.64 rows off the real trace in the red. Found from flux, not depth: their own median frame summed there returns their box flux to
    0.035 % (their published trace 0.21 %), and a free scan of the position lands within 0.03 rows of the CRDS trace in both orders.
    - Their full stated recipe (background columns 300-500), ours minus ERS, linear baseline: box on our trace slope -42.2 +- 12.6, mean
      +8.0; on the CRDS trace -4.9 +- 4.0, -3.8; with their wavelength per column as well -2.1 +- 3.8, -3.6. With the paper's fit: -37.9
      +- 8.5, +19.9 +- 6.0, -6.6 +- 3.5. The position alone makes 26-30 of it, exoTEDRF's edge rule (`errors_found.md` item 15) about 12. The
      wavelength match was added after depths were seen.
    - Order 2 is open: the mean goes to +1.2 +- 3.6 ppm, but a slope of +180 +- 51 ppm/um is left (-35 +- 63 with the paper's fit).
    - Ours: the 35-row production box moves by at most 5 ppm in the mean for a one-row shift (slope +2.6 to +4.6 ppm/um on the CRDS
      trace); a 25-row box moves by about 60.
    - The integration-level 1/f step is kept. A flat 10,225 ppm transit put into the raw ramps comes back -5.5 +- 0.5 ppm (slope -5.9 +- 1.8 ppm/um)
      with it and -16.3 +- 0.5 (-3.9 +- 1.5) without it.
  - WASP-107b F444W: Welbanks et al.'s released spectrum is a quadratic baseline under the record's prior
    (`errors_found.md`, "WASP-107b NIRCam, Welbanks et al. 2024"); with it the residual is -0.6 +- 4.9 ppm. The quadratic
    is stated in the paper and the duplicate c1 is in the file; that the prior width applied to c2 is inferred from
    the match (0.009 fits as well as 0.010, an outside review). Their
    background half-width 13 against our 15 moves +2.6 +- 1.0 ppm [M, `records/reduction_checks/flat_offsets/w107/`].
  - Corrected in `survey_after_recipe.py`: WASP-107b F444W was entered as +29.0, the recipe's change; its residual is
    +44.7 (linear recipe) or -26.4 (quadratic) [M, `depth_offsets/nircam/out/w107_f444w.log`]. Superseded lines in
    the logs: in `hd209_kappa.log` the "kappa ... e-3" line is the absolute depth change (-17 ppm); in
    `ratio_time.log` the "depth-equivalent" values lack the depth factor; in `hd209_flux.log` the blue/red halves
    and the "predicted -8.3 ppm".
- **MIRI neighbour rows of the static-flag rule** [M, `records/reduction_checks/miri_neighbour_rows/`]. The rule masks
  row 352 (flagged) and rows 351 and 353 beside it, three of the six rows of the 6.75-7.00 um bin. Stage 4 rerun on
  the kept Stage 3 products with rows 351-353 masked, only 352 masked, and no mask; the bin refitted with the production
  sampler and seed (the unchanged arm returns the survey value exactly, `s5cmp.log`).
  - Depth with only row 352 masked (ppm; survey value in brackets): HD 209458b 14352 +- 52 (14078 +- 66), WASP-107b
    20531 +- 61 (20333 +- 71), HAT-P-12b 18472 +- 125 (18252 +- 170), WASP-39b 21320 +- 142 (21346 +- 154), WASP-80b
    29502 +- 82 (29532 +- 107). No other science bin changes with the
    orbit held (`an.log`); the white light gains two rows, so a full rerun can move every bin slightly.
  - Not a fixed bias: single rows scatter 1.8-3.2 times their errors, neighbouring rows are anti-correlated (lag-1
    -0.24 to -0.46), and the pattern does not repeat between planets. The same three-of-six choice at other rows moves the
    depth by 153-280 ppm rms, 1.5-3 times what the errors give (`placebo.log`). No steady odd-even row pattern.
  - Against the papers (`bar.log`, least squares): the bin goes from -1.7 to -0.2 sigma on HD 209458b, from +0.2 to
    +3.2 on WASP-107b, and stays within 0.9 on the others. Three reductions of Dyrek et al. 2024 dip there on WASP-107b,
    and Welbanks et al. 2024, whose file masks row 352, dip less (20470 +- 122): the dip is mostly row 352 (below).
  - Other detectors: leaving the neighbours in moves NIRCam and NIRSpec bins by 0.16-0.36 of their error (rms), without
    a preferred sign; WASP-166b NRS1 0.95, at most 2.2 (Stage 3 sums, not refits).
  - Cause of the row scatter: slow drifts of single rows over the visit, not the transit or the planet. A second,
    transit-shaped dip fitted elsewhere in the visit scatters from row to row by 1.3-2.7 times its error, against
    1.6-3.2 for the real transit (`fake.log`). The fit absorbs such drifts, so its residuals look white (`red.log`).
  - In the 0.25 um bins the same fake dips scatter by about 1.25 (HAT-P-12b), 1.1 (HD 209458b), 1.8 (WASP-107b), 1.5
    (WASP-39b) and 1.65 (WASP-80b) times their white error, the median over the dip positions (`fakebin.log`; ramp rate
    held at its median, so a part can be the ramp's shape) [M]. The quoted MIRI bin errors are then too small by
    about these factors [I].
  - The same with the ramp rate free, by two separate codes [M, `records/reduction_checks/WASP-107b_checks/miri_row352/`]: WASP-107b 1.83 and 1.66 +- 0.13, WASP-80b 1.71 and
    1.83 +- 0.37, WASP-39b 1.23 and 1.11 +- 0.07, HD 209458b 1.19 and 1.18 +- 0.09, HAT-P-12b 1.06 and 1.10 +- 0.11. The factor is larger below 7.5 um
    than above on four visits (WASP-107b 2.0 against 1.15), so one number per visit is wrong at both ends. WASP-107b has room for only about two
    independent fake transits. The second code's WASP-107b and HAT-P-12b numbers are for the narrower published bins.
  - Best form of the missing error, from an outside review with its own fitter [M, `records/reduction_checks/miri_neighbour_rows/error_term/`]: one term of 0.35 % of the depth (95 % 0.30-0.41; 0.34-0.38 with
    any one visit left out), added in quadrature to each 0.25 um bin: 72 ppm on WASP-107b, 103 on WASP-80b, 74 on WASP-39b, 51 on HD 209458b, 65 on HAT-P-12b. It gains
    80.5 in ln L over no widening, against 84.7 for ten factors (five visits, two bands), and 79.3 on visits left out, against 65.2 for one shared pair of factors. The positions of
    a visit amount to 2 to 4 independent ones, so factors per visit and band are not supported. White noise gives 0.95-0.98. The excess is independent between bins within the
    noise, except a common offset on HD 209458b (1.9 times expected). It may be too small by up to 1.7 times if drifts last hours [I]. The same with 0.32 % x sqrt(7 / rows) fits as well.
    Not adopted (decided by the maintainer): no published paper adds such a term.
    - The 0.35 % has no physical basis: the test fits a dip where there is no planet, so the scatter cannot know the depth. It is the number that fits five visits best, and a
      constant in ppm fits less well (ln L 74.9 against 80.5). What the drifts are and how long they last: "What the row drifts are" below.
    - What the row drifts are [M, `records/reduction_checks/unexplained_features/miri_rows/`; Stage 3 rows of the finished spectra, and linearised pixels of WASP-107b, WASP-80b and HD 209458b]. Two parts:
      1. One odd-even row pattern that settles over the first 1-3 h, about constant in counts from 5 to 10 um: -1073 to +200 ppm on WASP-107b, -1882 to +500 on WASP-39b, -1463 to +500 on HAT-P-12b, -669 to +150 on WASP-80b
         (20 min means); none on HD 209458b. It takes 30-40 % of the slow row variance on the first four visits. A 0.25 um bin holds nearly as many odd as even rows, so the transit depths move by 4-14 ppm rms and 31 at most, and the
         bins' extra scatter in the fake-dip test stays the same without it (WASP-107b 1.66 and 1.65).
      2. Neighbouring pixels trade light. A core pixel drifts by 840-1160 ppm of its own flux (20 min means); the drifts of touching pixels correlate at -0.23 to -0.29 along a column and -0.12 to -0.22 along a row, where independent
         pixels give -0.07 and 0. Rows then drift by 200-660 ppm at the same fraction of the flux from 5 to 10 um and on all five visits, so it is a change of response and not of dark or sky level. The covariance falls to half after
         15-30 min and is gone after 1-1.5 h. The early and the late readings of the ramp show the same drift (correlation 0.52, 0.82, 0.90). It does not follow the trace: position, width and a shift along the spectrum each take what
         chance gives (WASP-80b's width 0.18 against 0.09).
      This second part is what widens the bins' scatter, and the Gaussian process below covers it. What moves the light between pixels inside the detector cannot be told from these data.
    - Published practice, 12 MIRI LRS papers searched for error terms: none adds a fraction of the depth. The common step beyond a white-noise multiplier is a Gaussian process on each
      light curve: K2-18b (Madhusudhan et al. 2025, arXiv:2504.12267; errors up by 0-30 %, most at short wavelengths), HD 106315c (arXiv:2609.09893), TOI-270d (arXiv:2607.00950) and
      HAT-P-12b in the slit (arXiv:2608.04110). The K2-18b paper's second pipeline scales the light-curve errors by the time-averaging factor (median 1.14). Bell et al. 2024 (WASP-43b,
      arXiv:2401.13027) find the scatter of the L 168-9b spectrum about twice the fitted errors at pixel resolution, advise coarse bins (0.5 um), and let the retrieval inflate the errors.
      Welbanks et al. 2024 and Bouwman et al. 2023 also report too-small errors on L 168-9b.
    - On WASP-80b the published fit's Gaussian process raises our median error from 77 to 114 ppm, near what the 0.35 % term gives there.
    - One Gaussian process for all five visits, tested on the fake dips and checked by an outside review with its own code [M, `gp.py`, `gp_check/`]. Matern-3/2 on each light curve,
      the prior ranges of the published WASP-80b fit (ln variance -22 to -8, length 29 s to 1 d; that the paper means variance is inferred from Eureka! 1.4), nothing set per visit.
      Fake-dip scatter over the quoted error, white noise then process, and the rise in the median error at the real transit: WASP-107b 1.82, 1.25, 45 %; WASP-80b 1.66, 0.95,
      46 %; WASP-39b 1.22, 1.07, 28 %; HD 209458b 1.15, 0.68, 55 %; HAT-P-12b 1.03, 0.91, 12 %. A right model scores 0.91-0.97 in simulations; on white noise it scores 0.78-0.86,
      so it widens clean data by about 15-25 %. Verdict: enough on WASP-80b, WASP-39b and HAT-P-12b. On WASP-107b the errors stay about 1.3 times too small (0 of 100 simulations
      reach its score). On HD 209458b it probably widens too much (99 % of simulations score higher; its light curves carry real noise 30-110 s long), on weak evidence: five fake
      dips on a partial transit. If drifts last 2-5 h, errors stay too small by up to 1.34 (WASP-107b), 1.18 (WASP-80b) and 1.14 (WASP-39b).
      Depths move by 46, 51, 33, 12 and 17 ppm rms (same order), at most 186. An amplitude range of our own, 0.003 to 1 of the sample noise, gives nearly the same scores.
      Adopted by the maintainer, the same settings on all five visits; the spectra have it since the full rerun.
    - Published noise treatments against each other, same setup on all five visits [M, `published_methods/`]. Fake-dip scatter over error on WASP-107b, WASP-80b, WASP-39b,
      HD 209458b, HAT-P-12b; then the scatter over the error in simulations with drifts of 15 min to 4 h (honest = 1):

      | Treatment | Fake dips | Simulated |
      |---|---|---|
      | White noise, free multiplier | 1.82, 1.68, 1.21, 1.15, 1.03 | 1.64 |
      | The same with trace position and width | 1.81, 1.66, 1.21, 1.12, 1.03 | 1.64 |
      | Quadratic baseline | 1.75, 1.65, 1.20, 1.35, 1.27 | 1.44 |
      | Time bins of 10 min | 1.51, 1.36, 1.15, 0.73, 0.98 | 1.55 |
      | Time-averaging factor, 5-20 min | 1.57, 1.48, 1.20, 0.89, 1.02 | 1.56 |
      | Noise common to all bins removed | 1.88, 1.73, 1.20, 1.21, 1.07 | 1.68 |
      | Residual permutation | 1.84, 1.67, 1.49, 1.18, 1.47 | 2.41 |
      | K2-18b process (exponential, shared length; priors assumed) | 1.49, 1.56, 1.21, 0.80, 1.03 | 1.57 |
      | Two time scales (1 and 40 min; no published precedent) | 1.16, 0.94, 1.11, 0.67, 0.98 | 1.16 |
      | Matern-3/2 per bin, WASP-80b priors | 1.25, 0.95, 1.07, 0.68, 0.91 | 1.09 |

      Dips of 500 ppm put into the data come back within 0.1 ppm. Verdict: the Matern-3/2 process is the simplest published treatment near honest errors on all five visits (adopted).
      The two-scale process gains nothing significant (changes of at most 0.09 against a paired scatter of 0.07-0.19) and doubles the WASP-80b errors. No treatment can
      separate a drift as long as the transit from the depth. One visit's score scatters by 0.04-0.13.
    - Why the process scores 1.25 on WASP-107b [M, `wasp107b_cause/`; the edge dependence also found by an outside analysis]: the visit has no problem of its own. The score depends on
      where the wavelength bin edges fall: moving all edges by whole rows, -6 to +6, gives 0.97-1.25, and the production edges are the worst case. Averaged over the 13 shifts the
      Matern-3/2 process scores 1.09, 1.02, 0.98, 0.82, 1.01 (WASP-107b, WASP-80b, WASP-39b, HD 209458b, HAT-P-12b), so it is near honest on all five.
      The noise behind it is on all five visits at nearly the same size (152-174 ppm h^0.5 per row boundary): neighbouring rows trade flux slowly (their slow noise correlates at
      -0.3 to -0.5), and what crosses a bin edge does not cancel. Groups of 8 adjacent rows have less excess scatter than groups of every other row (1.49 against 2.19 on WASP-107b; the same sign on all).
      Not the cause: trace position and width, sky, box or optimal extraction, a quadratic baseline, longer trims, a particular row. Neighbouring blue bins' depths are
      anticorrelated, down to about -0.4 in simulations [I for the data]. A 1/f kernel scores 1.03, 1.04, 0.98, 0.60, 1.02 averaged over the shifts, but widens HD 209458b's errors 2.5 times. Verdict: keep the
      Matern-3/2 process. The exchange is between touching pixels ("What the row drifts are" above); its physics is not established.
    - Why the process scores 0.67-0.68 on HD 209458b [M, `hd209458b_cause/`, a third independent code]: the prior on a partial transit, plus chance. On pure white noise
      the same fit already gives errors 1.37 times the white-noise ones there, against 1.13-1.19 on the other four visits; the data give 1.56. The blue bins do carry slow noise (2-3
      times white power at periods above 450 s). Noise simulated with the measured spectrum scores 0.88 (16-84 %: 0.77-0.98); 1 % of the simulations reach the data's value.
      The five fake dips all overlap the real transit and hold 2.3 independent tests. The same geometry slid through the 6.3 h before first contact, with a ramp, scores 0.92 for the
      process and 1.51 for white noise (19 overlapping starts, about 5 independent). So the errors are at most modestly too large (true over quoted 0.82-0.88 in
      simulations), and white-noise errors are too small. Verdict: no reason to treat this visit differently.
      Not the cause (score within 0.04): a 390 s oscillation of trace position and flux (also on WASP-107b, HAT-P-12b and WASP-80b), an ingress 8.5 +- 1.1 s off the fixed orbit
      (depths move by about -10 ppm, uniformly), sky, trace width. One length shared by all bins on 390 s means is better in simulations but worse on WASP-107b, WASP-80b and WASP-39b.
      Not established: what moves the trace at 390 s, what the slow blue noise is, and which orbit value is off.
    - Its effect on the fits, from the runs' rows under the final spectra without and with it [M, `verdict_miri.py`, `miri_error_term.txt` in
      `records/retrieval_method_checks/reweighting/`; UV cross sections at room temperature]. It takes no planet off the list of new fits and probably adds
      HD 209458b. The rows were drawn under the small errors, so a wider posterior is reached by few of them. Shift in posterior sigma
      from the run, without and with the term; HD 209458b, HAT-P-12b and WASP-39b are rows of unfinished runs or a stand-in:

      | Planet | C/O | S/O | O/H | Effective rows, before; without; with | MIRI chi-square of the best row, 19-20 bins |
      |---|---|---|---|---|---|
      | WASP-80b | -1.09, -1.92 | -0.23, -1.00 | -0.26, -0.64 | 2161; 935; 189 | 43.9, 17.2 |
      | HD 209458b | -0.41, -0.56 | -0.38, -0.68 | +0.21, -0.07 | 1590; 431; 169 | 81.8, 42.2 |
      | HAT-P-12b | -0.14, -0.09 | +0.28, +0.14 | -0.11, -0.12 | 2334; 861; 932 | 27.8, 23.5 |
      | WASP-39b | +0.79, +0.87 | +0.85, +0.96 | -0.48, -0.60 | 827; 126; 92 | 27.4, 20.7 |
      | WASP-107b | - | - | - | 1138; 4; 4 | 77.0, 26.6 |
  - Verdict: the neighbour rows are good on MIRI and are kept (decided by the maintainer; `static_flag_neighbours`). All
    five spectra now have the new mask ("MIRI sky light under the trace").
- **MIRI: one settling rule, trace terms and extraction width for all five visits** [M, `records/reduction_checks/miri_settling/one_rule/`; every fit with the Matern-3/2 process]. The start-of-visit
  rule, the process, the trace terms and the rest ("The whole recipe" below) are approved by the maintainer and in the spectra since the full rerun; the numbers here are from the tests before it.
  - Start of the visit: the first 30 min cut, then a line and one exponential ramp (5-100 per day), on every visit, HD 209458b included. Change from each production fit, mean / rms in ppm, then the
    fake-dip score: WASP-107b -1 / 9, 1.24; WASP-80b -6 / 27, 0.93; WASP-39b -33 / 72, 1.02; HD 209458b +8 / 31, 0.95 (was 0.68); HAT-P-12b -16 / 76, 0.95. Slopes move by under their errors.
    Rejected: cuts of 10 min or less (the ramp rate piles up at its bound, or early residuals reach 2-5 sigma); a line alone (evidence for the ramp 170-348 in 2 dlnL; it moves HD 209458b by
    -62 ppm). Cuts of 45 and 60 min serve as well; 30 min is the shortest that passes on all five.
    Published practice, 14 MIRI LRS transit papers: 5 have a reduction that cuts 27-30 min (the middle value of all is about 30; range 2 min to 3.5 h), 9 fit one exponential and a line in the main reduction
    (one inferred), and two use exactly this rule: Powell et al. 2024 (SPARTA, 112 integrations) and Grant et al. 2023 (Eureka!, 65 integrations). NIRCam already cuts 30 min.
  - HD 209458b takes the ramp because the whole pre-transit stretch is used (5.8 h, not the 12724 s cut): in simulations the ramp fit is biased by -7 ppm with a pull of 1.01, a line alone by -70 ppm with 1.70.
  - Trace position and width as two linear terms (9 of 14 papers): depths move by 3-7 ppm rms, 18 at most, errors by 0.5 % at most. Position is significant on HD 209458b only (13 of 20 bins by BIC).
  - Extraction half-width: HAT-P-12b (error 241 ppm), 4 rows +6 mean, 19 rms and 3 rows -3, 44, against our 5; WASP-107b, 4 rows +5 / 9 and errors 88 to 93 ppm. No gain in error or score. 10 of 15 papers use about 4 [M, the paper texts].
  - Cleaning every pixel in time: against a running median -2 mean, 12 rms; Eureka!'s `ff_outlier` 0, 4. `ff_outlier` measures its limit over the whole visit, transit included, and in synthetic
    pixels removes 15 sigma hits on HD 209458b (99 %) but few or none on WASP-107b, WASP-80b and HAT-P-12b (0-5 %; WASP-39b 64 %). No gain in error or score: not needed beside the outlier rejection of the optimal extraction.
  - Detector steps, HAT-P-12b from raw data against production (mean / rms of the change over 5-10 um, ppm; errors within 2 %) [M]: first group dropped +12 / 10; with the 390 Hz step as well +12 / 11; first group dropped
    and the RSCD step on +45 / 41, with 2 % more noise. 390 Hz is removed in 7 of 14 papers and RSCD run in 7.
    HD 209458b [M]: first group dropped +2 / 38 with 11 % more point-to-point noise (672 to 747 ppm) and 16 % larger depth errors (83 to 96 ppm); with the 390 Hz step as well +2 / 38, noise 744. The cost comes from its 7 groups;
    the fake-dip score does not change (0.79, 0.80 over 13 edge shifts), and the 390 Hz step changes this visit by 1 ppm on average.
    WASP-80b [M]: first group dropped +11 / 47 with 1 % more noise and depth errors 134 to 139 ppm; with the 390 Hz step as well +11 / 47, errors 135 ppm. The change is 0.28 errors rms over the bins; the last bin moves most, -161 ppm.
    WASP-107b [M]: first group dropped +20 / 18, errors 89 ppm either way; with the 390 Hz step as well +19 / 18, errors 88 ppm.
    WASP-39b [M]: first group dropped with the 390 Hz step +9 / 19, errors 204 to 206 ppm; with 4 rows as well +11 / 19, errors 203 ppm. The fake-dip score stays 1.00 in all three.
    "The 390 Hz step" in these tests is jwst's `emicorr` (joint algorithm), not Eureka!'s `remove_390hz`. Alone, on all five visits [M, `records/reduction_checks/miri_settling/emi_step.py`, `emi_step.log`]: at most 3 ppm in any 0.5 um band, mean 0.7 or less,
    1 to 2 rms. It changes the flux level by at most 1.6 ppm times the depth, so the blank skies, made without it, need no remake. It adds 7 to 23 min to a visit's Stage 1. Decided by the maintainer: on, since the full rerun.
  - Spot mask, WASP-80b (`spot_mask.py`, `spot_mask.txt`), with the process and the 30 min cut: unmasking the two windows (599 integrations) lowers the white-light depth from 29278 +- 27 to
    29133 +- 50 ppm. The 20 bins fall by 156 ppm on average, 83 rms about it, slope -21 ppm/um; the median error is 123 ppm masked, 147 unmasked. The process does not replace the mask, so the mask stays.
    The rule is the survey's one for every visit: mask a crossing only where that visit's paper reports it. Among the five MIRI visits that is WASP-80b alone.
  - The whole recipe [M, `records/reduction_checks/miri_settling/recipe_check/`; decided by the maintainer; in the spectra since the full rerun]: first and last group dropped, 390 Hz noise removed, RSCD off, 5 rows,
    no extra cleaning, a spot crossing masked only where the visit's paper reports one, and the approved start rule, process and trace terms. The check itself ran without the 390 Hz step (above). Stages 1-4 are rerun for the first group. An independent outside review finds no
    error in the test code; it made the same choices except the first group, which it would keep for HD 209458b's precision.
  - Why the first group is dropped: 14 of 15 MIRI transit papers drop it in at least one reduction (Bouwman et al. 2023 keep it), although the STScI settings for MIRI time series and Eureka!'s default keep it [M]. Five tested early
    groups on their data: Welbanks et al. 2024 (WASP-107b) and Chubb et al. 2026 (HD 209458b, 7 groups) fit best without the first and last, Dyrek et al. 2024 gain precision without the first four, Luque et al. 2025 and Dyrek
    et al. 2026 see no change. Five more name or describe the reset effect (the signal does not rise linearly after a reset); four give no reason. Cost: HD 209458b's errors 16 % larger, WASP-80b's 4 %, WASP-39b's, HAT-P-12b's
    and WASP-107b's 2 % or less. With it kept, the depths are lower by 2 to 20 ppm on average, clear of the noise on HAT-P-12b and WASP-107b. Reweighting moves O/H, C/O and S/O by at most 0.15 errors on WASP-80b and HD 209458b [E].
    The final combination against the spectra in use, 5-10 um, mean / rms and median error [M]: WASP-39b (joint orbit) -27 / 65, 162 to 194 ppm; HAT-P-12b -23 / 56, 174 to 206; WASP-80b +15 / 69, 78 to 106; WASP-107b +18 / 40,
    56 to 76. Shortest depth chain at 12000 steps 25, 22, 23 and 25 autocorrelation times. The test was stopped for the full rerun before HD 209458b's bins and the pass bar were done. The fits below still have the first group.
    - The blank skies of the sky correction, remade with the first group dropped [M, `records/reduction_checks/miri_sky_shape/first_group_dropped/`, `compare_excess.csv`]: the depths change by at most 12 ppm (WASP-39b, 7-8 um), 7 ppm elsewhere. One
      blank of 380 groups now fails the side-column test (1.03 against 1.00 %) and is left out; no visit's ramp is near its length.
    - White light: at 12000 steps the depth chain of HAT-P-12b is 19 autocorrelation times long, under the driver's 20; at 36000 it is 42 there and 39 on WASP-80b. All five use 36000 (`white_nsteps`). The channels use 16000, since at 12000 the shortest is only 22 (HAT-P-12b).
    Pipeline fits on our bins against production, mean / rms in ppm, median error: HAT-P-12b -32 / 59, 174 to 208; WASP-39b -20 / 68, 162 to 193; WASP-80b +9 / 49, 78 to 103; WASP-107b +4 / 41, 56 to 77; HD 209458b -4 / 38, 52 to 72.
    Every channel's depth chain is at least 23 autocorrelation times long and its halves agree to 0.15 errors. WASP-80b's white light is not settled at 12000 steps: the process length moves between two solutions and the depth error
    from 45 to 33 ppm; the orbit moves by 0.24 errors at most. A run three times longer is under way.
    Shift of the saved retrieval samples by reweighting, in old errors (O/H, C/O, S/O): WASP-80b -0.31, -0.66, -0.81; HAT-P-12b -0.08, +0.14, -0.48; HD 209458b -0.32, -0.14, -0.38; WASP-39b -0.59, +0.29, +0.55. The last two are
    rough (Pareto shape above 0.7), and WASP-107b has 4 effective samples, so no estimate. Best row's MIRI chi-square: 43.9 to 26.5, 27.8 to 14.1, 81.8 to 35.7 and 27.4 to 13.2, in part from the larger errors [E].
  - Not established: width on HD 209458b and WASP-80b; cleaning on the other four visits. MIRI at 5.0-5.5 um sits 260-450 ppm below NIRCam at 4.7-5.0 um on the three visits compared: partly the counts of the next entry.
- **MIRI counts that depend on brightness, and the level of MIRI** [M, `records/reduction_checks/miri_count_rate/` (`measure.py`, `measure.log`, `mean_ramps.npz`; `even_shift/`) and `records/reduction_checks/unexplained_features/hd209458b_miri/`]. Two effects make a
  transit read too shallow, most at the blue end. Both are measured on stars alone.
  - *After a reset.* Each reading step holds counts beyond the star's own, falling over about 10 readings (1.6 s). They are added counts, not a gain change, and depend only on the charge the row held at the end of the
    last integration: one curve per step fits four stars. HD 209458's counts fall 1.8 times as fast as the curves. In transit the added counts drop by less than the light. Early readings against late ones on the raw
    ramps: WASP-107b -3.1 +- 0.3 % in depth, -1.0 +- 0.3 with the curves taken off; WASP-80b -1.5 +- 0.3 and 0.0 +- 0.3. On WASP-39b and HAT-P-12b it overshoots (+3.9 +- 1.7, +7.2 +- 2.5); a common factor of about 0.7 fits all four.
    The pipeline's slope gives the first steps of a long ramp little weight, so the effect on our depths is half as large there (WASP-39b 47 ppm at 5.1 um against 87 with equal weights).
  - *At a high count rate.* Thirteen exposures of nine CALSPEC stars, 1,200 to 56,000 DN per reading per row, response against rate with a zero point and a drift with date per 0.25 um band and one level per star:
    1.40 +- 0.17 % lost at 20,000 (chi-square 177 for 256 bands). A power of the rate from 0.75 to 2.5 fits as well; A stars alone give 0.98 %. A separate fit with its own ramps and date law gives 1.24 +- 0.36 %.
    HD 209458b's depth is then low by 180 +- 70 ppm at 5-6 um, 73 +- 60 at 6-7 and under 50 at 9-10; WASP-80b's by up to 80 at 5 um if the loss is linear and under 10 if it is quadratic; less on the others.
    A first estimate from two pairs of stars was twice as large, because each pair was observed on different dates and MIRI's sensitivity drifts by about 1 % a year between 5 and 10 um.
  - In the pixels of a bright star the centre loses 4-5 % at 5-5.5 um and its neighbours gain, as when charge pushes light outward. An aperture of 10 rows either side does not bring the lost 1-2 % back, so a wider
    aperture is no remedy. What removes it is not known [I].
  - *Test on HD 209458b*, whose size was not used above: its finished model with gas amounts, haze and mineral cloud free gives chi-square 93-103 for 91 bins as fitted, and 83-95 with the two measured corrections in and nothing
    tuned: 8 to 14 lower on each of seven posterior samples (`refit209b_*.csv`). Left free, their size comes out at 0.8 to 1.4 of the measured one, 1.06 in the middle (each +- 0.2). So the change of its MIRI depths with wavelength is explained.
    Without the mineral cloud chi-square is 21 to 28 higher, against 58 to 76 before the corrections.
  - *What stays is an even shift, which the free offset takes up* [M, `even_shift/shift_in_fits.log`]. With both effects off, MIRI sits below the fits' own models by 295 +- 50 ppm on HD 209458b (165 +- 20 once gases, haze and mineral are
    refitted), 115 +- 55 on WASP-80b, 95 +- 58 on WASP-39b, 217 +- 61 on HAT-P-12b and 324 +- 90 on WASP-107b (the last two from unfinished fits). No common percentage fits the five (-0.82 +- 0.12 %, chi-square 23.9 for 4), so it is not one fixed loss of MIRI.
    - *Part of it belongs to the atmosphere model* [M, `even_shift/simpler_models.log`]. Simpler models (petitRADTRANS, best of three starts), chi-square with the MIRI offset free and at zero, both effects off:

      | Planet (bins) | Equilibrium, mineral | Free gases, mineral | Free gases | Offset, ppm |
      | --- | --- | --- | --- | --- |
      | HD 209458b (91) | 101.4, 101.8 | 79.4, 82.9 | 91.8, 91.8 | +43, -121, +4 (+- 29) |
      | WASP-80b (91) | 171.8, 171.9 | 158.8, 160.1 | 158.8, 160.1 | -11, +30, +30 (+- 31) |
      | WASP-39b (179) | 178.1, 179.8 | 185.6, 189.2 | 187.8, 188.3 | -75, -87, -64 (+- 44) |
      | HAT-P-12b (177) | 182.2, 196.4 | 163.3, 173.2 | 163.3, 173.2 | -298, -195, -192 (+- 44) |
      | WASP-107b (91) | 201.2, 217.3 | 125.0, 130.4 | 160.1, 160.1 | -183, -154, +7 (+- 23) |

      With free gases a zero offset costs 0 to 3.6 in chi-square on three planets, 5.4 on WASP-107b and 10 on HAT-P-12b. On HD 209458b and WASP-107b the shift comes with the mineral cloud: without one the offset is zero. In the survey's own model of HD 209458b, with its temperatures and most gases held, a zero offset costs 18 to 21 in chi-square (`refit209b_*.csv`), and a sample with much mineral has a more negative offset
      (correlation -0.5): the mineral lifts the model's MIRI level and the offset takes it back.
    - *Steps as large lie between all the instruments* [M, `even_shift/level_between_instruments.log`, noise shared by bins included]. NIRSpec reads deeper than NIRCam at the same wavelengths by 0.61 +- 0.17 % of the depth on WASP-39b and
      0.44 +- 0.12 (NRS1) and 0.69 +- 0.11 % (NRS2) on WASP-107b. On WASP-43b, whose atmosphere can make only +-50 ppm between the two NIRSpec detectors and -40 to +100 between MIRI and NRS2, NRS1 is 144 +- 41 ppm (0.6 %) above NRS2 and MIRI 311 +- 58
      (1.2 %) below it with one published orbit, and 212 +- 71 below with all shape parameters free (`wasp43b.log`, `wasp43b_model.log`; public archive products, own white-light fits, no correction for the planet's night side).
    - *What the detectors do, reading by reading on the raw ramps* [M, `nir_by_reading.log`, `miri_by_reading.log`]. MIRI's extra early counts dim by 0.73 to 1.08 (+- 0.07 to 0.12) of the star's own fall, and the pipeline's depth is 0.24 % too shallow on WASP-107b
      and WASP-80b and within 0.05 % on the other three. The first pairs of NIRSpec's 20 readings run 0.9-1.3 % (NRS1) and 0.6-0.7 % (NRS2) slow, those of NIRCam 0.4-1.1 % fast. If those counts do not follow the star, NIRSpec depths are 0.24-0.37 % too deep and
      NIRCam's 0.14-0.32 % too shallow, together close to the 0.4-0.7 % seen between them [I]. NRS1 shows it in the depths themselves (strength 0.87 +- 0.16 on WASP-107b and 0.84 +- 0.40 on HAT-P-1b, 1 expected); on NRS2 (0.12 +- 0.40, -1.11 +- 0.90) and NIRCam the test cannot tell.
      Between faint and bright columns the error differs by at most 0.17 % of the depth, under one bin error, so it moves the level and hardly the shape.
    - *Measured and too small*: limb darkening and orbit left free on all 47 light curves (HD 209458b's MIRI depth moves by 4 to 19 ppm, no MIRI depth by more than 1.7 errors of the freed fit; `free_limb_darkening.log`), settling of the detector at the start of the visit
      (at most 0.4 %, of both signs), the band strengths of the opacity tables (within 10-15 % of laboratory values quoted from memory [E]), spots on HD 209458 and WASP-39 (too few). A drift left late in MIRI's ramps, -0.4 % in the mean and -1.0 % at 7.5 um, does not show in the
      spectra: its pattern has amplitude 0.0 +- 0.14 on WASP-80b, -0.6 +- 0.25 on HD 209458b and -0.1 to -0.65 +- 0.16 on WASP-107b, where 1 is expected; WASP-39b (+0.6 +- 0.4) and HAT-P-12b cannot tell (`late_drift.log`).
    - Papers find the same sign and size and give no cause: WASP-107b 282 ppm (Welbanks et al. 2024), WASP-80b 120 +- 24 ppm (Triantafillides et al. 2026).
    - *Optimal extraction reads MIRI's blue end too shallow* [M, `even_shift/plain_or_optimal.log`, `aperture_width.log`]. The star's image is narrower in transit than outside it: on HD 209458b at 5-5.5 um the central column alone reads
      1,918 +- 131 ppm shallower than 11 columns together and three columns 515 +- 64 shallower, while more than 11 columns gain nothing. Optimal extraction weights the centre with one fixed profile, so it reads shallow too. Plain sums over the same
      rows are deeper at 5-5.5 um by 46 +- 2 (HD 209458b), 47 +- 4 (WASP-80b), 54 +- 4 (WASP-107b), 42 +- 19 (WASP-39b) and 64 +- 16 ppm (HAT-P-12b), by 25-80 up to 7 um and by nothing clear past 8.5 um except on HD 209458b (+24 +- 6). NIRSpec and NIRCam show at most 10 ppm, mostly 0 to 3.
      SOSS is summed plainly already. Likely cause: charge that spills into the neighbouring pixels when the centre fills [I]; the brightest blue pixels end every integration at 23,000-45,000 DN on all five although the stars differ by a factor of 27 in count rate, and the effect is alike.
      Against the fits: with the offset free and the two shared count errors in, the change can move no parameter by more than 0.09 (HD 209458b), 0.32 (WASP-80b), 0.60 (WASP-107b), 0.76 (WASP-39b) and 0.64 (HAT-P-12b) of its width [M, linear]. Below the 1 sigma of the rerun rule, so nothing is refitted for it.
      It is neither corrected nor in the errors. Proposed, not decided: plain sums on MIRI at a next full rerun.
    - *What is then left.* MIRI at 5-5.5 um sits 321 +- 30 ppm below the near infrared at 4.7-5 um on the five planets (chi-square 2.9 for 4). The two count effects make 147 of it and the extraction 50. That leaves 123 +- 30 (0.7 % of the depth, chi-square 3.3 for 4), or nothing (-201 +- 50
      before, about 0 after) if each spectrum may slope through the gap. NIRSpec and NIRCam differ from each other by as much.
    - *HD 209458b's own 165 +- 20 ppm* (after the count effects, all of MIRI): plain sums give back about 30 on average over MIRI, and curved instead of straight baselines 75 (NIRCam 41-43 lower, MIRI 33 +- 11 higher; "Fresh search for problems in the 33 reductions"). About 60 is left [E],
      no more than the steps between NIRSpec and NIRCam. Its visit ends 0.86 h after first contact, so the baseline part cannot be settled without a full transit.
    - *An independent analysis of the same files* agrees on a common tendency of MIRI to read shallow and on detector and extraction as the leading cause, with moderate confidence. It found the extraction effect. At the same wavelengths (4.74-4.92 um, three MIRI rows below our cutoff) it gets MIRI
      336 +- 102, 320 +- 86, 175 +- 67, 396 +- 133 and 707 +- 96 ppm shallower than the near infrared (order as above), so the atmosphere cannot make the step at those wavelengths. Baseline, orbit and limb darkening come out small there too; spots could matter on WASP-107b only.
      It holds that the brightness effects need correcting and not only an offset; here they are errors that the bins share. The inputs it read without those errors are the first fits; WASP-80b and HD 209458b have been refitted with them since, WASP-107b is being refitted.
    - Verdict: the step is several effects of 0.1-1.8 % of the depth, not one error. No rerun follows beyond the three refits with the shared count errors. The free offset (+-600 ppm) takes up a constant step, whatever makes it. HAT-P-12b's larger shift is the next entry. A level step and a mineral cloud look alike, so the mineral amount depends on leaving the offset free: at zero it is 0.7 to 0.9 dex lower on HD 209458b (`refit209b_*.csv`, seven samples).
    - *HAT-P-12b's 192 +- 44 ppm* (free gases, both count effects off) [M, `even_shift/hatp12b_causes.log`, `hatp12b_start_term.log`, `hatp12b_slit.log`]. It is a sum of small known effects, two of them on MIRI and one on NIRISS, which sets the reference level:

      | Put in, one after the other | MIRI offset, ppm | Chi-square (177 bins), offset free and zero |
      | --- | --- | --- |
      | nothing | -192 +- 44 | 163.3, 173.2 |
      | plain sums for optimal extraction (+64 to -33 ppm from 5 to 10 um), and the light of the planet's own night side at 900 K (14 to 33 ppm) | -137 +- 44 | 163.1, 168.4 |
      | NIRISS with the limb-darkening strength its light curves ask for (depths 26 to 44 ppm smaller) | -93 +- 44 | 158.2, 160.6 |
      | unocculted spots, 3 +- 3 % at 3800 +- 220 K, one cover for all visits | -37 +- 44 | 156.4, 156.7 |

      - After the first three effects a zero offset costs 2.4 in chi-square (1.6 sigma; 93 over 44 gives 2.1, but the 44 holds the atmosphere fixed), so nothing more is needed. The spots take the rest but are not asked for (1.8 lower for two parameters); such a cover is usual for a K4 star (mean 1.4 %, upper 4 %, Rackham et al. 2019), and the planet crosses a spot in the NIRISS visit. With a cover of its own for each visit the fit is no better (154.3 and 157.4 for two more parameters).
      - The NIRISS part: its white light wants limb darkening 1.029 +- 0.007 times the model's (chi-square 17.6 lower), most at 1.54-1.79 um (1.060 +- 0.014, 17.4 lower, depth -66 ppm), where the fits also miss the spectrum by +46 +- 11 ppm. NIRSpec wants none (0.982 +- 0.014).
        It goes into the limb-darkening reweighting planned for every planet, not into a rule for this one.
      - Only 6 of the 10 in chi-square that a zero offset costs at first sit in MIRI's bins; NIRISS and NIRSpec hold the rest. Without NIRISS the offset is -155 +- 44 and a zero one costs 2.9, without NIRSpec -134 +- 44 and 3.1.
      - *Not the cause.* The start of the visit: five forms of the term that fit about as well give 18,702 to 18,766 ppm for 5-9.9 um from five cuts (18,713 +- 30 in use); a line alone is rejected by 500 in BIC.
        Sky left under the trace: 1 % of the sky would take 33 ppm at 5 um and 364 at 9.9, so it bends the spectrum; left free it comes out at 0.2 +- 0.6 % and the offset stays at -153 +- 73.
      - *A second MIRI transit cannot decide.* In the slit (program 6219, 2025), refitted with our orbit, 5-9.9 um reads 18,567 +- 80 or 18,876 +- 81 ppm, by where the sky is taken, against 18,653 +- 38 here. It blocks the light below 4.5 um that folds back to about 5 um in the slitless mode, and still reads no deeper at 5-5.6 um
        (18,075 +- 190; its first channel is suspect by its own paper, Dyrek et al. 2026). That folded light also makes the comparison at 4.74-4.92 um above unsafe on the slitless side.
      - No refit follows: the shift is even to within the bin errors and the free offset holds it.
  - *HD 209458b's three high bins at 8.0-8.75 um* [M, same folder, `silicate_band.py`]: +148 +- 48 ppm above the finished fit, which three neighbouring bins reach by chance in 0.6 % of cases. With the two corrections in and gas amounts, haze and
    mineral cloud refitted they are +104 +- 49 ppm above, which happens in 38 % of cases, so no cause is needed. In an outside analysis of the finished fit no gas gives it and quartz grains gain 4.8 in chi-square. No other MIRI planet shows it.
  - Published practice (`records/reduction_checks/miri_settling/recipe_check/papers_miri_steps.csv`): most papers drop the first reading, a few the first four, five or twelve; none corrects either effect. Skipping every
    reading that holds a reset signal needs about ten, and HD 209458b has seven.
  - Verdict: not corrected; two errors shared by all bins of a visit (`extensive_methods.md` "Errors added to the fit's"). An outside review checked the code and the size, found the ramp weights and the gain by row missing, now in, and
    would rather correct the depths.
    HD 209458b's finished fit reweighted to the two errors [M, 3,081 rows computed again; `records/retrieval_method_checks/reweighting/` (`scripts/miri_shared.py`, `results/miri_shared_<case>.log`)]: O/H -0.4, S/O -0.55 and the mineral -1.2 of the old widths, C/O unchanged, with 91 of 1,492 effective rows left (6 %), so it fails the reweighting rule.
    WASP-80b's keeps 29 of 1,222 and fails too. WASP-80b's new fit is finished (O/H, C/O, S/O and Kzz within 0.4 of their old widths; 31 % of its weight has a mineral mass fraction below 1e-7, against 0.03 % before); HD 209458b's is finished too (S/O -0.97, O/H, C/O and Kzz within 0.4 of their old widths; vulcan-retrieval notes "Survey: the fits on the full-rerun spectra").
    Weighted back to the old errors, 3,667 rows of HD 209458b's new fit give its old fit again (every parameter within 0.2 widths, log evidence change -2.61 against -2.55), so the errors alone moved it [M; `scripts/miri_shared_back.py`, `results/miri_shared_back_hd209458b.log`]. The first test,
    from the old rows, gave S/O only -0.55: 91 effective rows did not reach the MIRI offsets above -200 ppm that the new errors allow.
    The other three were checked before their fits ended [M, about 1,440 rows each from the checkpoints; `scripts/miri_shared_early.py`, `results/miri_shared_early_<case>.log`]. WASP-107b keeps 29 of 777 (4 %, 95 % range 2 to 22 %; Pareto k 3.3) and fails, so it is
    fitted again too; with the errors half as large it keeps 30 % but still has k 0.9. HAT-P-12b (101 % kept) and WASP-39b (102 %) pass: no parameter moves by more than 0.07 widths, so neither needs a new fit. Both also pass on their finished rows (`results/miri_shared_<case>.log`): at most 0.01 widths on HAT-P-12b and 0.08 (the mineral) on WASP-39b.
    The MIRI files of these two in vulcan-retrieval `data/survey/` are therefore still the ones their fits used, on purpose, and differ from what the builder writes now: same depths, bin errors at most 4 % (HAT-P-12b) and 7 % (WASP-39b) smaller, and the error of the mean MIRI level 44 against 49 ppm and 44 against 47 ppm [M]. The new files go in at their next full fit.
    For HD 209458b with the depths corrected instead: O/H -0.8, S/O -0.75, mineral -2.0, from too few rows to trust [E].
- **MIRI start-of-visit treatment, all five visits** [M, `records/reduction_checks/miri_settling/` (`lib.py`,
  `run_grid.py`, `analyse.py`, `analyse.log`, `treatments_summary.csv`, `depth_changes_per_bin.csv`,
  `envelope_admissible.csv`, `quad_check.log`); a least-squares copy of the production Stage 5 model on the Stage 4
  sci light curves, the ramp rate profiled over 21 values in 5-100 per day, orbit fixed at production (refitting it
  moves the spectra by 0-9 ppm and under 0.6 ppm/um); cuts of 0 to 160 min, each with and without the ramp; a
  treatment counts as admissible when the white light's first three 10-min residual bins are under 3 sigma, the
  ramp rate is off its bounds, and a no-ramp fit is not rejected by BIC (over 10) nor still drifting]. Fitter floor
  against production: HAT-P-12b 57 ppm rms, slope +9 +- 7; WASP-39b 23 ppm, -8.5 +- 2.8; the others 1-5 ppm.
  - HAT-P-12b (cut 6 integrations, ramp): the white flux starts 3200 ppm low and rises (e-fold 72 min), still
    above 100 ppm at ingress. BIC prefers the ramp by 599, 572, 355, 140 and 31 at cuts of 0, 2.4, 20, 40 and 80
    min, and is level (-6) at 120 min. With the ramp the white depth is flat (18606-18645 ppm) from cut 0; without
    it it climbs 18193 to 18510 ppm with no plateau. Admissible treatments (ramp, cuts 0-120 min) move the
    spectrum by offset -61 to 0 ppm and slope -18 to +23 ppm/um against its own slope error of 25.5. Leaving the
    ramp out, which the data reject, would move the slope by -279, -140 and -75 ppm/um at cuts of 2.4, 80 and 120
    min; a quadratic baseline instead (rejected by 78.5 in BIC) by +186.
  - WASP-39b (cut 9, ramp): starts high (+3990 ppm, e-fold 48-58 min); admissible slopes -32 to +22 against 23.4;
    leaving the ramp out shifts the offset by +170 to +400 ppm.
  - WASP-107b (cut 250, ramp): the ramp rate is at its bound for cuts under 20 min (the start-trim finding);
    from 20 min the white depth is flat; admissible slopes -2.6 to +21.4 against 8.7.
  - WASP-80b (cut 800, ramp): admissible slopes -29 to +3.5 against 12.8; the extremes are the short cuts (0 and
    2.5 min, -25 to -29), and cuts of 20 min or more agree within 0.3 of the slope error.
  - HD 209458b (cut 10,000, no ramp, partial transit): admissible slopes -6 to +6 against 8.4; without the ramp
    the white depth reaches the ramped value only at 212-254 min, which supports the long cut.
  - Verdict: WORKED. With each visit's production ramp choice, the start cut moves no visit's spectral shape by
    more than about 2 of its slope errors, and mostly by what removing data does by chance. The one large
    dependence is ramp against no ramp on HAT-P-12b and WASP-39b, and the data reject the no-ramp fits on both.
  - Composition: the retrieval's free MIRI offset absorbs a constant, not a slope or a band. On HAT-P-12b's 19
    retrieval bins, an outside review computed band contrasts (7.25-7.75 and 8.25-8.75 um, each against its
    neighbouring half-microns) from `depth_changes_per_bin.csv`: ramped cuts of 50-200 integrations move them by
    -3 to +76 ppm, a 300-integration cut by +162 and +114, and the rejected 200-integration fit without a ramp by
    -86 and -169, against diagonal errors of 150 and 178 ppm [E]. No paired retrieval has been run.
  - Open: an outside review finds a transient in the bluest HAT-P-12b bins in the first 20 integrations after the
    cut (5.31 um: +14,627 ppm between the first two 10-integration means in `optspec`, +83 in `stdspec`), so it is
    in the optimal extraction. Checked since: it is real and moves the slope by only +8 +- 8 ppm/um ("MIRI pass-bar
    traces: WASP-80b and HAT-P-12b") [M].
- **MIRI: fits of the published light curves** (WASP-39b, 2783/1, Zenodo 10055845, Powell et al. 2024)
  [M, `records/reduction_checks/baseline_miri/`: `run_fit.py`, `compare_spectrum.py`, `bic_white.py`, `steps.log`,
  `compare_spectrum_lsq.log`; least squares only, no sampling]. The record holds its Eureka! light curves as
  figure products (28 channels of 0.25 um, 1770 integrations) and no Stage 3 or Stage 4 output, so only the fit
  can be matched. Depths are ours minus the record's published Eureka! spectrum.
  - What the inputs already carry: the first 9 integrations removed, a 4 sigma clip applied (masked points are
    NaN), and errors already scaled to the scatter (the fitted error multiplier is 0.997 to 1.008).
  - What could not be reproduced: the record's sampler (NUTS with starry; replaced by batman), and its
    decorrelation against trace position and width (no such series is published).
  - `record` (the record's control files as far as Eureka! 1.4 runs them), 20 bins of 5-10 um: mean -24.6 ppm,
    rms 168 ppm, median 0.42 and largest 2.12 of the published error. The 8 bins past 10 um: mean +565 ppm.
  - One change at a time from `record`, mean shift over 5-10 um: limb darkening fixed (quadratic, Stagger)
    -52 ppm; orbit from our own white-light fit +47 ppm; white band of 5-10 um +8 ppm; **no ramp +466 ppm**.
  - The BIC rule of the time added the ramp on this visit: BIC(line) - BIC(line + ramp) = 1423 for the white
    light curve (limit 10; n = 1754). That rule is replaced ("The ramp choice: three test rounds, then one
    rule"); the visit's paper fits a ramp, so the visit still takes one.
  - The survey's settings with the ramp (`ours_ramp`), 5-10 um, against the three published reductions: Eureka!
    mean -78 ppm, median 0.40, largest 3.07 (the 8.875 um bin); SPARTA -29 ppm, 0.61, 2.06; Tiberius -13 ppm,
    0.47, 1.81. With one constant removed against Eureka!: offset -60.5 ppm, median 0.57, 1 bin of 20 beyond
    2 sigma. Without the ramp (`ours`) the spectrum is +377 ppm high, median 2.32.
  - The single steps do not add up to `ours_ramp`, and the 56 ppm once called left over is explained [M,
    `records/reduction_checks/baseline_miri/mismatch_trace/``item2/` (`logs/ladder_cmp.log`, `ladder_bins.log`, `r1start60_*.log`, `profile_r1_ch15_ours_ramp.log`,
    `profile_all.log`)]: rerun with the committed code, `record`, `step_ld`, `step_orbit` and `step_band` reproduce
    exactly, but `ours_ramp` gives -35.1 ppm, not -78.0. The 43 ppm gap sits in the bins at 8.375-9.375 um, whose
    ramp rate has a flat valley with two least-squares branches (8.875 um: r1 8, depth 20449; r1 42.5, depth 20901;
    delta chi-square about 6); starting r1 at 60 reproduces the logged run to 1-2 ppm per bin, starting at 25 or 8
    gives -35. Eureka! also hands one channel's fitted values to the next, so the chunk layout moves the result
    (-2.7 to -53.4 ppm against `record`). Steps re-optimised at the global r1 optimum add to -0.7 to +1.6 ppm
    against a combined -19.8: they are not additive, because the white-light orbit depends on limb darkening,
    band and ramp. Verdict: optimizer branch and orbit-source jitter of about +-40 ppm, no missing setting.
    Production samples r1 with emcee (78 % of samples below 10 per day at 8.25-8.5 um), so its errors carry this,
    and the free MIRI offset absorbs a mean shift.
  - Past 10 um every setup with a ramp is 520 to 650 ppm above the published Eureka! spectrum on its own light
    curves (0.6 to 0.9 of its error per bin), and `ours_ramp` is +332 ppm above SPARTA and +767 ppm above
    Tiberius. These bins enter no fit. The excess is stable at the global r1 optimum (+546 to +617), and limb
    darkening, orbit, band, clip, priors, tolerance, r1 start and trace terms do not make it. About half is the
    estimator: in 5 of 8 bins the least-squares r1 sits at its lower bound (5.0-5.4) while the posterior median is
    8-83, and short emcee runs give posterior medians +265 +- 180 ppm above the published spectrum, against +565 +-
    179 for least squares (below 10 um -36 against -25) [M, `records/reduction_checks/baseline_miri/mismatch_trace/``item2/logs/short_vs_lsq.log`]. The chains are not
    converged in the red bins (no autocorrelation estimate, three bins with a negative-radius lobe), so the
    remainder is not shown either way.
  - The 5 sigma clip masks no channel point beyond the record's own 4 sigma masks.
  - Not done: sampling (the errors of our fit are untested), and every stage before the light curves.
- **The ramp choice: three test rounds, then one rule** [M, `records/reduction_checks/ramp_rule/` (`bic_ml.log`,
  `ramp_reach.log`, `r1_profile_nrs2.log`, `miri_depth_convergence.log`, `r3_ngts_shift.log`,
  `depth_effects.log`, the `*_compare_soft.log` runs, `miri_r1_fixed_compare.json`); the per-visit table
  `records/planet_selection/ramp_by_paper/ramp_by_paper.csv`].
  Tried: the ramp added where it lowers the white-light BIC by more than 10, r1 uniform 1-500 per day, r1 fixed
  in the channels at its white-light median.
  - The BIC read the model at the posterior medians: on NGTS-2b up to 51 above the maximum-likelihood value for a
    ramp fit, and on NRS2 the choice flips (7.7 at the medians, 17.7 at the maximum likelihood).
  - The rate bound decides it. Profiled over r1, 6 of the 16 G395 detectors take a ramp by the margin with r1
    up to 500, 5 of them with r1 on the 500 edge (a time scale under 3 min), where the ramp takes up the first
    integration (its residual reads -6.0 to -7.4 sigma on all five) [I]; with r1 up to 100, 2 of 16 (NGTS-2b
    NRS2 and TOI-1130b NRS1, both at r1 = 1). The papers
    on these visits fit no ramp. On NGTS-2b NRS2 the ramp moves an accepted spectrum by +0.80 errors on average,
    2.97 at most (`r3_ngts_shift.log`).
  - With r1 fixed in the channels, WASP-39b MIRI fails all four pass-bar checks (median 1.09 sigma, error ratio
    0.68, slope 3.9 scaled errors; `miri_r1_fixed_compare.json`); with r1 free in
    every channel, as Powell et al. 2024's file has it, it passes all four with r1 uniform over 1-500, 5-500 or
    1-100 (5-100 itself was not run; a normal prior on r1 failed), and the depths move by up to 3.3 errors
    (`depth_effects.log`). Those passes are with the chain floor relaxed (the `*_compare_soft.log` runs): the
    channels with no ramp miss 20 autocorrelation times, down to 10.6 (the floor has since been limited to the depth).
  - Verdict: FAILED, replaced. The ramp is listed per visit from that visit's paper, as tilt events are, with r0
    and r1 free everywhere and r1 uniform 5-100 per day (`extensive_methods.md` "Light curves").
- **HAT-P-12b (G395M, 1281/2) from raw data at Stage 3 revision 4, earlier limb darkening: pass** [M,
  `data/inhouse_reductions/HAT-P-12b/compare.json` at `fb124ad`, Stage 3 revision 4] against Crouzet et al. 2025
  (CASCADe), 114 bins of 0.02 um: offset -1.2 ppm, median 0.38 sigma, no bin beyond 2 sigma, error ratio 0.86, slope
  -8 +- 26 ppm/um, shortest chain 43 autocorrelation times, median error multiplier 1.26. Three published bins
  are not compared (2.84-2.88 and 5.16-5.18 um). The former outlier bin (4.16-4.18 um) reads 18640 +- 108 ppm
  against the published 18811 +- 133 (-1.3 sigma after the offset); before the bad-column rule and the repairs
  it read 18183 +- 101 (-3.8 sigma). The science spectrum has 58 bins.
- **WASP-166b (G395M, 2062/3) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Mayo et al. 2025 (0.018 um
  bins, 128 bins) [M, `data/inhouse_reductions/WASP-166b/compare.json` at `fb124ad`]: offset +35.8 ppm, median 0.251
  sigma, no bin beyond 2 sigma, error ratio 0.938, slope +21.9 +- 10.8 ppm/um (2.0 sigma), median error multiplier 1.51,
  shortest chain 43 autocorrelation times. The former outlier bin at 3.474 um reads 2827 +- 48 ppm against the
  published 2857 +- 56 (-0.39 sigma after the offset); the largest residual is 1.07 sigma (4.966 um). The
  science spectrum has 58 bins. The +35.8 ppm offset is split in the next entry.
- **WASP-166b offset ladder: the +36 ppm against Mayo et al. 2025 is the limb-darkening rule** [M,
  `records/reduction_checks/baseline_w166/`: `offset_ladder.py`, `offset_sampler.py`, `offset_injection.py`, each
  with its log, and the two tables]. One least-squares recipe on the driver's own light curves (Stage 3 revision
  4, the 128 compared bins), one change a rung. Offsets and slopes carry the pass bar's weights; a slope error
  is scaled by the scatter about the line, since the two reductions share their photons.

  | Rung | Offset (ppm) | Slope (ppm/um) |
  | --- | --- | --- |
  | 0. The driver, emcee (`compare.json`) | +35.8 | +21.9 +- 3.9 |
  | 1. The survey's recipe by least squares: own orbit, model limb darkening, a line | +36.4 | +22.7 +- 3.9 |
  | 2. The published orbit (a/R* 11.57, 88.40 deg) in place of ours (11.429, 88.184 deg) | +30.0 | +23.2 +- 3.8 |
  | 3. Our orbit, u1 and u2 free in 0-1 | +29.9 | +17.9 +- 3.0 |
  | 4. The published orbit, u1 and u2 free | +14.0 | +18.5 +- 3.1 |
  | 5. Rung 4 with the published trace position and width terms | +14.5 | +17.1 +- 2.7 |
  | 6. Rung 5 sampled, posterior median (the published estimator and priors) | +8.0 | +8.5 +- 2.4 |

  - Rung 1 reproduces the driver (least squares minus emcee +0.9 ppm, scatter 1.8 ppm).
  - The orbit and the coefficients do not add: together they take 22.4 ppm (rung 1 to rung 4).
  - The two orbits are one choice. Mayo et al. 2025 (Table 12) hold the orbit of their own white-light fit of
    this visit, with limb darkening free: a/R* 11.57 +0.12/-0.11, 88.39 +0.16/-0.15 deg. Our white light curve
    gives 11.606 +- 0.120 and 88.433 +- 0.166 deg with u1 and u2 free, and 11.423 +- 0.100 and 88.176 +- 0.122
    deg with the model's coefficients.
  - Rung 6 (emcee, 32 walkers, 2500 steps): the posterior median reads below least squares by 3.7, 4.1, 10.6
    and 23.9 ppm in the four quarters of the band, blue to red; the error ratio against the published table is
    1.02. The free coefficients sit at a bound in 51 (u1) and 38 (u2) of the 128 least-squares fits.
  - **Known-answer test of the published estimator** (`offset_injection.log`): synthetic light curves with the
    published depths, the published orbit, the model's coefficients and white noise at each channel's real
    scatter. Least squares with free coefficients returns the injected depth (-0.4 +- 4.9 ppm). The posterior
    median reads low by 13.9 +- 4.8 ppm; against least squares on the same noise, -13.5 +- 1.0 ppm with a slope
    of -13.3 +- 0.9 ppm/um (quarters -3.9, -7.5, -15.8, -26.9 ppm), the pattern of the real data. So if the
    model's coefficients are right, the published depths are low by about 4 ppm at 3 um and 25 ppm at 5 um, from
    the prior's edge at zero (`errors_found.md` item 17). One noise draw a channel; repeated with 200 draws
    and correlated residuals in "Limb-darkening rule test".
  - So about 29 of the 36 ppm, and 14 of the 23 ppm/um, follow from fitting limb darkening or holding it at the
    model. The white light curve prefers stronger limb darkening than the Stagger node (u1 + u2 0.241 against
    0.194): chi-square falls by 55 of 26,861 for two parameters, which is 18 after the error multiplier and
    about 6.5 after the correlated-noise ratio of 1.67, near 2 sigma [I]. The same paper's SOSS white light
    curve gives a/R* 11.07 +0.12/-0.11 and 87.78 +0.13/-0.12 deg, on the other side of our orbit. The planned
    MPS-ATLAS coefficients lower our depths by 4 ppm (`ld_grids/bias.csv`).
  - Left in the light curves: +8.0 ppm and +8.5 +- 2.4 ppm/um. The constant matches earlier numbers [I, other
    bases: 132 bins]: our Stage 1 +4.8 ppm and our Stage 2-4 settings +2.8 ppm ("WASP-166b replicas"). The slope
    is not assigned: the difference is +7.0 +- 1.6 ppm below 4.6 um (96 bins) and +27.0 +- 5.4 ppm above (32
    bins). Flux and wavelength are 93 % correlated there, so an additive term such as the background cannot be
    told from a red-end effect. It is not noise: with the published model our errors are 1.02 to 1.03 of the
    published ones in every quarter of the band. It is not one bin: red bins with no masked column read
    +20.9 +- 3.8 ppm against +6.8 +- 1.5 ppm in the blue (`mask_check.log`). Stages 2-4 were then run
    again from the archive's rate files ("WASP-166b red excess: four arms").
  - Verdict: the constant is explained and changes no result (each retrieval fits one offset a group). The
    slope is two thirds explained; the rest is split further in the next entry.
- **WASP-166b red excess: four arms from the archive's rate files** [M,
  `records/reduction_checks/baseline_w166/`: `run_mayo.py`, `arm_depths.py`, `arm_compare.py`, and `arms/`
  with the launcher, the five depth tables and `arm_compare.log`]. The six rate files of today's archive
  (jwst 3.0.0, context 1584; the paper used 1.13.3) go through Stages 2-4 twice: the published recipe (`mast`:
  its control files, 10 hand-masked columns, median frame from all files) and the driver's (`ours`: 54 masked
  columns). Each is run with the median frame of Stage 3 made from all six files and from the first file only
  (`nf1`; the driver's setting is `nfiles 1`). `driver` is the production product (our Stage 1, first file).
  Every arm is fitted by least squares with the published orbit, a line and the trace terms. Numbers are
  means over the 104 of 128 bins that hold no masked column in any arm, in the bands 2.8-3.4, 3.4-4.0,
  4.0-4.6 and 4.6-5.2 um.

  | Difference (ppm) | 2.8-3.4 | 3.4-4.0 | 4.0-4.6 | 4.6-5.2 | Slope (ppm/um) |
  | --- | --- | --- | --- | --- | --- |
  | `mast`, free limb darkening, minus published | +2.6 +- 0.6 | +6.0 +- 1.4 | +9.9 +- 2.0 | +28.9 +- 3.8 | +13.8 +- 1.8 |
  | `mast` minus `ours`, all files (the recipe of Stages 2-4) | -1.5 +- 1.3 | -1.7 +- 1.9 | -4.2 +- 2.4 | -7.2 +- 3.9 | -2.7 +- 1.9 |
  | `mast`: all files minus first file | -7.1 +- 0.8 | -10.2 +- 1.2 | -31.7 +- 2.2 | -4.4 +- 9.8 | +1.7 +- 4.1 |
  | `ours`: all files minus first file | -7.7 +- 0.7 | -12.1 +- 1.3 | -32.6 +- 2.1 | -6.4 +- 9.9 | +1.1 +- 4.1 |
  | `ours`, all files, minus `driver` | -4.7 +- 0.5 | -8.8 +- 0.5 | -7.5 +- 1.2 | -12.5 +- 2.6 | -4.1 +- 1.1 |
  | `ours`, first file, minus `driver` | +3.0 +- 1.0 | +3.2 +- 1.4 | +25.1 +- 2.3 | -6.2 +- 11.1 | -5.2 +- 4.5 |
  | `mast` minus `driver` | -6.2 +- 1.4 | -10.5 +- 1.9 | -11.7 +- 3.0 | -19.8 +- 4.7 | -6.8 +- 2.2 |

  The first row has the free coefficients; the others have the model's coefficients held fixed.

  - **The published recipe reproduces the published spectrum.** What `mast` leaves against the published
    table (row 1) is the shift of the published estimator: the 200-draw test gives +3, +9, +18 and +28 ppm at
    3.03, 3.74, 4.46 and 5.04 um ("Limb-darkening rule test"), and `mast` leaves +2.6, +6.0, +9.9 and +28.9 ppm
    in the bands 2.8-3.4, 3.4-4.0, 4.0-4.6 and 4.6-5.2 um: within about 8 ppm (4.0-4.6 um is 8 ppm below), with
    single channels against band means. So no red excess beyond that is left on the published side, and the
    archive's newer calibration does not matter at this level.
  - **The recipes of Stages 2-4 agree** on the same rate files: under 8 ppm in every band, slope 1.4 sigma.
  - **The median frame from the first file only makes depths deeper on these rate files:** by 7 and 11 ppm
    below 4.0 um and 32 ppm at 4.0-4.6 um, in both recipes. Past 4.6 um the first-file arms are twice as
    noisy (band errors 9-11 ppm against 4-6).
  - **The production product does not show that 32 ppm.** It uses the first file too, but on our own Stage 1,
    and sits 5 to 13 ppm above the all-files arm in every band.
  - **The same pair from raw data through the driver** (`arms/driver_nfiles.sh`, `drv.log`, `drv_nf1.csv`,
    `drv_nf6.csv`, `drv_compare.log`): the raw files were downloaded again and run through a copy of the
    driver, Stages 1-4, with the median frame from the first file (`drv_nf1`) and from all six (`drv_nf6`).
    - `drv_nf1` equals the production product in every bin (largest difference 0.0 ppm, both fits): Stages
      1-4 repeat exactly from a new download, on other CPUs.
    - First file minus all files, on our own Stage 1: +0.1 +- 0.1, +0.5 +- 0.2, +1.2 +- 0.5 and +4.1 +- 1.2
      ppm in the four bands; slope +2.2 +- 0.5 ppm/um. The bin errors are 30 to 60 ppm. So `nfiles 1` does
      not move this visit's production spectrum. That is one visit: the other nine are not tested.
    - Our Stage 1 minus the archive's, same recipe, all files (`drv_nf6` minus `ours`): +4.6 +- 0.4,
      +8.3 +- 0.5, +6.3 +- 1.0 and +8.5 +- 1.6 ppm; slope +1.9 +- 0.7 ppm/um. A constant near 7 ppm.
    - Why the archive's rate files respond to the first-file frame by 32 ppm and ours by 1 ppm is not
      known. The two Stage 1 products differ in the jwst release and in the group-level background step,
      which only ours has (`grouplevel_bg True` in the saved Stage 1 control file). The all-files frame is
      the stable one: it gives the same depths on both Stage 1 products to a constant near 7 ppm.
  - **What is left of the tilt:** `driver` minus `mast` is +6.8 +- 2.2 ppm/um, about 10 ppm more in the red
    than in the blue. It is the sum of three small terms: the recipe of Stages 2-4, 54 masked columns
    against 10 included (2.7 +- 1.9), the first-file frame (2.2 +- 0.5) and our Stage 1 (1.9 +- 0.7).
  - **The whole slope against the published table** (+22.4 +- 3.6 ppm/um, fixed coefficients): 15.6 is in
    `mast` already (the limb-darkening rule and the published estimator), 6.8 is the three terms above.
  - **The same pair on WASP-15b (G395H, both detectors)** [M, `records/reduction_checks/nfiles_pair/`:
    `pair_depths.py`, `WASP-15b/` with the launcher, logs and tables]: raw data downloaded again, Stages
    1-4 in a copy of the driver, the median frame from the first file and from all three; 30 bins a
    detector, one least-squares fit with the driver's orbit. First file minus all files: NRS1 +0.2 +- 0.1
    ppm (largest bin 1.7 ppm, slope -0.7 +- 0.3 ppm/um); NRS2 +0.7 +- 0.2 ppm (largest bin 4.8 ppm, slope
    +1.1 +- 0.6 ppm/um). The first-file arm equals the production light curves in every bin (0.0 ppm), a
    second exact repeat from a new download.
  - Red-end checks on the production Stage 3 [M, `records/reduction_checks/baseline_w166/red_end_checks/`]
    (sigma: the published red-bin error, median 91 ppm). Production minus published, 4.6-5.2 um band minus
    2.8-4.6 um: +34 +- 8 ppm (0.37 sigma); of it the published free-LD estimator +22.7 +- 3.4 (item 17), our fixed
    LD -5 +- 6, light curves +16.2 +- 6.2 (masks 5.8, recipe 4.8, first-file frame 3.5, Stage 1 2.0), left 4 +- 8.
    Background at the trace -0.013 % of the red flux; no background moves the red band -7.9 +- 7.2; box minus
    optimal +1.3 +- 4.6; per-column normalisation under 0.6; a flat +1000 ppm injection returns -0.8 +- 0.7 red
    minus blue, so an additive term of ours is under about 4 ppm. The published light curves are not in the record.
  - Verdict: WORKED for the red excess of this visit: no error on the published side beyond
    `errors_found.md` item 17, none found on ours; it is the sum of stated choices. For `nfiles` as a
    setting: on the driver's own Stage 1 the first-file frame moves depths by under 5 ppm in every bin
    tested (G395M and both G395H detectors, two visits), so no spectrum needs a rerun for it. It is
    still the less stable choice (32 ppm in the SO2 and CO2 band on the archive's Stage 1, cause not
    known), and the paper on WASP-166b and 66 of 73 public control files use all files. Decided: the driver
    switches to all files at the next change to Stages 1-3. The full rerun missed it on NIRSpec, which still uses the
    first file; NIRCam and MIRI use all files.
- **Slopes of ours minus published with the scaled error, six visits, earlier limb darkening** [M, from each visit's
  `compare.json` at `fb124ad` inputs; the pass bar's own slope error takes the two reductions as independent and is 2
  to 7 times larger]: WASP-15b +3 +- 19 and -53 +- 16 ppm/um (NRS2: 3.4 sigma; the published NRS2 spectrum has a false
  slope, `errors_found.md` item 1), HAT-P-30b +6 +- 11 and -9 +- 8, WASP-39b -16 +- 31 and -20 +- 16, HAT-P-26b
  -47 +- 30 and -9 +- 27, HAT-P-12b -8 +- 16, WASP-166b +22 +- 4 (5.7 sigma, split above).
- **Limb-darkening drift: a uniform rule tested on WASP-80b and WASP-107b** [M, `records/reduction_checks/ld_drift_rule/`;
  rules, predictions and limits in `log.txt`, written before the fits]. Each rule adds an offset and a tilt with
  wavelength to u1 (a1) or u2 (a2) per detector, or a covariance from the spread of the stellar grids (b).
  - Free drifts change slopes by -22 to -55 ppm/um on the NIRCam, NRS2 and SOSS order 1 detectors, by at most 8 on MIRI
    and NRS1. WASP-107b F444W and NRS2 give the same u1 tilt over 3.89-4.99 um (+0.022 +- 0.010 and +0.024 +- 0.007
    per um), and the two halves of each visit agree once depth and baseline are shared.
  - Against: on SOSS order 1 the tilt sits in the transit floor, and on WASP-80b F444W it disappears when the spot
    window is 10 min wider.
  - Injection: with other stellar grids as the truth, the fixed rule is biased by 22-145 ppm/um; a1 leaves up to 41,
    over the limit set before the test. Rule b fails its coverage. No rule passes.
  - Size in composition: 0.2-0.45 sigma in C/O and O/H [E, the WASP-15b response].
  - Verdict: the fixed model values are probably slightly off for cool hosts; no uniform rule is good enough to adopt.
    Fixed coefficients stay, and the shift is a systematic error.
- **Limb-darkening rule test: fixed, free, or a prior around the model** [M,
  `records/reduction_checks/baseline_w166/ld_rule_test.py`, `.log`, `.csv`]. A transit of known depth (the
  published orbit and depth) is put into the real residuals of four WASP-166b channels (3.03, 3.74, 4.46 and
  5.04 um; residuals of the rung 5 fit, shifted in time by a random amount, so their correlations stay), 200
  draws a channel, light curves binned by 8. Two truths: the model's coefficients, and the model's plus the
  shift the white light curve prefers (u1 +0.007, u2 +0.040). Five rules, each fitted with the published
  orbit: both coefficients fixed at the model; both free in 0-1 by least squares; both free in 0-1 with the
  posterior median (the published rule); a normal prior of width 0.05 or 0.10 around the model, posterior
  median, no bounds.

  | Fitted minus injected (ppm), 3.03 / 3.74 / 4.46 / 5.04 um | Truth: model | Truth: shifted |
  | --- | --- | --- |
  | Fixed at the model | -0 / -1 / -2 / +2 | +13 / +10 / +14 / +19 |
  | Free, least squares | +1 / +0 / -3 / +3 | -2 / -2 / +0 / +0 |
  | Free in 0-1, posterior median | -3 / -9 / -18 / -28 | -5 / -9 / -12 / -25 |
  | Prior of width 0.05 | +0 / -0 / -3 / +3 | +3 / +3 / +8 / +13 |
  | Prior of width 0.10 | +0 / -0 / -3 / +3 | -0 / +0 / +3 / +9 |

  - Each mean has a formal error of 1.2 to 4.2 ppm (scatter over the draws over the root of 200). It is a
    lower limit: the draws of a channel are time shifts of one residual series and are not independent. For a
    linear fit the shifts average the noise out almost exactly, which is why the fixed rule reads 0.
  - Scatter over the draws, all channels, model truth: 35.3 ppm fixed, 40.0 free by least squares, 39.7 free
    median, 36.7 and 37.8 with the priors.
  - The posterior median with free coefficients reads low under both truths, by 3 ppm at 3 um and 28 ppm at
    5 um. Least squares with the same free coefficients does not, so the shift is the estimator's
    (`errors_found.md` item 17).
  - Fixed coefficients are unbiased when the model is right and have the smallest scatter. If the star
    differs from the model by the white light curve's shift, every depth is 10 to 19 ppm high: a constant of
    about 12 ppm and 7 ppm more at the red end. The prior of width 0.10 removes the constant and keeps the
    same rise to the red (0 to +9 ppm).
  - The 16-84 % intervals of the three sampled rules hold the truth in 81 to 93 % of the draws, where 68 % is
    expected; the mean half-interval is 1.4 to 1.8 times the scatter over the draws. The half-intervals (39 ppm
    at 3.03 um, 95 ppm at 5.04 um) are those of the real fits, so the shifted draws scatter less than
    independent noise would. Not traced further; no conclusion here rests on it.
  - Verdict: worked. The rule stays as it is, both coefficients fixed at the model (decided by the maintainer;
    an outside review preferred the priors, "Outside reviews: reductions"). The wrong-model case costs a
    constant, which each retrieval's group offset takes, and under 10 ppm of tilt over the band against bin
    errors of 40 to 55 ppm. Limits: one star and one mode; the shifted truth applies one white-light shift
    at every wavelength; emcee, not the published nested sampling.
- **HAT-P-30b (G395H, 3838/5) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Claringbold et al. 2026
  (Eureka!, R = 100, 30 bins a detector) [M, `data/inhouse_reductions/HAT-P-30b/compare.json` at `fb124ad`]: offsets
  +15.4 and +15.8 ppm, median 0.096 and 0.102 sigma, no bin beyond 2 sigma, error ratios 1.013 and 1.000, slopes
  +5.9 +- 55.6 and -9.0 +- 53.1 ppm/um, shortest chains 44 and 43 autocorrelation times.
- **WASP-39b (G395H, 1366/3) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Carter et al. 2024 (R = 100,
  29 bins a detector) [M, `data/inhouse_reductions/WASP-39b/compare.json` at `fb124ad`, `orbit.json`]: offsets -37.4 and
  -37.7 ppm, median 0.319 and 0.227 sigma, no bin beyond 2 sigma, error ratios 0.983 and 0.992, slopes
  -16.3 +- 65.8 and -20.1 +- 62.0 ppm/um, shortest chains 35 and 37 autocorrelation times. The tilt event
  listed from Alderson et al. 2023 is fitted as a step of -0.288 % (NRS1) and -0.256 % (NRS2); it shows at
  11.6 and 3.5 sigma in the trace screen, and no unlisted event passes 3.6 sigma. The static-flag rule masks
  42 of 1440 columns on NRS1 and 54 of 2035 on NRS2.
- **HAT-P-26b (G395H, 1312/3) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Gressier et al. 2025
  (transitspectroscopy, R about 400; 112 and 115 bins) [M, `data/inhouse_reductions/HAT-P-26b/compare.json` at
  `fb124ad`, `orbit.json`]: offsets -13.2 and +25.2 ppm, median 0.332 and 0.360 sigma, no bin beyond 2 sigma, error
  ratios 0.873 and 0.896, slopes -47.0 +- 54.0 and -9.3 +- 51.8 ppm/um, shortest chains 40 and 43 autocorrelation
  times. No tilt event is listed for the visit and none is fitted; the largest unlisted step in the trace
  screen is 3.5 (NRS1) and 3.6 sigma (NRS2). One published bin a detector, next to the detector gap, is not compared.
- **TOI-1130b (G395H, 3385/2) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Barat et al. 2026 with the
  published errors times the paper's own inflation, sqrt(1.9) (28 and 39 bins) [M,
  `data/inhouse_reductions/TOI-1130b/compare.json` at `fb124ad`, `orbit.json`]: offsets +11.4 and +8.3 ppm, median
  0.399 and 0.471 sigma (limit 0.5), no bin beyond 2 sigma, error ratios 1.033 and 1.099, slopes -16.5 +- 33.9 and
  +46.5 +- 32.8 ppm/um, shortest chains 44 and 43 autocorrelation times. Against the tabulated errors it fails
  as before (error ratios 1.40 and 1.49). No tilt event is listed and none is fitted; the largest unlisted step
  in the white-light residual screen is 5.3 (NRS1) and 4.1 sigma (NRS2), under the limit of 10 and above the
  3.5 to 3.6 of the other visits. The download from the archive stalled twice and finished on the third attempt.
- **WASP-96b (G395H, 4082/1) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against the paper's own Eureka!
  reduction (arXiv:2604.05049, R = 300, read from its figure; 75 and 90 bins) [M,
  `data/inhouse_reductions/WASP-96b/compare.json` at `fb124ad`, `orbit.json`]: offsets +72.5 and +123.0 ppm, median
  0.091 and 0.111 sigma, no bin beyond 2 sigma, error ratios 1.013 and 0.978, slopes +25 +- 147 and -24 +- 126 ppm/um,
  shortest chains 42 and 42 autocorrelation times. Against the paper's exoTEDRF table it fails as before
  (offsets +47.9 and +124.0 ppm, median 0.333 and 0.518 sigma, error ratios 1.48 and 1.59). The offsets, 72
  ppm against 48 ppm in NRS1 by reference and about 123 ppm in NRS2 against both, are traced in "WASP-96b G395H offsets". No tilt
  event is listed and none is fitted; the largest unlisted step is 3.4 and 3.6 sigma in the white-light
  residuals (limit 10) and 2.6 and 5.0 sigma in the trace screen (limit 8).
- **WASP-94Ab (G395H, 3154/1) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Ahrer et al. 2025
  (BOWIE-ALIGN), Eureka! R = 100, 30 bins a detector [M, `data/inhouse_reductions/WASP-94Ab/compare.json` at `fb124ad`,
  `orbit.json`]: offsets +5.9 and -3.2 ppm, median 0.264 and 0.192 sigma, 1 of 30 and 0 of 30 bins beyond 2
  sigma, error ratios 1.035 and 1.013, slopes +9 +- 32 and +10 +- 32 ppm/um, shortest chains 42 and 42
  autocorrelation times. Largest unlisted step 3.2 and 4.9 sigma in the white-light residuals (limit 10) and
  5.3 and 4.2 sigma in the trace screen (limit 8). The planet is not in the sample; the visit is a
  known-answer check of the driver against a published Eureka! reduction.
- **NGTS-2b (G395H, 3838/3) from raw data at Stage 3 revision 4, earlier limb darkening: pass**
  against Fairman et al. 2026
  (BOWIE-ALIGN), Tiberius R = 100, 30 bins a detector [M, `data/inhouse_reductions/NGTS-2b/compare.json` at `fb124ad`,
  `orbit.json`]: offsets -2.5 and -14.7 ppm, median 0.185 and 0.267 sigma, no bin beyond 2 sigma, error
  ratios 0.968 and 0.923, slopes -11 +- 46 and +0 +- 45 ppm/um, shortest chains 45 and 41 autocorrelation
  times. Largest unlisted step 4.8 and 3.3 sigma in the residuals and 3.8 and 3.3 sigma in the trace screen.
- **Refit with the MPS-ATLAS limb darkening, judged by the four-check bar: seven visits pass, two fail the
  slope check, one stops at its chain floor** [M, each visit's `compare.json` and `orbit.json`;
  `records/reduction_checks/ld_grids/refit_change/`: `ld_change.py`, `ld_change.log`, `refit_gate.py`,
  `gate_summary.log`, `logs/`]. Stages 4-5 of the ten G395 visits were run again on the kept Stage 3 output
  (revision 4) with the host's interpolated MPS-ATLAS set 1 model, both coefficients fixed. The entries above
  titled "earlier limb darkening", "WASP-166b offset ladder", "WASP-166b red excess", "Limb darkening, second
  coefficient free or fixed (WASP-15b)" and the WASP-15b offset split in `errors_found.md` item 1 were measured
  on the earlier products (Stagger at the nearest node, three-check bar; files at commit `fb124ad`).

  | Visit | Detector | Bins | Offset (ppm) | Median (sigma) | Error ratio | Slope (ppm/um) | In scaled errors | Verdict |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | WASP-15b | NRS1 | 30 | -86.3 | 0.292 | 0.936 | +7.2 +- 18.6 | 0.4 | pass |
  | WASP-15b | NRS2 | 30 | -71.7 | 0.281 | 0.954 | -38.7 +- 15.6 | 2.5 | pass |
  | HAT-P-12b | NRS1 | 114 | +16.4 | 0.427 | 0.852 | -9.5 +- 16.5 | 0.6 | pass |
  | WASP-166b | NRS1 | 128 | +28.7 | 0.258 | 0.935 | +22.3 +- 3.9 | 5.8 | fails the slope check |
  | HAT-P-30b | NRS1 | 30 | +48.9 | 0.106 | 1.010 | +13.8 +- 12.0 | 1.2 | pass |
  | HAT-P-30b | NRS2 | 30 | +56.9 | 0.120 | 0.990 | -37.2 +- 8.4 | 4.4 | fails the slope check |
  | WASP-39b | NRS1 | 29 | -72.2 | 0.287 | 0.970 | -7.4 +- 30.7 | 0.2 | pass |
  | WASP-39b | NRS2 | 29 | -69.2 | 0.232 | 1.001 | -6.2 +- 16.5 | 0.4 | pass |
  | HAT-P-26b | NRS1 | 112 | -15.6 | 0.357 | 0.877 | -44.1 +- 30.0 | 1.5 | pass |
  | HAT-P-26b | NRS2 | 115 | +23.3 | 0.339 | 0.898 | -10.8 +- 27.2 | 0.4 | pass |
  | TOI-1130b | NRS1 | 28 | +5.4 | 0.407 | 1.038 | -12.5 +- 17.0 | 0.7 | pass |
  | TOI-1130b | NRS2 | 39 | +8.2 | 0.487 | 1.098 | +48.5 +- 20.8 | 2.3 | pass |
  | WASP-96b | NRS1 | 75 | +63.5 | 0.100 | 1.019 | +39.1 +- 27.2 | 1.4 | pass |
  | WASP-96b | NRS2 | 90 | +119.9 | 0.115 | 0.979 | -33.8 +- 27.0 | 1.3 | pass |
  | NGTS-2b | NRS1 | 30 | -39.1 | 0.174 | 0.962 | -11.6 +- 11.2 | 1.0 | pass |
  | NGTS-2b | NRS2 | 30 | -48.8 | 0.285 | 0.916 | +8.9 +- 18.7 | 0.5 | pass |

  No bin of any visit lies beyond 2 sigma. The shortest channel chain of every detector is 37 to 45
  autocorrelation times. References and bins are those of the earlier entries.

  - **What the model change did to each science spectrum** (new minus earlier; mean in ppm, slope in ppm/um;
    NRS1 then NRS2): WASP-15b -27.0, +4.9 and -14.8, +12.3; HAT-P-12b +18.7, +3.4; WASP-166b -6.9, +1.2;
    HAT-P-30b +33.2, +9.0 and +37.2, -26.3; WASP-39b -36.9, +7.0 and -32.0, +9.2; HAT-P-26b -2.6, -0.8 and
    -1.7, -0.1; TOI-1130b -5.9, +3.0 and -0.3, +0.4; WASP-96b -10.3, +12.4 and -1.7, +0.1; NGTS-2b -36.4, -1.6
    and -32.4, +9.5. The offsets against the published spectra moved by the same amounts.
  - **Every change is the orbit and the coefficients, nothing else** (`refit_gate.py`): per science bin a
    noiseless transit with the earlier orbit and coefficients is fitted with the new ones. On all 16
    detector spectra the predicted mean change agrees with the measured one to 1.7 ppm, the measured-minus-
    predicted rms is 1.2 to 7.2 ppm, and no bin differs by more than 0.14 of its error. HAT-P-30b NRS2:
    predicted slope -28.7 ppm/um, measured -26.3.
  - **The data do not choose between the two models.** The white-light error multiplier changed by at most
    0.023 on the 16 detectors (its own error is 0.013 to 0.10). The median channel multiplier changed by
    under 0.002 on the seven visits where it was read.
  - **WASP-166b fails the slope check** (+23.1 +- 3.9 ppm/um, 6.0 scaled errors at 6000 steps; +22.3, 5.8, at 3000
    in the table). The slope is assigned in "WASP-166b red excess": 15.6 ppm/um is the limb-darkening rule and the
    published estimator, 6.8 ppm/um three small stated choices. Decided: used, the difference being assigned.
  - **HAT-P-30b NRS2 fails the slope check** (-35.8 +- 8.7 ppm/um, 4.1 scaled errors at 6000 steps; -37.2 in the
    table at 3000; -9.0 +- 8, 1.1, with the earlier model). The change is the stellar model: the published Eureka!
    reduction uses Stagger (`exotic_ld_grid 3D` in its Stage 4 control files) [M]. On the science bins the gate
    predicts -28.7 ppm/um and -26.3 is measured; against the published spectrum the slope moved by -28.2. Decided:
    used, the difference being assigned to the stellar model.
  - **WASP-94Ab did not finish**: its NRS2 white-light chain is 15 autocorrelation times long, under the
    floor of 20 (it was 20.9 with the earlier model; the white-light chains of the other nine visits are
    27.5 to 34.2). The fit refused it and
    the earlier products were moved aside and later deleted with the planet's other Stage folders. The planet
    is not in the sample. The
    chain length was `nsteps` 3000 then, one value for every visit; it is now 6000, longer
    (9000-26000) on the visits where a chain missed the floor.
  - The `.done` markers of WASP-166b and HAT-P-30b stay, so the queue does not fit them again; their
    `compare.json` holds `pass_all` false, and the spec builder accepts both through their rows in
    `data/inhouse_reductions/accepted_comparisons.csv`.
- **Injection into the raw ramps: the tool, its Stage 1 proof and the first full run** [M,
  `records/reduction_checks/raw_injection/`: `inject_uncal.py`, `cut_uncal.py`, `make_tables.py`, `proof.py`,
  `compare_injection.py`, the launchers, `logs/`, `results/`; the new modes in the entries below]. A
  wavelength-dependent change of transit depth is multiplied into the trace rows of the raw ramps (after undoing the
  superbias, the background and the non-linearity, then putting them back), and the visit is reduced again from raw data
  in a copy of the driver.
  - Stage 1 proof (WASP-166b, the rates of a cut-out): recovered over intended 1.000167 +- 0.000046 for a 1 %
    change over 1253 columns, 1.0012 +- 0.0015 at 200 ppm, 0.9994 +- 0.0012 on a shifted ingress; pixels off
    the trace and the data-quality flags do not change (`logs/proof.log`, `logs/ingress.log`).
  - First full run (WASP-166b, G395M, Stages 1-5 on the science grid, 58 bins, the orbit refitted; made
    with the earlier limb darkening, and not repeated after the refit):
    - the unchanged visit, downloaded again, returns the production spectrum and orbit exactly (0.00 ppm in
      every bin, the emcee fits included);
    - a flat +200 ppm returns +200.5 +- 0.2 ppm (scatter of the bins 1.5 ppm, largest 4.1 ppm), slope
      -0.5 +- 0.3 ppm/um; the white-light depth rises by 201.0 ppm (2906.5 to 3107.5) and the fitted orbit
      moves from a/R* 11.429 and 88.184 deg to 11.405 and 88.154 deg (`results/w166_flat200_vs_orig.csv`).
  - What it tests: the response of the recovered depth to a change of the true depth (background dilution,
    non-linearity, flux-dependent extraction losses, clipping, detrending that eats a transit). What it cannot
    see: any bias common to both runs, which cancels. A 1 % dilution would lose only 2 ppm of 200.
  - Second set (WASP-166b after the limb-darkening refit, driver at `fb124ad`, three runs from one new
    download; `results/w166_flat1000_*`, `results/w166_structured_*`). Limits: 10 ppm in the offset and in
    each feature, 5 ppm/um in the slope.
    - The unchanged visit again returns the production spectrum and orbit exactly (the spectrum files are
      identical).
    - A flat +1000 ppm returns +1001.0 ppm: offset +1.0 +- 0.2 ppm, slope -0.5 +- 0.3 ppm/um, scatter of the
      bins 1.7 ppm, largest 5.4 ppm. The white-light depth rises by 1002.2 ppm.
    - The sloped table (9.7 to 225.3 ppm, a slope of 50 ppm/um with features of 75 ppm at 4.05 um and 150 ppm
      at 4.30 um): offset +0.3 +- 0.2 ppm, slope -0.1 +- 0.3 ppm/um, feature amplitudes 1.010 +- 0.015 and
      0.992 +- 0.006 of the injected ones.
    - Channel fits repeated with the orbit of the unchanged run: flat +1000 ppm gives offset -0.8 +- 0.2 ppm
      and slope -0.4 +- 0.3 ppm/um; the sloped table gives offset -0.1 +- 0.2 ppm, slope +0.3 +- 0.3 ppm/um
      and amplitudes 1.000 +- 0.015 and 0.995 +- 0.006. So the refitted orbit moves a recovered depth by under
      2 ppm.
  - WASP-15b (G395H, both detectors, 30 bins each; driver at `fb124ad`, three runs from one new download of 41
    to 49 minutes each; `results/w15_*`):
    - The unchanged visit returns the production spectra of both detectors and the orbit exactly.
    - A flat +200 ppm, the orbit refitted: NRS1 offset +0.4 +- 0.3 ppm and slope -0.1 +- 1.1 ppm/um (scatter
      of the bins 1.6 ppm, largest 3.6 ppm); NRS2 offset -0.5 +- 0.5 ppm and slope -0.4 +- 1.3 ppm/um (2.7 ppm,
      largest 5.7 ppm).
    - The sloped table, the orbit refitted: NRS1 (3.9 to 50.1 ppm, no feature on it) offset +0.2 +- 0.3 ppm and
      slope -0.7 +- 1.1 ppm/um; NRS2 (57.1 to 225.4 ppm) offset -0.2 +- 0.6 ppm, slope -2.5 +- 1.5 ppm/um,
      feature amplitudes 0.953 +- 0.034 (71.5 of 75.0 ppm) and 0.992 +- 0.012 (148.9 of 150.0 ppm).
    - With the orbit of the unchanged run: flat +200 ppm gives -0.4 +- 0.3 ppm and -0.8 +- 1.1 ppm/um (NRS1),
      -1.3 +- 0.3 ppm and +0.4 +- 0.9 ppm/um (NRS2); the sloped table gives 0.0 +- 0.3 ppm and
      -0.5 +- 0.9 ppm/um (NRS1), -0.6 +- 0.5 ppm and -0.2 +- 1.2 ppm/um with amplitudes 0.986 +- 0.028 and
      0.999 +- 0.010 (NRS2).
  - Verdict: WORKED on both visits (G395M and G395H): every injected change returns within 2 ppm in the offset,
    4 ppm in a feature and 2.5 ppm/um in the slope, against limits of 10 ppm and 5 ppm/um. The largest slope,
    -2.5 +- 1.5 ppm/um on WASP-15b NRS2, is 1.7 of its own error and goes to -0.2 with the unchanged orbit.
- **Injection into the raw ramps: the tool extended to NIRCam grism, MIRI LRS and NIRISS SOSS** [M,
  `records/reduction_checks/raw_injection/`: `inject_uncal.py`, `make_tables.py`, `stage1_check.py`,
  `run_stage1_check.sh`, `soss_trace_rows.py`, `run_inj.sh`, `compare_injection.py`, `white_change.py`,
  `structure_response.py` and its `structure_response.log`, `g395_equivalence/`, `<mode>/stage1_check/`].
  `inject_uncal.py` reads the mode from the uncal EXP_TYPE and
  refuses any other.
  - Per mode: the injected half-width and the smallest distance of a reference row from a trace centre (rows),
    set past the driver's extraction aperture and short of its background: NIRSpec 6 and 9, NIRCam grism 12
    and 15 (aperture 9, background beyond 14), MIRI LRS 8 and 12 (aperture 5, background beyond 11), SOSS 20
    and 23 (exoTEDRF box 35 rows wide).
  - MIRI: dispersion runs along the rows, so the cube is transposed for the injection. MIRI has no superbias:
    the linearity polynomial takes the raw DN after the reset, and the charge is measured from the first
    group. Eureka!'s SpecData `x` of MIRI LRS is the 0-based subarray row, checked against the CRDS
    specwcs.
  - NIRCam SUBGRISM64 has NFRAMES 2 and a ZEROFRAME, so the zero frame is injected as a read of its own. Its
    superbias holds NaN pixels, which are set to 0 as the jwst superbias step does.
  - SOSS: both orders are injected, each with its own wavelengths, orbit and limb darkening. The trace rows come
    from the production exoTEDRF first-pass centroids. A pixel goes to the nearer trace. The order-3 trace is
    kept out of the reference rows and is not injected.
  - Reference pixels (the four rows and columns at each detector edge) are never injected.
  - Stage 1 check of each new mode (1 % flat change on 120 in-transit integrations of one cut segment, placeholder
    inputs, rates against intent; `<mode>/stage1_check/check.log`):
    - MIRI (WASP-80b): recovered over intended 0.998756, scatter 0.0102 over 253 entries;
    - NIRCam F322W2 (HD 209458 b): 0.998164, scatter 0.0024 over 1694 entries;
    - SOSS (WASP-39b, jwst Stage 1 steps in the exoTEDRF environment): 0.999871 for order 1 (2040 entries)
      and 0.999653 for order 2 (1810 entries).
    - In every mode, no rate off the injected pixels changes, and the only data-quality changes are 5 NIRCam
      flags on the trace.
  - The generalized tool reproduces the G395 tool exactly: one cut HAT-P-1b G395H nrs1 segment (60
    integrations, a 1 % flat change) injected by both gives identical SCI cubes (18877823 values changed, none
    different; `g395_equivalence/run.log`).
  - NIRCam's 0.18 % Stage 1 shortfall is a mismatch of definitions in the check, not a loss in jwst Stage 1 [M,
    `F322W2/stage1_shortfall/` (`analyze_inj_mask.log`, `analyze_ideal_mask.log`, `real_probe.log`,
    `decompose.log`, `s3_probe.log`, `frame_avg_all.log`, the scripts); one segment through the driver's Stage 1
    step by step]. The tool scales the charge above the per-group off-trace median, which rises at about the mean
    off-trace rate (14.36 DN/s); the check divides by the rate above the median of the off-trace rates (13.07
    DN/s, the rates are skewed). That 1.29 DN/s per pixel is the whole 0.18 %. A change made by an exact multiply
    after linearity, with no background level, comes back at 1.0000019, so nothing after linearity loses signal;
    the step-by-step ratio is 0.9979 already at linearity and 0.998164 after ramp fitting. A box extraction of
    the same rates with a fitted background gives 1.0002. Averaging two non-linear reads before linearizing
    (NFRAMES 2) is about 0.6 ppm on HD 209458b [E]. The linearity polynomial itself cannot be tested this way.
- **Injection into the raw ramps: NIRCam F322W2 (HD 209458 b)** [M, `records/reduction_checks/raw_injection/F322W2/`:
  `run.log`, `tables/`, `injected_columns/`, `compare_nrcalong.csv`, `compare_nrcalong.log`, `white_nrcalong.log`;
  driver `44f147b`].
  - The run: 13 segments, injected with the structured table (200 ppm at 2.45 um, rising 50 ppm/um, features
    of 75 ppm at 2.85 um and 150 ppm at 3.45 um). The visit is reduced again through Stages 1-5 on the science
    grid (47 bins), with the orbit refitted. The comparison is against the production reduction of the same
    visit by the same driver revision.
  - The Stage 3 masked columns are the production ones (138).
  - Recovered minus expected: mean -0.43 +- 0.08 ppm, scatter of the bins 0.5 ppm, largest 1.6 ppm. Recovered
    over expected 0.9983, against bin errors of 19 to 28 ppm. In units of the bin error: mean -0.020,
    scatter 0.024, largest 0.070, chi-square 0.045 for 47 bins, no bin beyond 3.
  - Fit: offset -0.45 +- 0.09 ppm, slope +0.04 +- 0.20 ppm/um, feature amplitudes 1.008 +- 0.006 (75.6 of 75
    ppm) and 0.999 +- 0.002 (149.9 of 150 ppm).
  - White light: +260.1 ppm against +260.7 expected (0.9975). The orbit moves by +0.0012 in a/R* and +0.002 deg.
  - Both runs share their photons, so z scatters far below 1 by design.
  - Verdict: WORKED. The recovered spectrum is unbiased within its errors (largest |z| 0.07). Its 0.9983 scale is
    not the Stage 1 check's 0.18 % (previous entry: a definition mismatch, with extraction at 1.0002); its -0.45
    ppm offset with no slope is not traced. The orbit refit (a/R* +0.0012) is the untested candidate.
- **Injection into the raw ramps: MIRI LRS (WASP-80b)** [M, `records/reduction_checks/raw_injection/MIRI_LRS/`:
  the same files, `compare_mirimage.*`, `white_mirimage.log`; driver `44f147b`].
  - The run: 7 segments, 145 rows injected (5-10 um), structured table (200 ppm at 5 um, 50 ppm/um, features of
    75 ppm at 6.5 um and 150 ppm at 8.5 um). Stages 1-5 on the science grid (20 bins), the orbit refitted.
  - The Stage 3 masked rows are the production ones.
  - Recovered minus expected: mean -0.23 +- 0.91 ppm, scatter 4.1 ppm, largest 9.9 ppm. Recovered over
    expected 0.9994, against bin errors of 43 to 108 ppm. In units of the bin error: mean -0.004, scatter
    0.047, largest 0.094, chi-square 0.042 for 20 bins, no bin beyond 3.
  - Fit: offset -0.71 +- 1.47 ppm, slope +0.32 +- 0.81 ppm/um, feature amplitudes 1.022 +- 0.054 (76.7 of 75
    ppm) and 1.007 +- 0.023 (151.1 of 150 ppm).
  - White light: +338.6 ppm against +339.1 expected (0.9986). a/R* moves by +0.0003, the inclination by
    +0.0006 deg, and t0 does not move.
  - Four channels (15-18) have chains under 20 autocorrelation times, in both runs (production 15.3 to 19.8,
    injected 15.7 to 17.5). They are read for this test only, because the chain floor gates the depth and
    orbit.
  - Verdict: WORKED. The spectrum is unbiased within its errors (largest |z| 0.09).
- **Injection into the raw ramps: NIRISS SOSS (WASP-39b)** [M, `records/reduction_checks/raw_injection/SOSS/`:
  the same files per order, `targets_inj_cf32f25.toml`; driver `cf32f25`, the revision of the production
  Stage 4-5 refit (published column masks, per-bin limb-darkening bands)].
  - The run: 4 segments, both orders injected: order 1 at 2004 columns, order 2 at 1656, rows from the exoTEDRF
    first-pass centroids. The structured table is 200 ppm at 0.63 um, rising 50 ppm/um, with features of 150
    ppm at 0.74 um (order 2), 75 ppm at 1.40 um and 150 ppm at 2.00 um (order 1). Stages 1-3 ran through
    soss_stage123.py (exoTEDRF, two passes), then Stages 4-5 on the science grid (119 + 29 bins), with the
    orbit refitted. The bins and Stage 3 records are the production ones.
  - The expected change leaves out the columns of the visit's published mask (`masked_wavelengths_um`), which
    the driver adds to the Stage 4 column mask.
  - Order 1: recovered minus expected -1.03 +- 0.32 ppm, scatter 3.5 ppm, largest 14.4 ppm. Recovered over
    expected 0.9960, against bin errors of 41 to 335 ppm. In units of the bin error: mean -0.010, scatter
    0.035, largest 0.110, chi-square 0.154 for 119 bins, no bin beyond 3. Fit: offset -0.83 +- 0.32 ppm, slope
    -1.52 +- 0.56 ppm/um, feature amplitudes 0.970 +- 0.035 (72.7 of 75 ppm) and 0.975 +- 0.013 (146.2 of 150
    ppm). White light: +242.2 of +242.5 ppm (0.9990).
  - Order 2: +1.04 +- 0.60 ppm, scatter 3.2 ppm, largest 8.2 ppm. Recovered over expected 1.0045, against bin
    errors of 67 to 130 ppm. In units of the bin error: mean +0.012, scatter 0.038, largest 0.104, chi-square
    0.045 for 29 bins, no bin beyond 3. Fit: offset +2.20 +- 0.55 ppm, slope -0.89 +- 7.87 ppm/um, feature
    amplitude 0.956 +- 0.010 (143.4 of 150 ppm). White light: +234.3 of +233.3 ppm (1.0041).
  - The orbit moves by under 0.0014 in a/R* and 0.0014 deg in each order.
  - Stage 1 response (previous entry): 0.99987 (order 1), 0.99965 (order 2).
  - Verdict: WORKED, within the errors: both orders are unbiased (largest |z| 0.11).
  - Open: the reduction pulls spectral structure toward the white-light level.
    - Recovered minus expected, fitted against the expected departure from the white-light change, has slope
      -0.028 +- 0.008 in order 1 and -0.044 +- 0.010 in order 2. F322W2 gives -0.0001 +- 0.0016 and MIRI
      +0.006 +- 0.009.
    - The same factor shows in the order-1 slope (-3 % of 50 ppm/um) and in all three features. The white
      light is recovered.
    - It is not order overlap (the traces are 100 rows apart at 0.74 um). It is not jwst Stage 1 (the Stage 1
      check). It is not Stages 4-5 (same models as NIRCam, no drift correction, the same MAD-flagged columns).
      So it lies in exoTEDRF's steps; the 'scale-achromatic' 1/f correction, which models each integration as
      the median frame times one white-light curve, is the first candidate.
    - On the production WASP-39b spectrum it amounts to up to 23.5 ppm (0.27 of a bin error) in order 1 and
      17.0 ppm (0.22) in order 2.
  - Traced [M, `records/reduction_checks/soss_compression/` (`results.log`, scripts, `real_size/`); WASP-39b
    seg002, production template]. The cause is exoTEDRF's 'scale-achromatic' 1/f step: it scales the median
    frame by one white light curve for every column (`stage1.py:1791-1838`) and takes the 1/f level from the rows
    outside the 40-row trace cores, whose PSF wings dim with the column's own depth, so wing x (white depth -
    column depth) enters the 1/f estimate. With both 1/f steps skipped the pull is gone (0.997 +- 0.006 and
    0.988 +- 0.009 of the structure kept).
    - Most of the measured 2.8 and 4.4 % is the injection test's: `inject_uncal.py` scales only the trace core,
      the rows the step masks, so the wings keep the out-of-transit level.
    - With every pixel scaled, wings included: -0.33 +- 0.11 % (order 1) and -1.7 +- 0.1 % (order 2) for
      'scale-achromatic'; 'scale-achromatic-window' -2.7 and -3.9 %; 'solve' and 'scale-chromatic' none.
    - On the real WASP-39b departures: at most 7.1 ppm (0.055 of a bin error), rms 1.9 ppm in order 1; at most
      5.7 ppm (0.075), rms 2.9 ppm in order 2.
    - Not traced: a further pull of about 2 % at 2.65-2.8 um seen only in the full chain of the injection.
    - The field names it: Radica et al. 2023 sec. 2.2.1 call chromatic brightness changes higher-order effects
      that can be ignored in most cases.
    - Verdict: 'scale-achromatic' is kept (the published baseline, Heinke et al. 2026); the pull is a limitation
      of under 0.1 of a bin error on WASP-39b.
- **Seed repeat of the fits: WASP-15b (G395H) and WASP-166b (G395M)** [M,
  `records/reduction_checks/seed_repeat/`: `run_seed.sh`, `seed_scatter.py`, `results/`; driver `fb124ad`].
  The white-light fit and the channel fits on the science grid are run again from the production Stage 4
  light curves, with 1000 and then 2000 added to the white-light seed and to every Stage 5 chunk seed. The
  first fit is the production spectrum (byte-identical files).
  - WASP-15b: the depths move by 1.8 and 1.3 ppm rms on NRS1 and by 2.5 and 2.7 ppm on NRS2, which is 0.03 to
    0.04 of a bin error. The largest change in a bin is 5.6 ppm, and at most 0.10 of that bin's error. The mean
    depth moves by under 0.8 ppm. The bin errors change by under 5 %.
  - WASP-166b: 1.1 and 1.3 ppm rms, 0.03 to 0.04 of a bin error; the largest change in a bin is 5.0 ppm,
    0.10 of its error. The mean depth moves by under 0.4 ppm, and the bin errors change by under 5 %.
  - Orbits: the inclination moves by at most 0.009 deg, against errors of 0.07 deg (WASP-15b) and 0.13 deg
    (WASP-166b); a/R* by at most 0.004 (WASP-15b) and 0.008 (WASP-166b); Rp/R* by at most 3e-6.
  - A repeat with the same seeds moves the depths by the same amount (at most 0.08 of a bin error, "WASP-15b
    through the driver again"), once any input differs in its last digits. Equal inputs with equal seeds repeat bit for bit.
    So the test measures the fits' own scatter.
  - Verdict: WORKED for both gratings. The scatter of the fits is 0.03 to 0.04 of a bin error per bin and under
    1 ppm in the mean. No such test is recorded for the other modes.
- **Limb-darkening grid: Stagger at the nearest node against MPS-ATLAS, 15 hosts and 36 visit-modes** [M,
  `records/reduction_checks/ld_grids/`: `coverage.py`, `coeffs.py`, `bias.py`, `survey_setup.py` with their tables and
  logs; an independent recomputation of 5 visit-modes in `review/` agrees to 0.1 ppm].
  - The measure: a noise-free light curve made with reference coefficients is fitted with the candidate's
    coefficients fixed, and the depth bias is read per bin. It is the difference between two coefficient sets,
    not an error against the star. It does not depend on the cadence (10, 30, 120 s agree to 0.2 ppm).
  - Eureka! 1.4 with ExoTiC-LD 3.2.1 always takes the nearest grid node: it passes no `interpolate_type`
    (`generate_LD.py:102-103`, `ld_computation.py:77`) [M, code read]. That is the package's default, not an error.
    Interpolation would not have saved Stagger: none of its cuboids brackets 14 of the 15 hosts, and nine hosts sit
    0.01 to 0.26 dex above its highest [M/H] [`coverage.log`].
  - ExoTiC-LD raises only when a bin has no overlap with the throughput; a bin that overlaps in part is cut to the
    overlap with no warning (`ld_computation.py:618-627`) [M, code read].
  - Coverage: the nearest Stagger node is 357 K hotter than WASP-80 (4500 K for 4143 K) and 140 K hotter than
    TOI-1130, and Stagger has no node above [M/H] 0. MPS-ATLAS sets 1 and 2 have a node within 50 K, 0.05 dex in
    log g and 0.02 dex in [M/H] of every host [`coverage.csv`].
  - Stagger against MPS-ATLAS set 1 interpolated to the star, as mean / tilt / largest bin in ppm
    [`bias.csv`]: WASP-80b F322W2 +36 / -102 / +114 (2.4 bin errors); WASP-80b F444W -75 / -33 / -133 (2.4);
    HAT-P-12b SOSS order 2 -66 / +46 / -166 (1.8); HAT-P-12b SOSS order 1 -43 / +23 / -90 (1.3). The median
    absolute mean is 14 ppm.
  - G395 visits, set 1 at its nearest node minus Stagger, mean depth: HAT-P-30b +48, NGTS-2b -28, WASP-39b -16,
    WASP-94Ab -15, WASP-15b -14, HAT-P-1b +13, HAT-P-12b +9, WASP-96b -6, WASP-166b -4, HAT-P-26b and
    TOI-1130b 0 ppm. The pass bar's offset absorbs the mean. The shape left inside a detector is at most 16 ppm
    for G395H and 37.6 ppm (0.37 of the combined error) for HAT-P-12b G395M; no visit moves toward failing
    [`review/s6_shapes.log`].
  - Nearest node against interpolation inside set 1: median absolute mean 1.2 ppm. The exceptions are WASP-80b
    (F322W2 +27 mean, +40 largest bin, 0.85 bin errors; F444W +25 mean) and HAT-P-12b SOSS order 2 (-24 mean,
    -32 largest bin, 0.34). WASP-80 sits 7 K, 0.013 dex and 0.005 dex from the points where the nearest node
    flips, and its 8 surrounding nodes span -35 to +27 ppm in the F322W2 mean [`review/s1_kurucz.log`].
  - The MPS-ATLAS and Kurucz files have no wavelength row between 10.02 and 20 um. ExoTiC-LD then returns the
    10.02 um coefficients for every bin past 10 um, with no warning. Size, measured inside Stagger by freezing
    its 9.75-10.0 um coefficients: -2 ppm at 10.1 um growing to -15 ppm (WASP-39b), -48 ppm (HAT-P-12b) and
    -71 ppm (WASP-80b) at 11.9 um [`review/s5_hole_jitter.log`]. The 5-10 um range of a fit is not touched.
  - Terms this measure does not see [`review/s2_spot.log`, `review/s8_misc.log`]: the fixed quadratic law
    against the same model's own profile, 6-34 ppm of either sign; `minmu` 0.1 against 0.2, +18 to +32 ppm in
    the mean; the model itself: two 1D grids evaluated at WASP-80 differ by 138 ppm in the F322W2 mean (Kurucz
    against MPS-ATLAS set 1).
  - The WASP-80b baseline record's tables are MPS-ATLAS set 2 with an empirical shift. Every fixed grid gives
    depths 36-235 ppm below them (F322W2: Stagger -65 to -221, set 1 -145 to -235) [`reviewer_tilt.log`,
    `baseline_inputs.log`], so no fixed grid reproduces that spectrum.
  - Verdict: MPS-ATLAS set 1 replaces Stagger for every planet, interpolated to the host (both decided). It
    is in the driver ("Limb darkening: model rows per band").
- **Limb darkening: model rows per band** [M, `records/reduction_checks/ld_grids/band_rows/`: `band_rows.py`,
  `stagger_truth.py`, `depth_response.py`, `run.sh`, `hosts.txt`, `logs/`].
  - MPS-ATLAS set 1, as ExoTiC-LD ships it, has 1221 wavelength rows. Each is the mean intensity of one opacity
    interval (Kostogryz et al. 2023, arXiv 2303.02685; Kostogryz et al. 2022, arXiv 2206.06641, Appendix A;
    both read, texts in `records/planet_papers/pdf/kostogryz2*`). Row spacing: 0.002 um from 0.365 to 1.0 um,
    0.005 um to 1.6 um, 0.01 um to 3.2 um, 0.02 um to 6.4 um, 0.04 um to 10.02 um, then no row to 20 um [M,
    the grid's wavelength column].
  - ExoTiC-LD 3.2.1 (`_integrate_I_mu`) keeps the rows strictly inside a band. With two or more it integrates
    linearly between them and leaves out the band outside the first and last row. With fewer it takes the row
    nearest the band's centre.
  - The ten G395 visits: of 564 science bins, 42 hold one row and none holds zero. Of 961 publication bins,
    481 hold one and 143 hold zero (bands below the shipped throughput are not counted). ExoTiC-LD as written
    minus rows resampled linearly: largest |du1| 0.0046 (science) and 0.0061 (publication), largest |du2|
    0.0058.
  - Depth response at a fixed orbit to a shift of (0.004, 0.002) in (u1, u2): -1.5 ppm (WASP-166b), -9.0 ppm
    (WASP-39b), -0.4 ppm (HAT-P-26b), +19.8 ppm (HAT-P-30b, impact parameter 0.86). HAT-P-30b's 3.27-3.30 um
    bin moves by -24.7 ppm (0.5 of its error) between the two integrations.
  - Known-answer test. Truth: one Stagger node per host (rows every 1.6 to 2.2 A). It is averaged over the
    MPS-ATLAS intervals, three integrations are run on the science bins of 18 detector spectra, and the depth
    error is read on each visit's orbit. As rms per detector / largest bin / largest SO2 bin (3.95-4.15 um):
    - A, ExoTiC-LD unchanged: 0.04 to 4.36 / 19.6 (HAT-P-30b NRS1 at 3.29 um, one row, on Pfund delta) /
      3.13 ppm (HAT-P-12b; 1.7 or less elsewhere);
    - B, rows interpolated linearly in wavelength: 0.03 to 1.93 / 7.6 / 6.03 ppm. Worse than A in the SO2
      bins on 8 of the 10 detectors that hold them: it spreads Brackett alpha (4.05 um) into its neighbours;
    - C, each row held over its own interval: 0.02 to 1.87 / 8.0 / 2.06 ppm.
    The large errors of A sit on hydrogen lines of F stars with grazing orbits.
  - The same test on the publication bins, which the pass bar is judged on (A only): 0.05 to 4.36 ppm rms per
    detector. Largest bins: 19.6 ppm (HAT-P-30b, the same bin), 16.3 ppm (WASP-96b NRS2 at 4.66 um, no row
    inside) and 13.2 ppm (WASP-96b NRS1 at 3.28 um, no row); the largest SO2 bin is 12.9 ppm (WASP-96b at
    4.05 um, one row on Brackett alpha). WASP-96b's published bins are at R = 300, with errors of 150 ppm or
    more, so the term is under 0.1 of a bin error there.
  - The driver: `prefetch_ld.py` writes the host's interpolated model and Eureka! reads it as a custom grid.
    The written model equals ExoTiC-LD's public trilinear interpolation (a driver test); its coefficients
    equal the grid study's to 1e-8; all 13 hosts are written and a star off the grid is refused. A band with
    no row within 0.025 um of its centre is refused; the largest distance in the current bins is 0.01 um.
  - Superseded verdict: WORKED; A was kept for G395, as what every reduction with ExoTiC-LD does (B and C had no
    published use), with a known cost of up to 20 ppm in HAT-P-30b's 3.29 um bin. Every band is now integrated
    whole with each row held over its interval, C done exactly ("Limb darkening: model rows per band on the SOSS
    and MIRI LRS bins", the adopted verdict).
- **Limb darkening: model rows per band on the NIRCam bins** [M,
  `records/reduction_checks/ld_grids/band_rows_nircam/`: `stagger_truth_nircam.py` (a copy of the G395 test with
  Eureka!'s F444W throughput extension, the driver's row-distance guard and a per-band table), `make_bins.py`,
  `nodes.py`, `summarize.py`, `run.sh`, `bins/`, `orbits/`, `bands/`, `logs/summary.log`, `report.txt`]. The same
  known-answer test for the 7 NIRCam visits (WASP-39b F322W2; HD 189733b, HD 209458b and WASP-80b in both
  filters), on the science grid (R = 100 over 2.45-3.95 and 3.89-5.045 um) and on each published grid on disk.
  - Science grid, ExoTiC-LD as written (A): rms 0.5 to 3.8 ppm a visit. The largest bin is +13.9 ppm, 0.28 of
    its estimated error (WASP-80b F444W, 3.89-3.93 um); the three hotter hosts stay at 2.8 ppm or less.
  - Published grids: largest +28.3 ppm, 0.35 of the bin's error (WASP-80b F444W, 0.015 um bins, 4.213 um, one
    row); in bin errors the largest is 0.43 (HD 189733b on the 0.019 um bins of Fu et al. 2024, -13.5 ppm at
    4.641 um). These grids are used for the pass bar only.
  - SO2 band (3.95-4.15 um): every error is 0.22 of a bin error or less.
  - No band breaks the driver's guard: the largest distance from a band centre to a model row is 0.010 um
    (limit 0.025).
  - A has the highest rms of the three integrations in 17 of 23 cases, by at most 1.2 ppm on the science bins.
  - Limit: the truth is the nearest Stagger node. It is within 91 K for three hosts and 357 K too hot for
    WASP-80b (Stagger has no dwarf node below 4500 K). Against the 5000 K node WASP-80b's errors are 15 to 29 %
    smaller, so its real errors are likely larger than measured: about 17 ppm on the science bins [E, two
    nodes].
  - Superseded verdict: WORKED; A was kept for NIRCam, as for G395, with a known cost of about 0.3 of a bin error
    in WASP-80b F444W's worst science bin. Every band is now integrated whole ("Limb darkening: model rows per band
    on the SOSS and MIRI LRS bins"); it moves the NIRCam science bins by up to 11.1 ppm (F322W2) and 5.5 ppm
    (F444W), both WASP-80b. This test was not rerun on the repaired integration.
- **Limb darkening: model rows per band on the SOSS and MIRI LRS bins** [M,
  `records/reduction_checks/ld_band_soss_miri/`: `ld_band_test.py`, `ld_band_test.log`, `ld_band_test.csv`]. The
  known-answer test for the 6 SOSS visits (both orders; WASP-166b order 1 only) and the 5 MIRI LRS visits of
  `targets.toml`, on the science grid and the published grid, each cut to the mode's fit band. Two changes from the
  G395 and NIRCam test:
  the coefficients come through Eureka! 1.4 `generate_LD` with `repair_ld_bands` (checked equal to ExoTiC-LD on
  each bin's own band), and the truth integrates the Stagger node at every one of its rows over the exact bin,
  where the earlier tests took ExoTiC-LD's own integration of the node. Bin errors: published on the published
  grids; on the science grid the published noise scaled to the bin width [E].
  - Rows per bin: a SOSS science bin holds 1 to 5 MPS-ATLAS rows (rows 0.002 um apart below 1.0 um), a MIRI
    science bin 6 to 13 (a published bin 3 or more). No bin breaks the 0.025 um guard. The nearest-row fallback
    is not what fails.
  - MIRI LRS: largest science bin 1.4 ppm (WASP-80b, 9.375 um); in bin errors at most 0.020 (HD 209458b,
    7.375 um, fitted on its partial window). Published grids: at most 2.3 ppm, 0.034 of the bin's error.
  - SOSS, science grid, largest bin per host in ppm (bin errors [E]): WASP-107b +49.9 (0.82), HAT-P-12b +43.4
    (0.52), WASP-39b +16.0 (0.22), WASP-96b -15.3 (0.13), WASP-166b +3.0 (0.08), TOI-1130b -0.6 (0.02). All but
    TOI-1130b's sit in the 0.850-0.859 um bin, on the Ca II line at 0.854 um [I]. 49 of 859 bins are over 0.1 of their
    error, 46 of them on the two cool hosts with deep transits (HAT-P-12b, WASP-107b).
  - SOSS, published grids: largest -111.4 ppm (WASP-96b order 2 at 0.658 um, on H alpha [I], one
    row, 0.55 of its error); largest in bin errors 0.61 (WASP-107b order 1 at 0.855 um, +35.1 ppm).
  - Two terms. ExoTiC-LD 3.2.1 integrates a band only between its first and last throughput sample
    (`errors_found.md` item 23); the SOSS files have a sample every 39.7 A (order 1) and 12.6 A (order 2), so an
    85 A bin at 0.85 um keeps about half its width. On the full Stagger node this term alone reaches +42.4 ppm
    (0.70). The rows' term, the one the G395 and NIRCam tests measured, reaches 0.55 of a bin error.
  - Changes tested: the throughput resampled to 1 A leaves the largest science bin at 0.74 of its error (37 bins
    over 0.1); with each row also held over its own interval, 0.39 (30 bins over). No row-count or distance guard
    separates the failing bins (1 to 5 rows, within 0.0023 um of a row) from the rest. On the hosts' own
    MPS-ATLAS models the resampled throughput moves SOSS depths by up to 43.9 ppm (WASP-107b, 0.72 of an
    error) and MIRI depths by 0.7 ppm.
  - Limits: the truth is a Stagger node at [M/H] 0, the 4500 K node for HAT-P-12b, TOI-1130b and WASP-107b (the
    NIRCam test found WASP-80b's errors 15 to 29 % smaller against a hotter node). The G395 and NIRCam numbers
    leave out the throughput term, since their truth carried it too [I]; their science bins span 6 to 20
    throughput samples, against 2 for the bluest SOSS bins.
  - Superseded verdict: MIRI LRS worked, every bin under 0.1 of its error; SOSS failed the 0.1 bar, and
    ExoTiC-LD's own integration was kept with its cost stated (up to 0.82 of a bin error, at Ca II 0.854 um), the
    throughput repair not applied. Replaced by the whole-band integration below.
  - **Whole-band integration, rows held over their intervals** [M,
    `records/reduction_checks/ld_band_soss_miri/step_repair/`: `soss_ld_check.py` with `ld_patch.py` (the
    same-model study, `logs/soss_ld_check.csv`), `soss_miri_step.py`, `g395_step.py`, `g395_tie.py`,
    `driver_path_step.py`, `driver_path_summary.py`, `edges_compare.py`, `guard_check.py`, `step_vs_mid.py`,
    `linear_repair.py` (the first, linear version), `review_brute.py`, `review_stagger_spot.py`, `orbits/`,
    `logs/`]. `ld_repairs.py` `repair_ld_integration`
    replaces ExoTiC-LD's `_integrate_I_mu`. Each MPS-ATLAS row is the mean over one Kurucz interval, so it is held
    constant over that interval; the throughput is linear on its whole file and zero outside it, as in ExoTiC-LD;
    the band is integrated whole, exactly (the trapezoid rule on the union of the band ends, the throughput
    samples and the interval edges).
    - Interval edges: built outward from one edge at 9000 A (between the 8990 and 9010 A rows, where the rows are
      20 A apart and each edge is a midpoint), each row the centre of its interval. They bracket every row from
      0.365 um up and fall on 1.0, 1.455, 1.459, 1.465, 1.6, 3.2 and 6.4 um, where the spacing changes. Midpoints
      between rows miss those edges (by 7.5 A at 1.0 um, 12.5 A at 1.6 um, 25 A at 3.2 um, 50 A at 6.4 um) and
      do not centre the rows there, so the anchored edges are used. A band below 0.37 um or past 10.04 um, or on a
      model that lacks the rows down to 9000 A, is refused [`logs/edges_compare.log`, `logs/guard_check.log`]. On
      the survey's bins the two edge choices differ by at most 0.75 ppm (SOSS), 0.15 ppm (G395) and 0.00 ppm
      (MIRI LRS) [`logs/step_vs_mid.log`].
    - Same-model test: the truth is the host's own MPS-ATLAS model integrated exactly over each bin, its rows
      held over these intervals; depth errors on each visit's window, Rp and a line free; bin errors as above
      [E]. ExoTiC-LD 3.2.1 cuts the model rows as it cuts the throughput (`errors_found.md` item 23): the
      0.850-0.859 um SOSS science bin keeps 37.4 % of its width (the least on a SOSS science bin 19 %, on a
      published bin 13 %). Shipped: up to +86.7 ppm, 1.42 bin errors (WASP-107b order 1, 0.854 um); 43 of 859
      SOSS science bins and 53 of 1051 published bins over 0.1; MIRI LRS at most 0.036 [`logs/soss_ld_check.csv`,
      `logs/soss_miri_step.log`].
    - Against Stagger: the truth is the nearest node at full resolution, integrated exactly over each bin; the
      integrations read that node averaged over the MPS-ATLAS intervals, so what is left is what the coarse rows
      lose. SOSS science bins: worst 17.0 ppm, 0.48 bin errors (WASP-107b order 1, 1.496 um), 35 of 859 over 0.1,
      against 61.2 ppm (1.00) and 63 shipped. MIRI LRS: 0.8 against 1.5 ppm. G395 science bins (ten visits):
      worst 5.5 ppm (HAT-P-12b NRS1, 3.296 um) against 20.0 ppm shipped (HAT-P-30b NRS1, 3.288 um); in the SO2
      band 1.66 ppm (HAT-P-30b NRS2, 4.039 um) against 2.54 shipped (HAT-P-12b NRS1, 4.067 um) and 5.52 for the
      rows read as points joined linearly (the first version); rms per detector 0.02-1.81 against 0.05-4.43 ppm
      [`logs/soss_miri_step.log`, `logs/g395_step.log`; `logs/g395_tie.log` ties this G395 truth to the first
      test's].
    - Limitation, stated and kept: the SOSS remainder of about 17 ppm is the limit of the model's coarse rows
      (0.002 um apart below 1.0 um, 0.005 um to 1.6 um) [I]: the linear version and midpoint edges leave the same
      (16.98 and 17.02 ppm). Averaging Stagger by integral means in place of sample means gives 16.75 ppm in that
      bin [`logs/review_stagger_spot.log`].
    - Moves from shipped, through the driver's Stage 4 path (Eureka! `generate_LD` with both repairs) on every
      visit of `targets.toml`, a symmetric +-0.15 d fit [`logs/driver_path_step.csv`,
      `logs/driver_path_summary.log`]: science bins up to -80.4 ppm (WASP-107b SOSS order 1, 0.854 um) and -61.4
      ppm (HAT-P-12b SOSS order 1, 0.854 um); G395H 17.7 ppm (HAT-P-30b NRS1, 3.29 um); F322W2 11.1 and F444W
      5.5 ppm (both WASP-80b); G395M 3.0; MIRI LRS 2.6; white light 1.25 ppm or less. Published grids: SOSS up to
      57.1 ppm (WASP-96b order 2, 0.658 um), F322W2 31.1 ppm. The first band of two published G395M grids
      (HAT-P-12b and WASP-166b NRS1) lies below the throughput file and is refused, as shipped.
    - Tests: `test_limb_darkening_band_is_integrated_whole` (a known answer across the 1.0 um spacing change; as
      shipped 0.494 against 0.435) and `test_stage4_runs_eureka_with_both_limb_darkening_repairs` (fails with
      either call removed from `run_stage`).
  - Verdict: WORKED, adopted for every mode (one method): `ld_repairs.py` `repair_ld_integration`, every Stage 4.
    Limb darkening stays fixed at MPS-ATLAS set 1. Limitation stated: the coarse rows leave up to 0.48 of a SOSS
    bin error against Stagger. Stage 4-5 products made before this change predate the repair.
- **MAST product sizes of reprocessed files** [M, `records/reduction_checks/mast_size_mismatch/`]. The MAST product
  list gives 1284603840 bytes for `jw01185002001_04103_00001-seg006_nrcalong_uncal.fits` and `-seg007_` (WASP-80b
  F322W2); MAST's server sends 1284606720 (its Content-Length and ETag), one FITS block (2880 bytes) more, in 9
  downloads. The extra block is the ASDF extension: 8641 bytes in seg006 against 8640 in seg005, because its
  `integration_end` has four digits. seg006 opens and reads cleanly. That the listed size is left from an earlier
  processing is inferred [I]. The download check refused both files on every attempt: it asked for FITS checksums,
  which JWST uncal files do not carry. Worked: `query_mast.py` `fits_complete` (commit
  `c02a19f`) keeps a file whose size differs from the listed one by at most one FITS block only when its last HDU
  is the ASDF extension and ends at the end of the file. No result changed: the visit stopped before any reduction.
- **The visits of the other modes are all public** [M, `records/planet_selection/new_mode_visits/`: `query.py`,
  `visits.csv`, `query.log`; MAST, 20 visits: 7 NIRCam, 3 PRISM, 4 MIRI, 6 SOSS]. 19 hold a full transit.
  **HD 209458b MIRI 2667/51 is partial**: the exposure runs from BJD 2460140.15757 to 2460140.45492, with first
  contact at .41853, mid-transit at .48253 and last contact at .54653, so it holds the ingress and the first
  0.87 h of a 3.07 h transit, with no egress and no baseline after it. TOI-1130b SOSS 3385/4 holds a full
  transit only with the measured mid-time. Raw sizes are 2.8 to 13.3 GB a visit (144.6 GB in all; the NIRCam
  short-wave and NRS2 companion files add 138.6 GB). Four SOSS visits have a short second science exposure.
- The driver handles G395H, G395M, F322W2, F444W, MIRI_LRS and SOSS (exoTEDRF Stages 1-3).
  The ramp is listed per visit from its paper, with r0 and r1 free in every channel ("The ramp choice: three
  test rounds, then one rule").
- No published reduction was found for the PRISM visits of HATS-72b and WASP-6b
  [I, `notes.md` "Outside reviews"], or for the G395H visits of WASP-69b,
  WASP-131b and WASP-63b. HAT-P-1b's is a journal table (the journal's data behind Figure 2, AJ 172, 275;
  `records/reduction_checks/hatp1b_reference/`) [M].

## What the published errors do to our spectra

By item number of `errors_found.md`, which holds only the errors themselves. An item not listed has no effect on ours.

- **Item 1, WASP-15b cosmic rays:** No. We reduce from the raw data with one processing for the whole visit. Against
  their spectrum the driver's reduction at Stage 1-3 revision 4 has offsets of -85.4 ppm (NRS1) and -74.1 ppm
  (NRS2) and passes the pass bar (median 0.30 and 0.28 sigma after the offset, limit 0.5; NRS2 slope
  -40.7 +- 15.7 ppm/um, limit 3 errors) [M, `data/inhouse_reductions/WASP-15b/compare.json`]. The split was
  measured with the earlier stellar model (Stagger at the nearest node), where the offsets were -59.4 and
  -55.1 ppm: by one least-squares recipe under their orbit the NRS1 offset is -54.8 ppm, 27.0 ppm from this
  error, 25.7 ppm from our limb-darkening rule (both coefficients held at the model) and 2.1 ppm from the
  column rule and window start [M, `offset_close.log`]. The survey's MPS-ATLAS model adds -27.0 ppm (NRS1)
  and -14.8 ppm (NRS2) [M, `records/reduction_checks/ld_grids/refit_change/ld_change.log`].
- **Item 2, WASP-15b hot pixels:** No effect: the repair of item 6 removes both.
- **Item 4, TOI-1130b errors:** Our own errors carry the multiplier (1.38 and 1.44) [M].
- **Item 5, Eureka! gain map:** It changed our first reductions. The driver now hands Eureka! the map cut correctly on NIRSpec. NIRCam and MIRI keep the shipped
  cut.
- **Item 6, Eureka! median-frame test:** It changed our first reductions. The driver repairs it. The repair is only safe with item 5 repaired too: alone, it made three
  columns 23 to 39 % noisier [M]. Whether a later release still needs the driver's repair is not known.
- **Item 7, Eureka! whole-frame background:** No effect: it needs `bg_deg` below 0, and the survey uses 0 (NIRSpec, MIRI) or 1 (NIRCam).
- **Item 8, the cosmic-ray step and the rule the survey takes:** No effect. The survey's Stage 1 template sets
  threshold 6 (`code/reduction_pipeline/templates/nirspec/S1.ecf`), where the smallest hit flagged does not depend on
  the file length ("The rule taken" below).
  - **The survey's files:** they hold from 76 to 5827 integrations each [M, the archive's keywords,
    `records/reduction_checks/nints_per_file/nints_per_file.csv`]. Five visits have files under 100, where the
    step uses its other method: WASP-39b F322W2 (92), HAT-P-12b SOSS (84-86), WASP-96b G395H (76), WASP-96b
    SOSS (92-96) and WASP-107b F444W (89-90, from its file headers; the table predates that visit). Three more are under 150: WASP-39b SOSS (134), HAT-P-12b MIRI (116) and WASP-80b F444W (106).
    So with the pipeline's defaults the survey would mix two methods, and at threshold 10 the smallest hit
    flagged would differ by visit.
  - **Settled:** WASP-15b was reduced with its 685 integrations cut into files four ways (230/230/225, 343/342,
    five of 137, nine of 76), under sigma clipping at 6 and 10 and the two-point method at 10
    [M, `records/reduction_checks/baseline_w15/recut_compare.log`, `recut_flags.log`, `recut_repair_arm.log`].
    - With Eureka! as shipped, two NRS1 bins moved with the cut: 2.861 um by +59 ppm (1.1 sigma; sigma clipping
      at 6, nine files) and 2.977 um by -122 ppm (2.6 sigma; two-point, two files). Both sit on unflagged hot
      pixels. With the survey's two repairs (items 5 and 6) they move by -2 and -2 ppm, and no bin moves by more
      than 0.06 sigma. So the cut dependence was item 6, not the cosmic-ray rule.
    - Every other bin of every rule and cut agrees with the archive's cut within 0.16 sigma. The mean depth
      agrees within 1.6 ppm, but for the case that holds the 2.977 um bin (-4.5 ppm). The three rules give the
      same mean depth within 1 ppm.
    - **The rule taken:** the jwst step as it is released (sigma clipping across integrations for a file of 100
      integrations or more, the two-point method below that), at threshold 6 for NIRSpec. At 6 the smallest hit
      flagged is 6.0 to 7.5 times the noise for every file length; at 10 it is 19 at 137 integrations and 100
      at 100. The referee pass through the methods recommended the same rule, 6 for NIRSpec (`notes.md` "Outside
      reviews: retrieval" "Referee pass through the methods and the open decisions"); the review of the jump step
      recommended a custom Stage 1 instead (`notes.md` "Outside reviews: reductions" "Cosmic-ray step and one rule
      for the survey").
    - The other modes take their threshold with their own baseline.
- **Item 11, WASP-80b F444W orbit:** The orbit mismatch does not change our pass bar.
- **Item 13, old bad-pixel masks:** No effect: the survey runs `jwst_1535.pmap` (`code/reduction_pipeline/run_queue.py`).
- **Item 14, smaller Eureka! and stcal defects (none repaired by the driver):**
  - Read-noise term: it changes no result of ours, since each fit scales its errors to the scatter of its light curve. Not
    measured: the change of the optimal-extraction weights, which use this variance.
  - Background rows one row further out: a replica of a 0.9 record (PRISM, MIRI, NIRCam F322W2) crosses this one-row change.
    Open: one step of each replica.
  - A control-file `inst` line: worked around by setting it on the meta object [M,
    `records/reduction_checks/baseline_nircam/run_baseline.py:52-54`].
  - Row-by-row background: avoided. `bg_row_by_row False` is written in every Stage 3 file, and the NIRCam recipe has no
    group-level background.
  - Eureka!'s gain lookup: avoided. The Stage 3 file names the gain file.
  - Ramp weighting options: no effect; the survey uses the default weighting.
- **Item 15, exoTEDRF:**
  - `OneOverFStep_int`: the survey's SOSS runs use 2.0.0, which does not have it.
  - Failed stellar-model download: worked around. The replica's runner fails Stage 3 on an empty model file
    (`records/reduction_checks/baseline_soss/replica/run_replica.py`, `check_phoenix`).
  - Reset artefact in the last integration of a file: it is in the published record and in our replica alike. The survey runs
    exoTEDRF as released, as the published reductions did.
  - Raw files MAST serves now: worked around. The runner opens each file as a ramp model (float32, exact for 16-bit counts), as
    the jwst pipeline itself does (`calwebb_detector1.py:75` of jwst 1.12.5). Every SOSS run of the survey inherits this.
  - 96-row background model: the survey cuts the 256-row model itself and does not use the file.
  - Box edge: 1.6 ppm with the survey's 35 rows.
  - The SOSS replica works around two of these defects and matches its record.
  - Wavelength sign: repaired in `soss_to_specdata.py`; every spectrum made before revision 2 has it.
    Record: `records/reduction_checks/paper_differences/wasp39b_soss/wavelength_sign/`.
    WASP-39b refitted: passes on both orders (median 0.32 and 0.37). The 2.00 um bin rises by 530 ppm, 147 from the labels and 386 from the
    wider mask, and keeps 8 columns, all in its blue half. Its errors are as before [M, an outside review checked labels, mask and depths].
    WASP-107b refitted: order 2 now passes and order 1 passes the median (0.496) but not the slope (+51.8 +- 6.8 ppm/um, 7.7 scaled errors; 0.538 and +59.7, 8.7, since the full rerun), still from
    the limb darkening: with it free the slopes are 1.7 and 0.1 scaled errors. Its helium line confirms the repair: the peak column reads
    1.08349 um repaired, 1.08451 before, and 1.08348 in Krishnamurthy et al. [M, the review].
    WASP-96b refitted: both orders pass (medians 0.306 and 0.326, slopes 0.5 and 0.2 scaled errors). No R = 100 bin moves by more than 0.85 sigma, as
    the relabelling predicts. The match to a stellar model rises from 0.62 to 0.71 (order 1) and 0.69 to 0.78 (order 2) [M, the review].
    WASP-166b refitted (order 1 only): passes (median 0.285, slope 1.4 scaled errors). No R = 100 bin moves by more than 1.16 sigma, as predicted.
    The match to a stellar model rises from 0.72 to 0.83, and the published spectrum fits the new labels better too (chi-square 19.1 against 23.3) [M, the review].
    TOI-1130b refitted: order 1 passes (median 0.237, slope 0.5 scaled errors, error ratio 1.38, near its limit as before). No R = 100 bin moves by more than 0.88 sigma, as
    predicted. The match to a stellar model rises from 0.62 to 0.72 (order 1) and 0.61 to 0.71 (order 2) [M, the review].
    HAT-P-12b refitted: order 2 passes (median 0.301, slope 1.6 scaled errors). Order 1 is unchanged on the published bins, since no bin changes columns, and fails the slope
    alone (4.9), from fixed limb darkening: with the published orbit and limb darkening it is 0.2. No R = 100 bin moves by more than 0.85 sigma, as predicted. The match to a
    stellar model rises from 0.78 to 0.84 below 1.35 um and 0.63 to 0.67 in order 2 [M, the review, `records/reduction_checks/baseline_soss/known_answer/slope_recheck/`].
    - Left over: the red end of order 1, 0.5-0.9 nm too blue at 2.15-2.30 um and 1.2-1.5 nm at 2.30-2.60 um on all six stars (HAT-P-12b, not used in the curve below, falls from 0.52 to 0.09 nm rms with it). The cause is the shape of the CRDS wavelength map
      (`errors_found.md` item 37). A common degree-6 polynomial in detector column fixes it to 0.08 nm: with u = (column - 1024) / 1024, highest power first, 4.072, 5.684, -10.781, -4.799, 6.218,
      0.052, -0.238 nm, held constant past 2.62 um. It would move the R = 100 bins past 2.14 um by 14-61 ppm rms, at most 0.89 sigma (WASP-166b, 2.165 um), with no mean change. Not
      applied: optional at the present errors [M, `records/reduction_checks/soss_red_end/`; HAT-P-12b at most 0.50].
    - TOI-1130b order 2 reads 80 ppm below Barat et al.'s single bin (2293 +- 17 against 2372 +- 13 over 0.642-0.831 um); order 1 agreed to 1 ppm on our own orbit of that visit and is 20 ppm deeper on the planet's shared orbit. The cause is fit choices, mostly the
      orbit [M, `records/reduction_checks/soss_red_end/order2/`]. Their recipe on our light curves gives 2376: their inclination 87.49 for our order 2's own 88.23 (+139 ppm), their eccentricity (-32), their common mode
      instead of our step (-18), their principal components (-15; read as components 2-4). Order 2 alone hardly holds its inclination (+0.94 -0.62 deg), which is worth
      about +-105 ppm that the quoted +-17 leaves out. On order 1's orbit the bin reads 2347 +- 19. Limb darkening, step time, trims, ramps, spots and contamination are ruled out.
      No fit uses order 2 (it lies below the 1.02 um edge). With order 1's orbit the other visits' order 2 would rise by 54 (WASP-39b), 29 (HAT-P-12b), 17 (WASP-96b) and 16 ppm (WASP-107b).
- **Item 16, Archive `BANDWIDTH`:** No effect: the spec builder takes the median width over spacing, doubles a half width and refuses anything else
  (`code/retrieval_spec_builder/build_survey.py` `_edges`, `WIDTH_RATIO_TOL`).
- **Item 17, WASP-166b posterior median:** No effect: the survey holds the coefficients at the model. It is two fifths of the slope between the two spectra
  ("WASP-166b offset ladder").
- **Item 18, ExoTiC-LD coarse rows:** No longer. The driver integrates each band whole with each row held over its own interval (item 23's repair, `ld_repairs.py`);
  against the same kind of known answer the largest G395 science bin is then 5.5 ppm, and 1.66 ppm in the SO2 band ("Limb
  darkening: model rows per band on the SOSS and MIRI LRS bins"). It still refuses a bin far from every row. With items 18 and
  23 both repaired, up to 0.48 of a SOSS bin error is left against Stagger: what the coarse rows themselves lose [M,
  `records/reduction_checks/ld_band_soss_miri/step_repair/`].
- **Item 20, Eureka! column with one masked integration:** No effect while Stage 3 masks columns whole. On our HAT-P-12b NRS1 Stage 3 products (two runs), no usable column has a masked
  integration: 0 of 1274 and 0 of 1276 [M]. Each new mode's first visit is checked for it.
- **Item 21, old NIRCam wavelength maps:** No effect: our bins sit on Eureka!'s built-in polynomial, within 3 nm of the current maps. We compare against a copy of Xue et
  al. 2024's spectrum re-placed on our columns ("NIRCam wavelength solutions of the comparison references").
- **Item 23, ExoTiC-LD band integration:** Repaired by the driver (`ld_repairs.py` `repair_ld_integration`, every Stage 4, every mode), which integrates each band whole; it
  moves our SOSS science bins by up to 80 ppm.
- **Item 25, WASP-96b NRS1 tables:** Against it as a reference, our NRS1 offset moves by 70 ppm.
- **Item 26, Eureka! column test before `mask_columns`:** The survey keeps Eureka!'s order (its established default); the cost is the size in the entry, at most 0.51 of a bin error.
- **Item 27, batman byte order:** No effect. Eureka! 1.4 loads the Stage 4 files through astraeus `readXR` (xarray, h5netcdf), which returns native float64;
  printed at `batman.TransitModel` during a real Eureka! Stage 5 fit of WASP-39b NRS1, the time array is native float64 [M,
  `records/reduction_checks/batman_byte_order/trace_s5.py`, `trace_s5.log`]. `white_fit.py` never calls batman.
- **Item 28, Eureka! bias smoothing:** `bias_correction smooth` is the survey's NIRSpec setting (window 30; NIRCam runs with `None`). It changes no result. A transient of this size moves the white depth by 0.2-0.3 ppm and bins by 1.9-3.0 ppm rms
  (largest 12.8 ppm); with the per-file levels, the white depth moves by 2 ppm or less, and bins by under 0.1 sigma
  rms (under 0.4 at worst). On the finished visits, 29 segment boundaries in 9 visits show no excess step (sum z^2
  37.4 for 29, p 0.14; 95 % limit on an extra step 32-65 ppm rms). The WASP-15b sizes were not measured again (its raw
  files are deleted), so the cause there is inferred from the stand-in [I].
- **Item 32, HAT-P-1b FIREFLy columns:** It weakens our own comparison with the FIREFLy column as an independent check.
- **Item 34, exoTEDRF light-curve clip:** It makes most of our pass-bar gap against the WASP-96b exoTEDRF spectrum.
- **Item 36, steady signal under the MIRI trace:** our MIRI reductions had the same defect; Stage 3 now subtracts the measured excess
  (`code/reduction_pipeline/miri_sky.py`). Part of the side columns' level dims with the star (6.7, 5.7, 3.8, 2.4 and 1.3 % at 5-6 to 9-10 um on
  WASP-39b), so scaling the excess to it corrects too much by those fractions of the correction, inside its error [M, `records/reduction_checks/paper_differences/wasp39b_miri_sky/second_check/`].

## What was wrong in the spectra before the full rerun

Fixed in the code and in every spectrum since `d5ed2f0b`. The retrievals finished before then used the old spectra.

- NIRISS wavelength labels carried the wrong sign of a shift: 0.4 to 1.8 nm by visit, largest on WASP-39b, whose 2.00 um bin rises by 530 ppm with the next fix ("Wavelength sign") [M].
- The WASP-39b NIRISS mask stopped short of the contaminated columns; it now covers 822-846 and changes the 2.00 um bin only [M].
- The static-flag rule masked good MIRI rows and removed half of the 6.75-7.00 um bin, at the blue edge of the 7.3 um SO2 band: +274 ppm on HD 209458b, +198 on WASP-107b, +220 on HAT-P-12b, -26 on WASP-39b, -30 on WASP-80b [M].
- The MIRI background left sky light under the trace: depths too small by 31 (5-6 um) to 273 ppm (9-10 um) on WASP-39b and less on the others ("MIRI sky light under the trace") [M].
- The NIRCam errors left out the scatter between detector columns, about 0.4 % of a column's depth: 3 to 27 ppm of independent error an R = 100 bin. Alone it moves no abundance by more than 0.15 sigma on HD 189733b and widens
  them by up to 24 %; nothing on GJ 3470b (`30027e1`, `_total_err.csv`; "NIRCam depth errors of single detector columns") [M].

## Mismatches not shown to be errors

Differences and suspicions met in published work, public code or our replicas whose cause is not demonstrated. One moves
to `errors_found.md` only when it is shown to be an error of the published work.

- **TOI-1130b, archive tables 6013_3 and 6013_4:** neighbouring bins overlap or leave gaps of up to 2.9e-3 um (8 % of a bin) when `BANDWIDTH` is read as the bin's width. Each value is half the distance between the centres on either
  side, so it stands in for a width and is not the authors' bin edge. No depth is affected; the pass bar's bins take the same widths [M, read from the tables].
- **WASP-107b, NIRCam F322W2 against NIRSpec NRS1 (2.8-3.7 um):** the two visits disagree in shape after one offset: chi-square 37.6 for 8 in 0.1 um steps, F322W2 higher by 98 ppm at 3.0 um
  and lower by 147 ppm at 3.5 um (errors 35 ppm). The published spectra (Welbanks et al. 2024; Sing et al. 2024) disagree more, 74.9 for 8 with the same shape, so our reduction does not
  make it. WASP-39b, the only other planet with this overlap, agrees (10.4 for 8) [M, `records/reduction_checks/mode_and_detector_agreement/mode_overlap.log`]. The fit keeps NRS1 there and cuts
  F322W2, so it does not see the conflict. Cause not proven; what is known [M, same folder, `amplifier_steps.log`, `nrs1_readings_and_aperture.log`, `nircam_unlit_rows.log`]:
  - Best lead: NIRCam's amplifiers, now seen on two planets. F322W2 minus NRS1 is a constant with two steps, +123 +- 40 ppm at 2.893 um and -146 +- 30 ppm at 3.391 um, where the amplifiers meet (columns 512 and 1024): chi-square
    67.0 for 30 falls to 40.1 for 28, and none of 351 other pairs of places fits better. Noise shared between bins is in the errors. WASP-39b, looked at
    afterwards at the same two places, agrees: +198 +- 70 and -57 +- 47 ppm, chi-square 32.7 for 30 falls to 24.3 for 28, and 3 of 406 other pairs fit better (`ramp_halves_and_flux.log`). The
    mechanism is not known, and the jumps are not a common fraction of the depth (next entry). Unlit rows of the same amplifiers make false steps of only 14-29 ppm, so electronic noise alone is too small.
  - The NRS1 ramp (next entry) is not needed: its flux line alone takes 67.0 for 30 to 57.0 for 29, but beside the two steps it fits 0.05 +- 0.43 of itself and gains nothing (40.1) [M, `ramp_halves_and_flux.log`].
  - Not the cause: the NRS1 aperture (next entry); refits with one orbit for both, the time stamps, the spot window kept or widened, a quadratic baseline or parts of the transit left out keep
    the shape (scripts not kept). Cool spots covering 4-5 % more of the star in the NIRCam visit would fit as well as the ramp does, but need an offset between the modes of about 600 ppm [E], so they are unlikely.
- **NIRCam F322W2: jumps where the amplifiers meet, checked on six planets** [M, `records/reduction_checks/mode_and_detector_agreement/` (`amplifier_steps_published.log`, `amplifier_steps_in_fits.log`, `raw_reading_noise_steps.log`)].
  Seen on WASP-39b and WASP-107b, and on WASP-80b only through its low blue bins (below); not on HD 189733b and HD 209458b, unclear on GJ 3470b. GJ 3470b, HD 189733b, HD 209458b and WASP-80b are fitted across both edges. WASP-39b and WASP-107b use NRS1 there and keep F322W2 only on either side.
  - At 2.893 um, red minus blue. Free jumps inside the finished fits: GJ 3470b +32 +- 26 ppm, HD 189733b -25 +- 18, WASP-80b +72 +- 26 (few effective rows), HD 209458b +9 +- 12 (unfinished run), with bin errors
    of 52, 37, 54 and 21 ppm. Against another instrument: WASP-107b +150 +- 35 (our NRS1), WASP-39b +112 +- 50 (PRISM of Carter et al. 2024, whose NRS1 shows none, -64 +- 63).
  - At 3.391 um only WASP-107b has a clear one (-145 +- 25, in all four reductions of the visit); the other five are between -34 and +2 ppm, at most 2.4 sigma. Not explained.
  - The 2.893 um jump depends on the reduction. On WASP-107b's own exposure tshirt has it 82 +- 13 ppm smaller than Eureka!, Pegasus the same as Eureka!. Welbanks et al. 2024 say of tshirt "this difference may be caused by
    tshirt's ROEBA method since the deviation occurs right at an amplifier boundary". On WASP-80b the mean of Eureka! and tshirt (Bell et al. 2023) has it 67 +- 19 smaller than ours. Published minus ours elsewhere: -26 to -37 (errors 10-17)
    on GJ 3470b, HD 209458b and in Zhang et al. 2025 for HD 189733b; -7 +- 13 in Fu et al. 2024 and +33 +- 29 on WASP-39b.
  - The row-by-row step adopted for the next rerun does not shrink it: it takes one level per row from one amplifier's unlit columns off all four. On HD 189733b F322W2 it changes the depth by under 1 ppm
    across either edge (`paper_differences/hd189733b/logs/item4_hd189_f322w2.log`), and on WASP-107b (256 rows) by -4 +- 2 and -1 +- 3 ppm.
  - Tried and not adopted: ROEBA on every raw reading (Bell et al. 2023), in place of the reference-pixel step. WASP-107b from raw data: against no row step it moves the jumps by -2 +- 6 ppm at 2.893 um and -6 +- 7 at
    3.391 um, and its row part alone by -1 +- 3 and -2 +- 4. Against NRS1 they stay at +126 +- 41 and -156 +- 31 (without a row step +124 +- 40 and -146 +- 30). The limits set beforehand were 50 ppm at 3 sigma to
    adopt and under 30 ppm to keep the recipe. The row-by-row step already adopted lowers the point-to-point scatter of the 0.03 um light curves from 859 to 783 ppm; ROEBA gives 788.
    So electronic noise is not the cause on WASP-107b, and tshirt's smaller jump there is not from ROEBA as coded here; its extraction or its fit is the likelier reason [I, not tested].
  - What papers do: noise or background taken off per amplifier (Ahrer et al. 2023; Welbanks et al. 2024; Triantafillides et al. 2026), or a common-mode term per amplifier (Fu et al. 2024). Maguire et al. 2026 see no
    amplifier pattern on HD 209458b. None found masks the edges or fits a jump there (keyword search of the papers on disk).
  - Effect of taking the jump out, by reweighting: GJ 3470b at most 0.51 sigma (S/O), HD 189733b at most 0.18 for 34 ppm (its own fitted -25 ppm: 0.31, too few rows). WASP-80b, half the jump: C/O -0.24 and S/O +0.31;
    all of it: C/O -0.3 and S/O +0.5, too few rows to trust. HD 209458b: not measurable before its run is finished.
  - Looked at again, with an outside analysis of the same data [M, `records/reduction_checks/unexplained_features/nircam_blue/`]: with noise shared between bins in, WASP-107b +140 +- 42 and -154 +- 31 ppm against NRS1, WASP-39b
    +216 +- 74 and -58 +- 48. WASP-80b's jump comes from its low blue bins (next entry): without them it is +2 +- 28, so it does not count as a third case. A fixed error of the amplifiers' levels would have to be 0.9 %. Star over
    star, the step in counts is +0.08 +- 0.07 % between WASP-107b and HD 189733b and -0.33 +- 0.07 % between WASP-107b and HD 209458b, so a simple level error is too small, but the response is not the same for all stars.
  - Verdict: a caveat for these planets, no mask, no jump term and no change to the noise steps. The cause is not known.
- **NIRCam F322W2: low bins at 2.45-2.58 um on WASP-80b** [M, `records/reduction_checks/unexplained_features/nircam_blue/`, and an outside analysis of the same residuals]. The first five bins sit 141 +- 35 ppm below the finished model
  (chi-square falls by 16). In pure noise, five neighbouring bins anywhere do this in 0.2 % of cases, so chance is not a good explanation.
  - WASP-107b's F322W2 shows the same against NIRISS in the same bins (-257 +- 64 ppm; -187 in the published spectra). GJ 3470b is unclear (-57 +- 33); HD 189733b (+6 +- 23) and HD 209458b (-18 +- 15) show nothing.
  - Parts found: the fixed limb darkening makes 28 % of it, and our mask of noisy columns lowers the 2.89 um bin by 88 +- 39 ppm (12 of its 30 columns; no other visit moves by 1 sigma), but not the first five.
  - Not the cause: starspots (3 % cover, 500 K cooler, give +12 ppm), sky, optimal against plain extraction (3 ppm), first or last reading, one gas of the model scaled.
  - Open: whether the rest is the detector on faint stars or the model's water and methane there. It needs a second F322W2 visit of either planet. The bins stay in the fit.
- **NIRSpec G395H: the depth depends on the part of the ramp used** [M, `records/reduction_checks/mode_and_detector_agreement/` (`nrs1_test_copy.py`, `nrs1_readings_and_aperture.log`, `ramp_halves_and_flux.log`)]. WASP-107b from raw data:
  - Groups 1-10 give depths 168 +- 14 ppm (0.8 %) deeper than groups 11-20; all 20 lie halfway. The size over 2.8-3.7 um is 76-217 ppm (errors 36-43) and does not differ from a constant (13.6 for 8).
    If the loss grows in step with the charge, the depth at low signal is about 170 ppm above ours [I].
  - The half-width does not matter: 3, 6 and 8 move no 0.1 um step by more than 10 ppm, and 6 leaves the early-late difference at 164 +- 14. So 4 stays. This answers, for this visit, the caution of Alam et al. 2026
    (arXiv:2601.04255) "against using small (<5 pixel half-width) extraction apertures". They find NRS1 about 3 times further from linear than NRS2 on G395H.
  - Cause [I]: signal the linearity correction leaves, charge moving between pixels, or both. Gordon et al. 2026 (arXiv:2511.18196) note that jwst has no correction for NIRSpec. The raw-ramp injections cannot
    see it, because they undo and redo the same linearity polynomial. The brightest pixels reach about 42,000 DN on NRS1 and 21,000 on NRS2. Rerun on HAT-P-1b NRS2 in seven parts: "HAT-P-1b NRS2 slope: extraction window, background, ramp readings and flat field".
  - The same on HAT-P-1b: NRS1 +101 +- 18 ppm (0.7 %). NRS2 has no mean difference on either planet (-13 +- 21 and -18 +- 25 ppm) but a tilt: early is deeper at 3.9-4.1 um and shallower beyond 4.4 um.
    One line fits all four sets: early minus late = 1.2 % of the depth x (column flux / 1e5 electrons per integration) - 0.8 %, chi-square 42.9 for 40 (a constant 150.9 for 41, in step with the flux 80.0 for 41).
  - All 19 reading pairs on their own, from the raw ramps: "MIRI counts that depend on brightness, and the level of MIRI". On NRS1 the depth falls along the ramp as either missing counts that do not follow the star (strength 0.87 +- 0.16 on WASP-107b, 0.84 +- 0.40 on HAT-P-1b)
    or a rate that depends on the charge (1.26 +- 0.22, 1.04 +- 0.36) would make it; both put the true depth 0.27-0.30 % (40-60 ppm) under the full ramp's, nearly the same for faint and bright columns, so the free offset takes it [M].
  - Which part of the ramp is right is not known. Adding the line (the depth at low signal) is ruled out on NRS2 by F444W of WASP-107b: the data want -0.03 +- 0.27 of it. On NRS1 F322W2 cannot tell:
    0.87 +- 0.27 alone, 0.05 +- 0.43 with NIRCam's amplifier steps in the fit.
  - Optimal or plain extraction gives the same (156-159 and 102-104 ppm). On NRS1 the fall of the depth follows the fall of the count rate along the ramp (slope 1.04 +- 0.13); with NRS2 in, one line fails (chi-square 87 for 23), so a
    loss that depends only on the count rate does not explain both detectors [M, `records/reduction_checks/unexplained_features/nirspec_ramp/`, and an outside check].
  - Kept: all groups, no correction. No paper found corrects this, and the one independent test that can tell favours the full ramp.
  - Effect if the line did hold on NRS1 (reweighting, `nrs1_flux_law_shifts.log`; a constant goes into the free offset): the 2.8 um end falls by up to 125 ppm against the rest. C/O, O/H and S/O move by at most
    0.46 sigma on HAT-P-26b, HAT-P-30b, NGTS-2b, TOI-1130b, WASP-15b and WASP-96b. HAT-P-1b is the exception: S/O -0.63 and O/H +0.39 sigma with half the line; with all of it about -0.9 and +0.5,
    but too few rows are left to trust that. Not tested: the ramp halves of any other planet, and G395M.
- **WASP-96b G395H:** our depths sat +63.5 (NRS1) and +119.9 ppm (NRS2), and since the full rerun sit +91.2 and +119.2, above the paper's Eureka! spectrum (+69.6
  and +118.3 above its exoTEDRF spectrum), and the paper's own
  two reductions differ by more than our pass bar allows (error ratios 1.45 and 1.60). The 70 ppm offset of the NRS1
  tables is shown (`errors_found.md` item 25), and so is most of the gap to the exoTEDRF light curves, their Stage 3
  clip (item 34). The paper's Eureka! points equal ours minus a flat -110 and -128 ppm, most likely a shift made when
  plotting. Not shown: that shift itself, and which release's jump step makes +24 and +55 ppm where the reset artifact crosses the box
  ("WASP-96b G395H offsets").
- **WASP-107b G395H NRS2:** a slope of +82.1 ppm/um against Sing et al. 2024 that no stated choice explains
  and that free limb darkening per bin removes (+1.3), as their own plotted coefficients also point to; the text says it
  was fixed ("WASP-107b G395H slope trace"). An earlier round found no other cause, each scored by the paired shift of (ours minus
  theirs): Stage 1 with jump and dark skipped as FIREFLy states, +4.6 +- 6.7 ppm/um; box extraction, slope still
  +74; our background added back, +3.3; position and width regressors, +85 left; a quadratic baseline lowers the
  significance only by adding scatter (bin match to Sing worsens from 0.34 to 0.55 errors). The tilt is band-wide, strongest at 3.83-4.50 um. Against
  the four F444W reductions of the other visit over 3.9-5.0 um, Sing's NRS2 tilts by -94 to -163 ppm/um and ours by
  -6 to -16 (one visit, a 1.7-2.2 sigma hint that the tilt is on the published side, not a cause) [M, `records/reduction_checks/nirspec_slopes_round2/logs/`
  (`w107_combo.log`, `w107_s3tests.log`, `w107_f444w.log`, `sky_rows.log`)]. Settling it needs FIREFLy's systematics
  model or a second public NRS2 reduction.
- **HAT-P-1b G395H NRS2:** Ashtari et al. 2026 find "no evidence for discrepancies between reductions", yet on NRS2
  their Tswift minus their Eureka! spectrum tilts by +64.2 ppm/um (3.28 scaled errors on our bar) and their Eureka!
  against the mean of FIREFLy and Tswift by -50.3 (2.77). Ours agrees with Tswift (-11.4 +- 20.9 ppm/um); their
  FIREFLy column is not independent (`errors_found.md` item 32). Which step of their
  Eureka! run makes the tilt is not known ("HAT-P-1b NRS2 slope trace"). A replica with their settings read from their
  Fig. A1 (Stage 1 jump 5 and group-level background; their Stage 3 apertures and clipping; their Stage 4 clip)
  moves our slope by -13 to -17 +- 16 ppm/um against the -56 +- 14 needed, and does not make their step at 4.65 um;
  their Stage 1 alone (-1.6 +- 7.1) and their Stage 4 clip alone (-0.7 +- 5.5) are nulls [M, `records/reduction_checks/nirspec_slopes_round2/logs/`
  (`hp1_fits.csv`, `hp1_depths_*.csv`), control files in `records/reduction_checks/nirspec_slopes_round2/hp1/ecf/`].
  Further tests [M, `records/reduction_checks/paper_differences/hatp1b_nrs2/`; outside review,
  `records/reduction_checks/cause_reviews/review_hp1b.txt`]:
  - Their Eureka! column is the outlier. Its step at 4.65 um (red minus blue) is -51 +- 12 ppm against ours, -44 +- 19
    against STScI's x1dints, -61 +- 17 against Tswift and -34 +- 12 against FIREFLy with its bin shift undone; those
    four agree within 1 sigma. Scanning the break gives a global p of 0.005 (0.015-0.03 with bins flipped in blocks);
    a step is not preferred to a slope (p 0.13).
  - Their Fig. 2 equals their table, and a wavelength shift of +-4 columns moves the slope by 3 ppm/um at most.
  - Shift of our step, by change (ppm, moving-block bootstrap; -51 needed): stock Eureka! without our repairs +6.5
    +- 4.7; their Stages 1, 3 and 4 -11.6 +- 9.9; background half-width 3 and 4 about +10 +- 4, 6 -12.0 +- 3.3, 10
    -2.5 +- 2.6; group-level mask 6 +2.1 +- 3.8, 10 -12.5 +- 4.8; superbias scaling off +1.7 +- 6.4; fractional
    against integer trace centring under 1, although the trace crosses a row at 4.638 um; aperture half-width 3 and 5
    -3 and -2 +- 4; relative pixel flat +1.5 +- 0.8 (their full flat step blanks the background rows in jwst 2.0.1).
    The variants that pointed the right way, combined and scored once: -0.8 +- 12.5.
  - Not excluded, only too noisy: free limb darkening (-34 +- 22; it makes our errors 1.34 times theirs when
    sampled, slope +71.6 +- 15.9 ppm/um; the 4.4 first recorded came from a local covariance at solutions on the
    bounds) and
    group-level 1/f removal off (+49 +- 56).
  - Not ours: a flat transit injected into the raw ramps comes back flat (step +2.4 +- 1.6 ppm with every row
    dimmed, -1.5 +- 1.5 with the off-trace level held and unbiased rounding). Rounding the injected ramps to the nearest
    integer makes a false step of +49 ppm: an injection into raw ramps needs dithered rounding.
  - Every public setting and version scored against their products [M, `records/reduction_checks/paper_differences/hatp1b_nrs2/public_settings/`]: 16
    Stage 3 variants, Eureka! 1.1.2, 1.3 and 1.4, both CRDS contexts and the optimizer's windows. None makes the step (their minus ours stays at -39 to
    -51 ppm) or their white light. The setting that brings our light curves closest to theirs, the extraction clip at 5 (ours 60), moves the
    step by -0.5 +- 4.9. Their stated flat step makes stock Stage 3 unusable, so their curves did not come from it.
  - Their NRS2 white light curve (Fig. 1, which gives Table A1's depth) is 114 +- 30 ppm shallower than ours under the same model; NRS1 agrees (-4 +- 4).
    Their own products differ on NRS2 too: the mean of their morning and evening limb spectra sits 108 ppm below their table, against +4 on
    NRS1. The limb fit is another model, so this is not shown to be an error. No column, row or weighting of ours gives their white depth.
  - Cause not found, and nothing public is left to test. Missing: their Eureka! control files, the version they ran, Stage 4 light curves and Stage 5 fits.
- **MIRI sky light under the trace** (our own error, CONFIRMED by an independent check from the raw files) [M,
  `records/reduction_checks/miri_sky_shape/`: `first/`, `check/`]. On 28 blank-sky LRS exposures (27 in the adopted fit) the sky under the
  trace is brighter than the mean of our two side columns, by 0.77-1.11 % of the sky in long ramps. The side-column
  background leaves that light in the spectrum; it does not dim in transit, so the depth is too small by about d f / (1 - f),
  with f the leftover over the star. It is also there before a star is observed, so it is not persistence.
  - Depth to add, in ppm. Long ramps, plain: WASP-39b, HAT-P-12b. Short ramps, with the measured per-ramp term:
    WASP-107b, WASP-80b, HD 209458b (`check/final.txt`):

    | um | WASP-39b | HAT-P-12b | WASP-107b | WASP-80b | HD 209458b |
    |---|---|---|---|---|---|
    | 5-6 | 38 +- 9 | 23 +- 6 | 10 +- 3 | 8 +- 4 | 2 |
    | 6-7 | 93 +- 17 | 53 +- 10 | 26 +- 6 | 23 +- 6 | 2 |
    | 7-8 | 121 +- 23 | 68 +- 13 | 31 +- 7 | 24 +- 7 | -1 |
    | 8-9 | 217 +- 35 | 119 +- 20 | 55 +- 11 | 44 +- 10 | 0 |
    | 9-10 | 281 +- 61 | 148 +- 32 | 39 +- 19 | 10 +- 22 | -13 +- 7 |

  - The first analysis, from other blanks, gives 36, 101, 139, 239 and 304 ppm for WASP-39b. For WASP-39b it is 1 to 2
    times the fit error of each 1 um band, and it tilts the spectrum, which the MIRI offset cannot absorb.
  - Confidence [E]: about 90 % for WASP-39b and HAT-P-12b, 75 % for WASP-107b, lower for WASP-80b at 9-10 um (67 ppm
    without the per-ramp term). Not known: the origin of the shape, light from field stars in each visit, the effect on
    the abundances.
  - Agreement with published spectra does not argue against it: SPARTA and CASCADe also take the sky from side columns.
  - It is our own step: a word search of the saved texts of the MIRI LRS papers on our planets finds no use of blank-sky exposures, and an outside review of seven MIRI papers finds none either. The paper has to say so.
  - Adopted, with a line in 1/groups in place of a median over blanks (`extensive_methods.md` "Errors added to the fit's"). The correction's own uncertainty (the prediction error of the
    line and 15 % of the correction, in quadrature) is added to the bins of all five MIRI visits (decided by the maintainer). At 5-10 um it raises a bin's error by a median of 0.3 % (HD 209458b) to
    2.0 % (WASP-39b), and by at most 8.5 % (one WASP-107b bin) [M, `MIRI_LRS_MIRIMAGE_R100_total_err.csv` against `_R100.csv`]. It is not the 0.35 % depth term ("MIRI neighbour rows of the static-flag rule", not adopted). It should not count
    the Gaussian process's noise twice: steady leftover sky changes the depth and leaves no drift in the light curve [I]. Its predicted
    depth to add at 5-6, 6-7, 7-8, 8-9 and 9-10 um, in ppm: WASP-39b 40, 89, 121, 225, 279;
    HAT-P-12b 27, 56, 75, 133, 164; WASP-107b 11, 20, 28, 51, 35; WASP-80b 9, 14, 21, 39, 14; HD 209458b -9, -18, -15, -11, -26.
  - WASP-39b rebuilt (`stage3_revision` 3) [M]: its depths rise by 31, 70, 118, 230 and 273 ppm, as predicted; errors as before. An
    outside review rebuilt the subtraction and the depths from the Stage 3 files and found nothing else changed.
    - It no longer passes against Powell et al. 2024: median 0.642, slope +97 +- 21 ppm/um (4.6 scaled errors). The cause is the sky left
      in theirs (`errors_found.md` item 36): with the blank-sky prediction added to their depths it passes all four checks (0.408, +42 +- 21, 2.0)
      [M, `records/reduction_checks/paper_differences/wasp39b_miri_sky/results/new_spectrum_bar.txt`]. Accepted as a known difference.
    - Optimal minus box depth falls from 70, 149, 320 and 176 to 6, 65, 180 and -10 ppm at 6-7 to 9-10 um, so the star itself supports
      the correction; the 180 +- 48 ppm left at 8-9 um is not explained [M, the review].
  - HD 209458b rebuilt: passes (median 0.197, slope -9.1 +- 4.2 ppm/um, 2.2 scaled errors). Outside 6.75-7.00 um no bin moves by more than
    28 ppm. WASP-80b rebuilt: no bin moves by more than 67 ppm; it still fails the median (0.558, was 0.639) and has the same
    bin beyond 2 sigma (6.20 um, -2.24, was -2.20). Refitted with the published fit's Matern-3/2 Gaussian process
    it passes all four checks: median 0.389, no bin beyond 2 sigma (6.20 um at -1.17), error ratio 1.088, slope 1.4 scaled errors, chains at least 32 long. The
    process mostly widens our errors (median 77 to 114 ppm; 73 to 185 at 6.20 um) and moves the depths by 39 ppm rms. Accepted as a known difference
    [M, `compare.json` of each visit; `records/reduction_checks/miri_pass_bar_traces/results_wasp80b_sky_gp.csv`].
  - HAT-P-12b rebuilt: its depths rise by 21, 102, 68, 130 and 156 ppm. It fails the same three checks against CASCADe, by more: median 0.626 (was
    0.546), the same 2 bins of 25 beyond 2 sigma, slope +155 +- 35 ppm/um (4.4 scaled errors, was 3.4). The rise is the sky correction (+36 of the
    +35 ppm/um); with our change added to CASCADe the old values return. CASCADe subtracts a side-column median on WASP-107b, so
    it probably keeps this sky too [I: its recipe for this visit is not published] [M, the review].
    - Our reference sat on the wrong wavelength map. It assumed CRDS specwcs_0006; the published bins are on 0009 (about 95 % sure): the published 0.2 um
      grid entered the CASCADe repository in September 2024, after 0009 became active, and our light curves match it better there (chi-square about a line 24.0 on
      0006 and 8.8 on 0009). The other four MIRI references are on 0006 as assumed: certain or nearly so for WASP-39b, WASP-107b and HD 209458b, 85-90 % for WASP-80b, whose
      paper names a context that would give 0009 but whose Stage 2 files predate it [M, the review].
    - Refitted in the right bins: median 0.92, 2 of 25 bins beyond 2 sigma (5.10 um -2.2, 9.90 um +2.1), error ratio 1.27, slope +156 +- 21 ppm/um (7.4 scaled
      errors), offset +255 ppm. The -3.8 sigma blue bin is gone, being the map; the slope failure is clearer, because less scatter hides it [M, `records/reduction_checks/paper_differences/hatp12b_miri/cascade_rerun/`].
    - Cause of the rest: the start-of-visit model and the sky. Two baseline models (our ramp, and a line after a 1.3 h cut) fitted to one simulated light curve
      with the measured drift, and no error in either, differ by a median of 0.60, a slope of +109 +- 15 ppm/um and 163 ppm of scatter. The sky left under
      the published trace adds +47 to +56 ppm/um if they used their documented background step. Together that is the whole slope. The real CASCADe 1.2.14, run on this visit from
      the rate images with three recipes of the group, lands at +28 to +71 ppm/um against the published spectrum, and swapping in our ramp (+87) and our sky step (+40) returns our slope [M].
      Our own light curves with three principal components of the other channels and a 0.7 h cut, a stand-in for CASCADe's regression, pass all four checks (median 0.30, slope 1.3 scaled errors) [M, the review].
    - Not shown: the exact recipe of the published fit. Bouwman et al. is still in preparation.
    - Which is closer to the truth: the slit transit 6219/1 (2025-03-27), cut from its public images and refitted, reads 18440-19010 ppm at 9-10 um with the sky subtracted, against 18560
      in ours and 17860 published. It does not support our slope: ours is 94-326 +- 45 ppm/um steeper upward than the slit's, and the published one 241-456. So
      neither spectrum's slope is confirmed. Left in, the slit's sky lowers its red end to 17540-18290 ppm; Dyrek et al. 2026 leave it in, so their slit spectrum is not a test of ours [M].
    - Flat transits injected into nine quiet stretches of other visits: no bias of our ramp is found, but the one stretch that settles as this visit does (WASP-17b) limits it only to about
      +-300 ppm at 9-10 um (-160 +- 270). A first figure of -1015 ppm came from a fit without our rate limits and is not used [M, the review].
    - A second outside analysis, from the calibrated images and without these notes, was asked to test first for a published mistake [M unless marked]. It finds the same two causes and
      no demonstrated mistake on either side. From ours to the published spectrum, in ppm and ppm/um: our sky correction taken out +61, +32; the first 200 integrations cut +24, -8; a regression
      on the other channels with a line in time for the ramp +127, +134; its own extraction +14, +3; left over +30, -5; sum +255, +156. The cut of 200 was chosen after trying others: with 10,
      -149 and -135 stay unexplained, so this shows a sufficient cause, not the published recipe.
      Ruled out: orbit (+33, -2), limb darkening (wrong shape), bad or saturated pixels (-14, -19), the depth definition, wavelength map (+0.5 ppm/um, the first bin only). The paper's figure
      shows the MIRI table multiplied by 1.0225, which fits the offsets its retrievals leave free: not an error.
      The slope is probably closer to the truth in ours, the level is open: with the transit left out, an exponential predicts the colour drift to 44 ppm and a line to 292; across the transit
      it gives -3 +- 28 ppm/um (ours +7, published -149). Injected flat spectra come back with -4 ppm/um by our fit and -79 by the stand-in for theirs. Its slit transit slope,
      -81 +- 56, lies between the two, so the slit does not decide.
    - Still failing: the corrected reference and the acceptance are the maintainer's decisions. Record: `records/reduction_checks/paper_differences/hatp12b_miri/cascade_rerun/`.
  - WASP-107b rebuilt, with 12000 steps: its depths rise by 7, 63 (one bin, the row mask), 25, 50 and 33 ppm. Against Dyrek et al. the median is 0.510 (was
    0.515) and 3 of 34 bins are beyond 2 sigma: 5.10 um (+2.2) and 7.62 um (-2.1) as before, and now 6.90 um (+3.3), where the two rows are
    no longer masked. Slope +2 +- 17 ppm/um [M, `compare.json`].
    - The 6.90 um bin: its cause is row 352. The published bin holds rows 350-352. The static-flag rule drops 352, which reads 900-950 ppm low
      (1400-1500 with its one flagged pixel, column 36, left out). With the row put back the bin is at +0.7 sigma (optimal) or +0.2 (box), and the
      recipes of Dyrek et al.'s Eureka! and TEATRO spectra give +0.5 and -0.5 with it, +2.7 and +3.1 without [M]. That their spectrum uses the row is inferred: the paper
      names no masked row, and its larger error in this bin fits the row being in.
    - Why the row is low: detector drift on this visit, not the planet. Its flux rises 0.4 h before ingress; on the other four visits it reads high,
      by 580-1270 ppm, and row residuals do not repeat between visits [M]. Leaving out one row of three elsewhere moves a bin this much in 8 % of cases.
    - What is left with the row in: median 0.503 and 5.10 and 7.62 um, as before the rebuild. Two baseline models (ours and theirs) fitted to one simulated
      light curve differ by 0.75 of the bar's sigma with white noise and 1.16 with the measured drift; the observed rms is 1.15. So the rest is what two
      baseline models make of the same drift [M, an outside review with its own code]. Widening both spectra's errors also passes the bar, but
      that proves little: the two share their photons.
    - Rejected: clearing the flag of that pixel (it needs Stage 1 reruns and moves the 6.75-7.00 um bin by -110 ppm on WASP-107b, +47 on WASP-39b and +7 on HD 209458b, all below
      the drift), and keeping the row without the pixel (biased, +111 ppm on HD 209458b). The rule stays: row 352 out, 351 and 353 in.
    - Accepted by the maintainer as a known difference, though the bar's own check does not pass with the row put back. Record: `records/reduction_checks/WASP-107b_checks/miri_row352/`.
  - The 6.75-7.00 um bin with one row masked, new minus old: HAT-P-12b +250 ppm, HD 209458b +267 ppm, WASP-107b +207, WASP-39b +26, WASP-80b -24. Are
    the two rows now used (351, 353) biased high? Together over the five visits they read +0.82 +- 0.66 % of the depth above their neighbours,
    and 11 % of other row pairs do as much, so there is no evidence of it, and 1-2 % is not excluded [M, the review]. The new value
    agrees better with Chubb et al. on HD 209458b and worse with Dyrek et al. on WASP-107b (+3.2 sigma). Row-to-row scatter there is 2 to 3.7 times
    the errors, so this bin's error is too small under either mask.
- **WASP-39b MIRI past 10 um** (Powell et al. 2024): the spectrum steps down from 10.0 um in all three published
  reductions and in ours; the other four survey MIRI visits through one recipe give 10-10.5 against 9-10 um of
  -0.91 +- 0.21 % together and no step at 10.0 um, WASP-39b -4.01 +- 1.13 % (2.7 sigma apart; a step beats a line
  by delta chi-square 7.3) [M, `records/reduction_checks/baseline_miri/mismatch_trace/item1/`]; cause unknown ("MIRI LRS past 10 um: the WASP-39b drop"). Further
  tests [M, `records/reduction_checks/paper_differences/wasp39b_miri_step/`]: the drop is real (-1148 +- 240 ppm box,
  -1053 +- 254 optimal; against a straight line under 1 % by chance over the ten boundaries searched, 9 to 11.25 um;
  an outside review finds 0.3-0.6 % against no contrast but 5-7 % against Powell et al.'s SO2 model), its edge is at 9.0 or 10.0 um depending on
  extraction. A steady blend is excluded (+4 to +5.5 % extra light needed at 10.0 um, -0.05 +- 0.31 % found against
  another star). Brighter-fatter is not excluded: the test (-0.5 +- 0.3 % across row 242, -4.6 % needed) measures ramp
  curvature, not the response to a transit. Missing: a second LRS visit of the planet; the archive holds none, nor a MIRI eclipse. The
  survey fits MIRI from 5.0 to 10.0 um only. Later tests [M, `wasp39b_miri_step/later_tests/`]; the fall is the
  10-11 minus the 9-10 um depth. OPEN:
  - No sign that it depends on the readings used: 10-10.55 minus 9-10 um from the four quarters of the ramp is -1998, -1308, -233 and -1057 ppm, each +- 1600 [M, `records/reduction_checks/unexplained_features/wasp39b_red/`]. The errors are too large to
    exclude the reset effect or a charge effect.
  - Flat diffuse light: a level free in every integration changes the fall by -214 +- 164 ppm where that cause
    predicts +640, so it is excluded (2.8 sigma at 10-10.5 um alone).
  - Not the cause: charge moved from core to wing (-1002 +- 342 ppm left), the linearity file (-914 to -1243), light left
    by the star or an earlier target (a blank-sky exposure 25 min later shows under 0.2 % of the star).
  - An outside review's wing against core anomaly is real, but it lies at the edge of the shadowed region (10.55 um), not at
    10.0 um.
  - No other visit falls at 10-10.5 um: WASP-39b -825 +- 262 ppm; WASP-107b -181 +- 81, WASP-80b -105 +- 109,
    HAT-P-12b +241 +- 257, HD 209458b +22 +- 72.
  - Against Powell et al.'s model with SO2 the odd part is 9-10 um being high (+649 ppm; 10-11 um -122). SO, of 27 gases and
    4 condensates, removes most of the fall (-771 +- 231 to -306 +- 261 ppm) at SO/SO2 = 4.7, inside the range of their
    photochemical models. A lead only [I]: the base model fits poorly and its scale height is fixed [E].
  - The sky left under the trace ("MIRI sky light under the trace") is a separate error of our own; it does not explain the
    fall.
- **WASP-39b SOSS order 2** (Feinstein et al. 2023): ours minus their box light curves tilts by +170 to +204 ppm/um in all
  eight versions with a linear trend [M, `records/reduction_checks/paper_differences/wasp39b_soss/order2/`]. Their box curves are
  the outlier: their own ATOCA extraction minus their box is +148 +- 38, ours minus ATOCA +33 +- 50, and five other
  published spectra lie on our side (they share photons, and each has an error of 226-347). Not the cause: box edges, a
  wavelength shift, order 1 light (+5 +- 3), a shared column level, or their October 2022 code run in full (+179 +- 83 left).
  That run includes its replacement of flagged pixels before the box sum, which it does not do for ATOCA, but with
  our flags (4.4 % of the pixels), not theirs. Missing: their Stage 2
  files with the pixel flags. OPEN.
- **TrES-4b G395H, Meech et al. 2025 (Zenodo 15097695):** both spectroscopic fit files hold the planet radius under a
  prior N(0.09, 0.01) (`S5_fit_par_nrs1.epf:14`, `S5_fit_par_nrs2.epf:14`), the same line as the WASP-15b record
  (Zenodo 14779026), while its white-light files start the radius at 0.10452 [M]. Refitting the record's own light
  curves with and without the prior (emcee, 40 walkers, 4000 steps; the with-prior fit reproduces the published R100
  depths to a mean of +0.2 +- 0.7 ppm): on TrES-4b R100 the prior makes the depths shallower by 6.4 ppm on average,
  42 ppm at worst, at most 0.15 of a depth error; at R400 by 20 ppm on average, 55 at worst (0.19 of an error). On
  WASP-15b the pull is -0.8 ppm on average, -2.8 at worst (0.025 of an error), because its radius already sits near
  0.09 [M, `records/reduction_checks/other_mismatches/item1/` (`mc_*.jsonl`, `summarize.py`)]. A small, one-signed pull, not an error that matters.
- **TOI-1130b's ephemeris and level jumps:** the 44 h is explained. The Archive's composite row (T0 2458658.74627,
  P 4.074554 d) carries Borsato et al. 2024's osculating photodynamical period, not the mean observed period
  4.078668 d; 0.004114 d x 462 epochs is 45.6 h, and the row predicts the transit 45.0 h before the measured
  mid-time 2460543.0656 BJD_TDB, while Borsato's linear ephemeris predicts it 1.6 h early, within the planet's
  TTVs of at least 2 h (Korth et al. 2023) [M, `records/reduction_checks/other_mismatches/item2/ephem.py`]. The white flux also changes level at the two
  exposure boundaries (60542.515 and 60542.600 BMJD, 1-4 integrations from last contact and 7 min before first
  contact) [M, `records/reduction_checks/ephem_check/TOI-1130b_3385_o002/result.txt`]. No instrumental jump is shown:
  in MAST's x1dints the steps are within their 1500-1800 ppm errors, and on our Stage 3 light curves the steps move
  with the baseline order and are degenerate with limb darkening (changing u from 0 to 0.5 moves the second NRS2 step
  from -269 to +254 ppm); the largest, NRS2 at the second boundary (-92 ppm), is about 2.5 sigma [M, `records/reduction_checks/other_mismatches/item2/`].
  The survey uses the measured mid-time (`targets.toml`); on our reductions no step there is significant ("Steps at
  TOI-1130b's exposure boundaries").
- **Cosmic-ray flags can depend on the CPU count:** the jwst jump step cuts the detector into one row slice per core.
  Read in stcal 1.22.0 and tested by calling its `find_crs` on a whole array against two halves: per-pixel clipping,
  medians and row-neighbour flags do not depend on the slicing; the one rule that can is `groups_all_set_dnu`, which
  counts a group as unusable only when every pixel of the slice is DO_NOT_USE, and so changes the clip branch only
  when a group is fully flagged in one slice and not another (0 differences in 4 cases without one; 2-31 differing
  samples with 3-9 such groups in one half) [M, `records/reduction_checks/other_mismatches/item6/slice_test.py`]. Survey data do not meet that condition,
  and on real data it has made no difference: all 14 arrays of WASP-15b NRS1's Stage 3 spectra are identical at 32
  and 18 cores [M]; the jump flags are bit-identical at 1 against 2-64 processes on NIRSpec and NIRCam segments of up
  to 742 integrations ("Four fix commits") [M], and at 1 against 12 on two WASP-39b MIRI LRS segments with clipping
  across integrations (0 of 93,323 and 26,158 flagged group samples differ) [M, "MIRI pilot"]. The core count of each
  run is in its saved control files.
- **WASP-96b SOSS order 1 with Eureka! 1.4 alone:** +163 +- 32 ppm at 1.7-2.8 um after the offset, and a slope of
  +212 +- 34 ppm/um; refitting with the published orbit leaves it [M, `records/reduction_checks/soss_pilot/`;
  "NIRISS SOSS with Eureka! 1.4 alone"]. A rerun of Eureka! Stages 1-3 from raw data reproduces it (+267 ppm at
  1.7-2.82 um against the survey's exoTEDRF products, which agree with Radica's spectrum to -5 ppm there). It is not
  Eureka!'s extraction: a box extraction of the Stage 2 frames gives +168 to +522 ppm with every column-background
  estimator, and one additive background, 0.203 +- 0.035 e/s per aperture pixel more than the survey subtracts, fits
  the whole 0.86-2.82 um difference (chi2/dof 0.87), visible only in the red where the flux per column falls from
  about 3300 to 320 e/s. Dark current, the 1/f method and the centroids are ruled out, and the out-of-transit images
  agree to 0.3%. Not shown: why the model-scaled background variant still differs; the in-transit flux drop is 1-4%
  larger in the Eureka! frames [M, `records/reduction_checks/other_mismatches/item3/`]. The pilot pipeline is not the survey's for SOSS.
- **PRISM replica, Stage 5:** 5 of 12 channels of the short emcee run stopped in Eureka!'s least-squares start, when
  batman's non-linear limb-darkening model raised "convergence failure in calculation of scale factor". Channel 75
  started at ln probability 59,828 there and at 70,952 in the every-channel run, where it converged [M,
  `records/reduction_checks/baseline_prism/s5_short_chunk03.log`, `s5_lsq_chunk03.log`, at `442aa4b`]. Eureka! does
  hand one channel's fitted parameters to the next: `s5_fit.py` loops channels over one `params` object and
  `Model.update` (`Model.py:354-357`) writes the fitted values into its start slot. Run on TOI-1130b NRS1, channel 5
  starts at ln probability 12,950 alone and 15,170 after channels 3-4, and both reach the same optimum [M,
  `records/reduction_checks/other_mismatches/item4/test/carry_test.py`]. Channel 75 failed from a fresh start. batman's `_get_fac`, used only for
  non-analytic laws, raises for a radius ratio below about 0.0102, which an unbounded line search can reach; a
  synthetic test did not reproduce the failure (0 of 12) [M, `records/reduction_checks/other_mismatches/item4/synth/`]. The survey uses quadratic limb
  darkening, so it never calls `_get_fac`; its chunks and seeds are fixed, so the carried start repeats and only
  changes where the optimizer starts.
- **MIRI replica, light-curve fits (WASP-39b):** past 10 um every setup with a ramp is 520 to 650 ppm above the
  published Eureka! spectrum on its own light curves; about half is least squares against a posterior median, the
  rest (+265 +- 180) is not from unconverged chains: exact integration gives +420 +- 145 [M,
  `records/reduction_checks/baseline_miri/`, `paper_differences/wasp39b_miri_step/exact.py`]. These bins
  enter no fit. The 56 ppm once left over below 10 um is a least-squares branch ("MIRI: fits of the published light
  curves").
- **Kurucz grid, WASP-80b F322W2:** interpolated coefficients give +138 ppm against MPS-ATLAS set 1, the nearest node
  +9 ppm; its 8 surrounding nodes give +9 to +393 ppm, so the cause is the grid, not the code [M,
  `records/reduction_checks/ld_grids/review/s1_kurucz.log`]. No node is bad (all finite and positive). The offset is
  the Kurucz models' own limb darkening, a u2 lower by 0.03-0.04 at 2.45-3.3 um at the star's parameters, and the +9
  ppm node is a cancellation of u1 and u2; interpolating the coarse 250 K x 0.5 dex cell adds only about 16-18 ppm
  [M, `records/reduction_checks/other_mismatches/item5/` (`nodes.csv`, `nodes.log`)]. The survey does not use Kurucz.

## Published records on disk

- They sit under `data/published_spectra/raw/` (git-ignored). Folders are `zenodo_<record>` (eighteen records) or
  `zenodo_<record>_<planet>_<mode>[_<author>]`; the old page gives only the second pattern [M, `ls`].
- Every record the old page lists as on disk is on disk [M, `ls`]. Three on disk are not described there:
  `zenodo_19356398`, `osf_t654a`, and the 17 archive folders `<Planet>/` [M].
- No record states its Eureka! version in a control file, readme or log [M, old page, `extract_keys.py`].
- One row per record, with folder and role:
  `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv` (49 rows).

### Baselines and known answers (role from `targets.toml` `pub_label`, `planets.py`, `records/reduction_checks/`)

- **14779026**, Kirk et al. 2025, WASP-15b G395H: Eureka! S1-S6 of two reductions (`Eureka_r1`, `Eureka_r2`),
  Tiberius inputs, Stage 1 images, light curves, spectra. The G395H baseline; the summary record's WASP-15b
  Eureka! R100 file equals the `Eureka_r1` spectrum [M, old page].
- **14503925**, Mayo et al. 2025, WASP-166b G395M and SOSS: G395M S2-S6 files of three binnings (R = 100,
  0.018 um, 2.2 pixel) and their spectra; no light curves; Stage 1 is the MAST rate files. SOSS part: S4-S6 only,
  Stages 1-3 made with Ahsoka. The G395M known answer [M, old page].
- **18682265**, Claringbold et al. 2026, HAT-P-30b G395H: the only BOWIE-ALIGN record besides WASP-15b and TrES-4b
  with Eureka! control files (S1-S5 per detector, `unpacked/eureka/Eureka_extraction_files/`) [M, member lists].
  Its files are G395H recipe files of the register (`build_register.py` `RECIPE_FILES`) [M].
- **15097695**, Meech et al. 2025, TrES-4b G395H (not a survey planet): Eureka! S1-S6 with separate white-light
  fit files, Stage 1 images, light curves, spectra. G395H recipe files of the register [M].
- **15430203**, Ahrer et al. 2025, WASP-94Ab G395H: no `.ecf` or `.epf` [M, member lists]. Source of the
  WASP-94Ab pass-bar reference: Eureka! R = 100, width column is the half width; NRS1 30 bins 2.7627-3.7237 um,
  NRS2 31 bins 3.8238-5.2054 um, median errors 30 and 46 ppm [M,
  `records/reduction_checks/bowie_align_references/make_reference.log`].
- **18864528**, Fairman et al. 2026, NGTS-2b G395H: ExoTiC-JEDI and Tiberius products only, no Eureka!. Source of
  the NGTS-2b pass-bar reference: Tiberius R = 100, full widths, depths in ppm, median errors 44 and 66 ppm [M, same
  log].
- **17295045**, Schleich et al. 2025 (folder name), WASP-39b PRISM: Eureka! S1-S6 with fit priors and products of
  every stage (293 channels, chains, logs), a Stage 1 pixel mask (`nirspec_SUB512_mask.dat`) and the Stage 4
  flagged-column list. Only control files, logs and Stage 6 are unpacked; the 17 GB of stage archives were
  deleted once PRISM was dropped (the PRISM check scripts, in git history at `442aa4b`, need them again from
  Zenodo). The PRISM baseline; rung 0 there [M].
- **10055845**, Powell et al. 2024 (folder name), WASP-39b MIRI LRS: Eureka! S1-S6 with fit priors; white and
  28-channel light curves of Eureka!, Tiberius and SPARTA; spectra; background models. No Stage 3 spectra, no
  chains. The MIRI baseline; work in `records/reduction_checks/baseline_miri/` [M].
- **19356398**, Heinke et al. 2026 (named in the paper and the record readme), HAT-P-12b SOSS: NIRISS reduction and
  retrieval files (exoTEDRF; not Eureka!) and the spectra of its one-choice tests. SOSS baseline work in
  `records/reduction_checks/baseline_soss/` [M].
- **25105532**, Triantafillides et al. 2026, WASP-80b F322W2, F444W and MIRI LRS: Eureka! S1-S6 per mode with fit
  priors (`fleck_tr` spots for F444W and LRS, dynesty), limb-darkening tables, three spectra: F322W2 100 bins,
  F444W 77 bins from 3.8975 um, LRS 28 bins 5.13-11.88 um [M, file read]. The WASP-80b
  pass-bar references; our own spectra are the fit input (`planets.py`). It is the NIRCam baseline for control files (`extensive_methods.md` "Where a setting comes
  from").
- **10161743**, Carter, May et al. 2024 (ERS synthesis), WASP-39b: Eureka! Stage 4 files per mode and binning, the
  joint white-light fit (juliet), time-series and transmission spectra. Its F322W2 products are the NIRCam F322W2
  replica target in `records/reduction_checks/baseline_nircam/` [M, `run_baseline.py`].
- **10572758**, Kirk et al. 2024, GJ 341b F444W (not a survey planet): Eureka! S1-S6 for visit 1 only, Stage 3
  spectra of three visits, Stage 5 white tables, Stage 6 light curves. The NIRCam F444W replica target [M, same].
- **8264964**, Bell et al. 2023, WASP-80b F322W2: the 14 Eureka! S1-S6 files of the transit and the eclipse.
  NIRCam recipe files of the register, with `ERS_NIRCam/` [M, `build_register.py`].

### Fit inputs and comparison spectra

- **20089901**, Chubb et al. 2026, HD 209458b MIRI: ExoTiC-MIRI spectrum and light curves (NetCDF, not opened), four
  leaf spectra; no Eureka!. Our own MIRI spectrum is the fit input [M, `planets.py`].
- **17065171**, arXiv:2604.05049 (the paper names it), WASP-96b: exoTEDRF spectra at R = 300 of SOSS, NRS1 and NRS2
  (`PriorLD_Slope`). The fit reads our own spectra; its G395H tables were the first pass-bar reference [M,
  `planets.py`, `records/reduction_recipe_notes/downloads/2604.05049.txt`].
- **osf_t654a** (OSF 10.17605/OSF.IO/T654A), Holmberg et al. 2026, Kepler-12b PRISM: native and low-resolution
  spectra and their average; no control files. Not used: the planet left the sample [M, `ls`].
- **Archive folders** `raw/<Planet>/`: NASA Exoplanet Archive spectra tables (`.tbl`), 81 rows in
  `data/published_spectra/manifest.csv`, whose `local_path` column holds paths of another machine [M]. They are
  comparison spectra only: every fit input is our own [M, `planets.py`].
- WASP-39b SOSS and MIRI spectra of the interim fit are in vulcan-retrieval `data/cm24_wasp39b/`; the final fit reads
  our own [M, `planets.py`]; the folder name points to Carter, May et al. 2024 [I].
- **23244472**, BOWIE-ALIGN summary (Ahrer et al. 2026, Kirk et al. 2026): Eureka! and Tiberius spectra at R = 100
  and 400 per detector for seven planets, posteriors; no control files [M, `ls`].
- **7388032**, Rustamkulov et al. 2023, WASP-39b PRISM: Eureka!, Tiberius, FIREFLy and tshirt spectra and normalised
  light curves; no control files. **7709712**, Feinstein et al. 2023, WASP-39b SOSS: six pipelines, a nirHiss
  notebook, no Eureka! [M, old page].
- **22896242**, HD 209458b NIRCam; no file names a paper, the old page's table says Maguire & Ahrer 2026 [I]:
  Eureka! spectroscopic light curves of both filters (the file name says `f332w2`; its range 2.435-4.018 um is
  F322W2) and a morning and evening spectrum; no control files [M, old page].
- **11459715**, Fu et al. 2024 (folder name), HD 189733b NIRCam: spectrum, white light curves, models; the pipeline
  is not stated, so it is not a Eureka! baseline. Later rows of the white-light files change scale, unexplained
  [M, old page].
- **17092001**, Ahrer et al. 2025, KELT-7b G395H: Eureka!, ExoTiC-JEDI and Tiberius products, no control files [M].

### Other modes' public control files (not survey planets)

- **20419021**, Schmidt et al. 2026, KELT-7b SOSS: Eureka! S1-S5; the S4 file is saved in its white-light state, so
  the spectroscopic Stage 4-5 settings of its 238-row spectrum are lost. Nearest public Eureka! SOSS recipe.
- **14193061**, Louie et al. 2025, WASP-17b SOSS: Eureka! S4-S6 only, on Ahsoka Stages 1-3; exoTEDRF and
  transitspectroscopy spectra.
- **10780449** (Welbanks et al. 2024, WASP-107b NIRCam and MIRI, S1-S6 per mode), **12765422** (Murphy et al. 2024,
  WASP-107b F322W2, S1-S3), **10779292** (Beatty et al. 2024, GJ 3470b NIRCam, S1-S6, no products),
  **13787956** (GJ 1214b G395H and MIRI phase curve), **13363863** (L 98-59c G395H, S1-S4 NRS1 only),
  **8360121** (Grant et al. 2023, WASP-17b MIRI, S1-S5 and Stage 5 fit tables), **10525170** (Bell et al. 2024,
  WASP-43b MIRI phase curve). Settings of each: `git show 580ea58^:docs/records/published_records.md`,
  "Inventory of downloaded Zenodo records of JWST transit reductions".
- GitHub, copied into `records/reduction_recipe_notes/public_control_files/`: `TTV_JWST_paper/` (commit
  e628cc3, Eureka! S1-S5 for white light curves of 37 systems; Stage 4 makes one band, no spectrum published) and
  `ERS_NIRCam/` (commit 5c94c42, Ahrer et al. 2023 WASP-39b F322W2, S1-S6) [M, old page].

### Records found online and not downloaded

Contents from each record's page or description only [I].

- 10002089: May et al. 2023, GJ 1132b G395H, Eureka! control files and Stage 3 output, 2.2 GB. A second G395H
  stage-by-stage replica target.
- 14735689: Schmidt et al. 2025, K2-18b, G395H Eureka! files with Stage 3 output and SOSS spectra, 448 MB.
- 15085825: Mukherjee et al. 2026, WASP-94Ab SOSS dataset. Not used: the planet left the sample.
- 16276983: Fu et al. 2025, morning and evening limb spectra of nine planets (WASP-80b SOSS 5924/3 among them).
- 24296970 (GEMS PRISM light curves and spectra) and 7101283 (ERS NIRCam): no control files in their descriptions.
- 13146949, 11168833: eclipse sets. COMPASS G395H: 14720056, 13136894, 18747984, 15742733, 14841601, 19957166,
  10658637. Not opened.

### Old page claims that the disk now contradicts

The pages are `git show 580ea58^:docs/records/literature.md` and `recipe_notes.md` (same folder).

- `literature.md` lists 19356398, 14503925, 18864528, 14779026, 15430203 and 18682265 as "not opened"; all six are
  on disk. Only 15085825 and 16276983 of its list are absent [M, `ls`].
- `recipe_notes.md` says no control file could be downloaded and lists the gaps that follow; the files are on disk
  and the register (`choice_register.csv`) holds their values [M].
- `literature.md` says the visit table swaps the TOI-1130 labels; `all_jwst_visits.csv` now marks 3385/2 and 3385/4
  as transits [M].
- The old page's "Not found" names HAT-P-12b and Kepler-12b; 19356398 and OSF T654A now cover them [M].

## Outside reviews

- Each outside review of this project is kept as its findings, with a verdict and what was done: REAL (it
  changed a rule, a setting or the code), SETTLED (a rule already decides it), WRONG, or OPEN. The review
  texts and their briefs are not kept as pages.
- The texts up to the removal of the pages: `git show 580ea58^:docs/reviews/<page>.md`, with `<page>` one of
  `reduction_reviews`, `retrieval_reviews`, `field_audit_g395`, `field_audit_prism_nircam`,
  `field_audit_soss_miri`.
- VR is the vulcan-retrieval repository. A number here is [I] unless a tracked log is named.

### Outside reviews: reductions

- **The five accepted differences whose cause is open, looked at afresh from the data and papers** [its own numbers; read against ours, no result changes]. No single cause fits all five (time stamps, bin edges, sky under the star and units tested).
  - HAT-P-1b NRS2: agrees that the published Eureka! spectrum is the outlier (+53 against it, -11 +- 21 ppm/um against Tswift, the only independent check). New: the limb-darkening coefficients read off their Figure A2 do not
    follow the difference from channel to channel (0.14 +- 0.11, where 1 would explain it). Still missing: their NRS2 light curves.
  - GJ 3470b F322W2: their limb darkening takes +74 to +38 +- 8 ppm/um on the light curves in use. New: the row-by-row noise step we added makes +14 +- 15 of what is left, so +24 stands as before. Missing: their Pegasus light curves.
  - WASP-96b G395H: agrees that a shift made before plotting is the best lead for the flat offsets: the same figure's other spectrum sits 70.02 ppm off its own table on NRS1. Missing: their Eureka! Stage 6 table or the plot script.
  - WASP-166b NRS1: the free limb-darkening fit's posterior median and the extraction choices make all but 1 to 3 of the 23 ppm/um. REAL and already recorded ("WASP-166b red excess").
  - HD 209458b F444W: the same factor on their errors, 1.17 (F322W2 1.19), a plain scale and not a noise floor; the error bars drawn in their Figure 6 equal their table's. Missing: their light curves and samples.

#### Causes recorded for six visits, checked from the raw evidence

- Answers as received: `records/reduction_checks/cause_reviews/review_*.txt`. Each reviewer recomputed the key numbers.
- WASP-96b, the exoTEDRF clip (`errors_found.md` item 34): REAL, reproduced (-96 and -83 ppm). Our "same in every bin"
  was WRONG; corrected. The paper's Eureka! spectrum lacks the clip's signature: its cause is OPEN.
- HD 189733b F444W, SPARTA's background step: numbers reproduced; "mostly explained" was too strong. A second review
  confirmed a substantial part (56-75 %) through optimal extraction. Kept with that wording.
- HAT-P-12b MIRI, CASCADe's method: "explained" was too strong; now a match. The box-extraction part was later
  withdrawn by a blind test. Since rebuilt with the sky under the trace added: 35 +- 44 ppm of the offset is left ("MIRI pass-bar traces: WASP-80b and HAT-P-12b").
- WASP-107b F444W, a quadratic baseline under a prior: numbers reproduced; the prior width is inferred. Kept as inferred.
- WASP-39b SOSS, box and background order: demonstrated for most of the mean offset, not for the shape. The order 1
  tilt was then traced to the position of the published box (`errors_found.md` item 35); order 2 is OPEN.
- HD 209458b F444W, Stage 1-3 settings: the shift is demonstrated on our fit; it does not survive the paper's orbit,
  trim and free limb darkening (-19.1 ppm), and an error factor of 1.16-1.18 stays in a joint fit. OPEN.
- The three visits left open after the full rerun, asked again without our conclusions (`review_open_*.txt` in the same folder):
  - HAT-P-12b MIRI: favours our deeper spectrum. A straight baseline, their background and the orbit rebuild 226 +- 34 of 254 ppm (CASCADe) and 250 +- 43 of 267 (TEATRO). REAL; agrees with our own test, and the visit is accepted.
  - HAT-P-1b NRS2: the slope is unexplained and the published Eureka! spectrum the likelier outlier; a rebuild with the paper's settings leaves +49 +- 7 ppm/um. REAL. It noted that the flat field was unmeasured: tested since, not the cause.
  - HD 209458b F444W: reproduces the error factor (1.18 on F444W, 1.20 on F322W2) and finds no cause; more independent noise is ruled out by how closely the depths agree. REAL, OPEN.

#### Code cleanup `52c9295..62c20da` (an independent static check against the pushed code)

- Claim: comments, docstrings, format and the split of the driver tests change no result. CONFIRMED for results:
  every production and records Python file has an equal syntax tree (docstrings stripped); `targets.toml`,
  `pyproject.toml` and the YAML templates parse to equal data; the ECF and EPF templates differ in comments only;
  the builder's rendered specs are byte-identical (the changed text sits in headers the renderer drops).
- Not strictly identical: five tests had compound asserts split into single ones (same conditions), test ids and
  collection order changed with the split, and the filled control files carry the new comments. SETTLED.

#### NIRCam, MIRI LRS and NIRISS SOSS recipes (one Claude reviewer, Codex out of credits; no stage rerun)

No must-fix. Scripts and numbers of the review are not kept; the measured numbers below are in "Limitations to
state in the paper" of `extensive_methods.md`.

- NIRCam, noise shared across wavelength (residual correlation r 0.18-0.41 on all ten visits). REAL. Fu et al.
  2024 and Zhang et al. 2025 remove it (a common-mode term per amplifier, row medians of unlit columns); Bell et
  al. 2023 see 6.1 times the photon limit with our Eureka! setup (ours 5.4 on that visit). Stated as a
  limitation. The arm: GJ 3470b F322W2 Stage 5 refit on both grids with Eureka!'s `common_mode` term (the white-light
  residuals, linear `cm1` free in [-10, 10], as Fu et al. 2024) on the frozen `52c9295` code. Depths move by -1.1 ppm
  in the mean and at most 3.9 ppm (0.07 of an error), inside the Stage 5 repeat; the bin errors fall to 0.76
  (science grid) and 0.85 (published grid); neighbouring channels' residual correlation falls from 0.50 to 0.13 and
  0.33 to 0.08; `scatter_mult` 1.51 to 1.14; the pass-bar slope against Beatty et al. 2024 is 8.0 scaled errors in
  both [M, `records/reduction_checks/nircam_common_mode/analyse.log`]. SETTLED: the term moves no depth; not adopted
  (simpler, no rerun; the error excess is now measured and stated, `extensive_methods.md` "Limitations to state in
  the paper"). Not run: Fu et al.'s per-amplifier form.
- NIRCam F322W2, all five slopes against the published spectra positive. REAL, a survey-level systematic traced
  to limb darkening; stated as a limitation.
- Stale lines: the NIRCam group-level 1/f line in "Outside reviews: public code and issue trackers", the
  unmeasured trace terms of the NIRCam table, and "H fits it free" in the SOSS table. REAL; corrected.
- MIRI register rows on EMI and the first group understated the sources. REAL (text). STScI's MIRI time-series
  file (CRDS `jwst_miri_pars-detector1pipeline_0006`) runs `emicorr`, and the WASP-80b record (Zenodo 25105532)
  sets `remove_390hz True` and runs `firstframe`; Welbanks et al. 2024 find very limited impact from the 390 Hz
  removal on WASP-107b MIRI. The rows in `decisions.csv` now say so; the recipe is unchanged. The same STScI file
  skips `firstframe` and `rscd`, as we do.
- MIRI gain: Stage 1 uses CRDS `gain_0042` (about 4.6 e/DN on the slitless rows) against the field's 3.1. OPEN,
  likely small: only the Stage 3 gain is measured (11 ppm rms).
- MIRI pass bar with 20 bins: a reduction that agrees within its errors fails the 2 sigma check 20-56 % of the
  time [E].
- SOSS: `run_DMS.yaml` matches the record but for the 11 per-visit placeholders; residual correlation 0.02-0.04.
  SETTLED.

#### NIRCam settings `skip_srctype` and `maxiters` 20 (commit `33f94db`; one Claude reviewer, Codex out of credits)

- `skip_srctype` is inert while photom and extract_1d stay skipped (jwst `calwebb_spec2.py` runs flat and extract_2d
  before srctype; only photom reads the type; Eureka! never reads it). REAL: holds only with `skip_photom True`.
- Not raising the Stage 3 revision: the code comments said "every change to Stages 1-3", CLAUDE.md "a change that
  alters the output"; Stage 2 headers change. REAL wording conflict: the rule now names the Stage 3 products.
- `maxiters` also sets the inner astropy clip and the column search; the column search finds the same 28 columns
  on HD 189733b F444W at 10, 20 and 1000, and the 8 NIRCam light curves take no further clip. REAL, no change.
- `box_width` 5 is argued from WASP-39b (80.8 s) only; at 2-3 s cadence box 20 smears nothing and box 5 is less
  sensitive. REAL, kept (small either way). A box set as a fixed time is an idea, not adopted (no precedent seen).
- The HD 189733b size (0.17 of an error) took the point's ingress position as its excess. REAL: about 0.06,
  corrected. The bit-for-bit claim held for HD 209458b only. REAL: corrected.

#### Spot windows of WASP-80b and WASP-107b (Codex, sol, high; acted on in this commit)

- The threshold's scatter measured in transit is raised by the spot itself (WASP-80b MIRI 71 against 28 ppm out
  of transit), so one spot was missed. REAL: the rule now uses the out-of-transit scatter in both passes.
- The WASP-80b F444W grism window held only the core of the crossing; the paper locates the spot with F210M.
  REAL: the window now comes from the F210M record.
- WASP-107b and WASP-80b used different seeds and orbits; the overlap code could report a run seen in one curve
  only, or bridge a gap. REAL: one rule, free orbit, true overlaps only (`records/reduction_checks/
  wasp107b_spot_window/`, `wasp80b_spot_window/`).
- The MIRI fleck footprint used the control file's starting contrast. REAL, cross-check only: it now uses the
  paper's 0.970, and the plain footprint (independent of contrast) is the cross-check.

#### Driver with per-detector white-light fits and listed tilt events (code of `c34136a`; acted on in `7ed5379`)

- Screens blind in the first 30 and last 29 integrations (59 of 465 on WASP-39b), within 30 of a listed event,
  to steps under about 800 ppm (median score 4.3 at 300 ppm) and to a listed integration k off (3.3-7.4 for
  k = 1-7) [I]. SETTLED as a stated limit: extensive_methods.md "Tilt events".
- `listed_event_sigma` is recorded but never tested. REAL and open, no todo item (`white_fit.py` `tilt_screen` [M,
code]).
- Healthy visits can stop: red noise (TOI-1130b NRS2 width 6.2, limit 8), gaps, spots, no contact exclusion
  (HAT-P-12b's 4.3 sits 18 min before first contact) [I]. REAL: the screen limits are measured below and
  decided (residual limit 7); no contact exclusion, no todo item.
  - Where the nine reduced visits stand (16 detector spectra, each `orbit.json`) [M]: the trace-width
    screen reads 2.6 to 5.7 sigma away from listed events (limit 8; largest WASP-166b), and the residual
    screen 3.2 to 5.3 sigma (limit 10 then, 7 now; largest TOI-1130b NRS1). No healthy visit is within a factor 1.4 of a
    limit. The one listed event (WASP-39b) reads 11.6 sigma in the NRS1 width and 3.5 in the NRS2 width: on
    NRS2 alone the width screen would not find it.
  - Steps injected into the 16 white light curves [M, `records/reduction_checks/screens/step_injection.py`,
    a log per detector; 60 positions and 7 sizes each, depth and line refitted by linear least squares]. The
    residual screen (limit 10) stops no visit for a step of 400 ppm or less, 0 to 28 % of positions at 600
    ppm, 0 to 88 % at 800 ppm and 52 to 100 % at 1200 ppm. A step that passes moves the white depth by 0.26
    to 0.31 of its size at the median position and by up to 0.59 of it just inside the transit: about 110
    ppm (up to 235) for 400 ppm. At a limit of 7 the screen would stop 0 to 32 % at 400 ppm, 3 to 92 % at 600
    ppm, 50 to 100 % at 800 ppm and 98 to 100 % at 1200 ppm. Verdict: the screen guards against events of
    about 1000 ppm and more (the WASP-39b event is 2900 ppm), not against small ones; a smaller event is
    found only by a paper or by the trace width. Decided: limit 7, now in `white_fit.py`; no
    current visit reads above 5.3, so no product changes. The null run is repeated on each new mode first.
    - The refit is linear with the orbit fixed, so the shares stopped are upper limits: a full fit absorbs
      more of a step.
    - The depth change is the white one. A step common to a detector moves all its bins together, and the
      retrieval's offset per detector takes that; only the part that changes with wavelength biases the
      spectrum. The WASP-39b event's fitted step differs by 11 % between NRS1 and NRS2 (2884 and 2566 ppm).
    - False stops [M, `screen_null.py`, `screen_null.log`]: over 200 surrogates of each light curve's
      residuals with the same power spectrum and no step, none reads above 10, and 2 of 3,200 read above 7
      (0.5 % on NGTS-2b NRS1 and WASP-39b NRS1, 0 on the other 14). The 99th percentile of the largest
      statistic is 4.7 to 6.3. The surrogates are Gaussian and stationary. Only G395 is measured.
- `t_bmjd` lacked `time_offset`; the walker guard could never fire (2000 x k is a multiple of 50); masked points
  read as 0.0; `source` unchecked; a silent default. REAL and fixed: `7ed5379` (`white_fit.py` [M, code]).
- Tests that cannot fail (trend too small, steptime assert repeats the formula, channel pass with an event, guards
  never driven to fail). Tests rewritten in `7ed5379`; whether each case is covered: not recorded.
- One integration removed against the three of Alderson et al. 2023; integration 271 +176/+174 ppm [I]. REAL and
  fixed: `7ed5379` removes 270-272; scatter against the shared orbit 0.10 to 0.19 sigma [M] (notes.md).
- Chain floor 10 guards only gross failure (emcee advises tol 50); ratios 28.9-31.1 white, 37.3-44.7 channels [I].
  REAL and fixed: floor 20 in `7ed5379` (extensive_methods.md "Light curves").

#### Automatic step search on white-light residuals (driver_dev after `2da3c0a`; review saved `cd282fc`)

- Review verdict: not sound as a survey rule. The search was replaced by listed events (`c34136a`; notes.md).
- Noise term is that of means: true SD 0.713 sigma, code 0.577; a score of 10 is 8.10 local sigma [I]. SETTLED:
  the current code calls the score about 1.25 x sigma with empirical limits (`white_fit.py` `WIDTH_SIGMA`,
  `RESIDUAL_SIGMA`).
- Red noise: AR(1) rho 0.6 exceeds 10 in 11.71 % of visits, rho 0.7 in 53.93 % [I]. Not recorded for the current
  screens.
- Exclusions left WASP-96b searchable only at 30-35 of 152; TOI-1130b gaps (891, 1782) excluded [I]. Injected
  jumps of -100 to -500 ppm escaped and biased depths +49 to +169 ppm; -2500 ppm on WASP-96b gave -207 ppm [I].
  REAL: the method failed (notes.md "An automatic step search").
- Steps fitted at TOI-1130b's two gaps moved median depths -104/-3 ppm [I]. REAL, measured on the current
  reductions: no significant step (largest +62 +- 28 ppm, NRS1 white, 1.3 to 2.2 sigma), and the boundaries
  sit at first and last contact, so free steps are close to a change of depth ("Steps at TOI-1130b's
  exposure boundaries"). Decided: no step, limit stated.
- Integration 270 partly affected (+1189/+978 ppm); masking it moved depths +13.3/+10.5 ppm [I]. REAL and fixed:
  three integrations removed (`7ed5379`).
- WASP-39b spectra without the tilt step are 379/347 ppm shallower [I]: evidence that the step matters.
- Zero point-to-point MAD gives NaN or inf. REAL and fixed: `step_sigma` refuses a series with no
  point-to-point scatter, with a test.
- The seed sets only emcee's start positions, not its moves [I]. WRONG: the moves are seeded, and one channel
  repeats bit for bit [M]. A repeat of WASP-15b Stage 5 differed by up to 4.2/5.6 ppm, 0.08 bin errors [M, commit `89779f5`], because its
  inputs were not equal to the last digit ("WASP-15b through the driver again").

#### G395H and G395M recipe (commits `52e4f29`, `bbabd0e`, `966e480`; review saved `a4b6f01`)

- Both Eureka! 1.4 defects are real; on WASP-166b the repaired clip rejects 339 valid pixels at 5 sigma, 2495 at
  3 sigma [I]. SETTLED: both repairs on, `median_thresh` 5 (extensive_methods.md "Two repairs of Eureka! 1.4").
- "Every published Eureka! 1.x reduction ran without the clip" is too categorical (version, astropy, masks).
  REAL and open, no todo item: extensive_methods.md "Two repairs" still says none ran it.
- Clip can reject real profile structure; keep `p7thresh` 60; the two WASP-166b extractions differ by at most
  0.044 bin errors [I]. SETTLED for G395 and, by test, for NIRCam and MIRI; inactive on SOSS
  (records/reduction_recipe_notes/register/outside_choices.csv).
- Column test 15/20 is not the HAT-P-30b paper's count test (Eureka! raises box 20 to 21); proposed 7/21 plus
  static flags within 1 row, expanded 1 column. REAL and fixed: extensive_methods.md "Light curves", driver `11e61d2`;
  WASP-166b bin 2861 +- 49 ppm [M, records/reduction_checks/outlier_bins/column_rule.log].
- One mask for all grids of a visit; flag bins keeping under half their columns. Not recorded.
- S1600A1 is 1.6 arcsec square; the HAT-P-26 candidate could dilute depths 26-28 % [I, illustrative]. SETTLED:
  no correction, a stated limit (methods.md "Limitations"; extensive_methods.md "Notes on single visits").
- `isplots_S5 1` makes no binning plot and the driver computes no binning ratio. REAL: no code in
  code/reduction_pipeline/ computes beta [M, grep]. Sorted into a note: the ratio is listed by the record
  script for every fitted bin ("Correlated noise in the science-bin light curves"), and
  extensive_methods.md "Light curves" says so. No driver step.
- Inflate errors by the median beta and stop above 1.5 (WASP-166b 1.67 would stop). SETTLED: listed only
  (extensive_methods.md "Light curves", correlated noise).
- Settings unlike every BOWIE-ALIGN file (ywindow, slit, `ignore_low`, `minmu`, clips, chains, ...). SETTLED by
  the baseline rule (extensive_methods.md "Published control files").
- `lsq_first` comes from Kirk et al. 2025 section 3.2.2, not the HAT-P-30b paper. Not recorded.
- Revision 2 spanned two recipes (`52e4f29`, `bbabd0e`). Overtaken by revisions 3 and 4; no settings fingerprint.
- Old `.done` markers skip the revision check. REAL and open, not planned.
- A raw rerun left old Stage 5 output. REAL and fixed: `bb85740` (set-aside on every pass; confirmed by the
  review of the fix commits).
- "Every published file agrees" is too strong: one window ends at 2042 [I]. REAL and open, no todo item.
- Detector offsets and slope carry no limit (Claringbold et al. 2026 report a 100 ppm slope difference). REAL and
  fixed: the slope limit (3 scaled errors) is the pass bar's fourth check.
- Fixed white-light geometry: separate against shared moved WASP-39b 0.36 sigma median, 0.72 max [M]. REAL,
  settled since ("Robustness of every fitted spectrum to our own choices"; `4a94368`).
- Trace position and width baseline moved one WASP-166b channel 0.46 sigma [I]. SETTLED: not adopted (notes.md).
- Limb darkening on non-contiguous grids (TOI-1130b edge gaps up to 0.002845 um) [I]. REAL and fixed: every bin's
  band is its own (`repair_ld_bands`; "Eureka! 1.4's limb-darkening bands, repaired"); up to 4.7 ppm on the
  WASP-39b SOSS comparison grid [M].

#### Cosmic-ray step and one rule for the survey (review saved `1c87d47`)

- The clipping limit holds in jwst 2.0.1 (stcal 1.22.0) and jwst 1.12.2 (stcal 1.4.4) [I]; same numbers as
  records/reduction_checks/baseline_w15/sigclip_limit.log [M]. REAL: errors_found.md item 8; avoided in ours by the threshold.
- Recommended a custom Stage 1 (group differences, 200-integration running median, 10 sigma MAD). SETTLED, not
  adopted: the released step at threshold 6 (extensive_methods.md "Reduction"; "What the published errors do to our spectra", item 8).
- Current stcal pools integrations even in two-point mode, so flags change with the file cut [I]. SETTLED by
  measurement: four cuts give mean depths within 1.6 ppm and bins within 0.06 sigma with the repairs on [M,
  records/reduction_checks/baseline_w15/recut_compare.log, recut_repair_arm.log].
- Decisive test with injected charge steps and 3-6 group truncations. Not recorded (the re-cut ran; no injection).

#### Limb-darkening grid change (independent review of the study in `records/reduction_checks/ld_grids/`)

Verdict: sound with changes; the study's arithmetic is right (5 visit-modes recomputed by a separate route agree
to 0.1 ppm). Its scripts and logs are in `records/reduction_checks/ld_grids/review/`.

- The MPS-ATLAS files have no row between 10.02 and 20 um, so MIRI bins past 10 um get the 10.02 um
  coefficients, and the study's range guard does not see it [M]. REAL: recorded in "Reduction checks: results";
  the fit range ends at 10 um. The driver now refuses a bin with no model row within 0.025 um of its centre.
- The nearest node is a knife-edge for WASP-80 and costs up to 40 ppm (0.85 bin errors) there; interpolation
  removes it, and Eureka! 1.4 has no setting for it [M]. REAL: the maintainer decided to interpolate, with
  ExoTiC-LD's own `trilinear` setting; done: `prefetch_ld.py` writes the host's interpolated model.
- "Removes the largest term measured" holds only against MPS-ATLAS set 1 itself: the spread between stellar
  models at the cool end is as large as the node error [M]. REAL: the entry in "Reduction checks: results" says
  what the measure does not see. For the hosts that Stagger covers well the switch is a 10-20 ppm change of
  model, not a measured improvement.
- The Kurucz outlier (+138 ppm interpolated, +9 at the nearest node, WASP-80b F322W2) is the grid, not the code:
  its 8 surrounding nodes give +9 to +393 ppm, and the nearest node is a cancellation [M]. SETTLED: Kurucz is
  not used.
- Set 1 or set 2: at most 17 ppm in mean and 22 ppm in tilt between them; set 1 is ExoTiC-LD's default and is
  used in Grant et al. 2023, Ahrer et al. 2025 and Holmberg et al. 2026 [I, the saved texts]. The physical
  difference between the sets was not read from the grid paper. OPEN: read it before the paper states it.
- Published fits that free the coefficients need offsets from any grid, of differing sign (Holmberg et al.
  2026, Heinke et al. 2026, Schmidt et al. 2026) [I]. SETTLED: limb darkening stays fixed, its size stated
  (`extensive_methods.md`, limb-darkening grid systematic); the rule
  that a paper's differing choice is run once covers a free-coefficient run per mode.
- Eureka! compares angstroms with microns at `generate_LD.py:111-112` and `:132-133`, so it always uses its
  extended throughput for F444W and G395H; a G395M bin wholly below 2.87 um raises for any grid [M, code read by
  the review; not re-read]. Not recorded elsewhere; it changes no survey bin.

#### Limb-darkening rule (review saved `480ec6d`)

- Recommended u1 fixed, u2 free (moderate confidence). SETTLED: both fixed (extensive_methods.md "Light curves").
- Measure the SO2 band against its continuum. REAL and fixed: -1.9 ppm, 0.06 sigma [M,
  records/reduction_checks/baseline_w15/limb_step.log].
- Test `minmu` 0.1 against 0.2 through the full fit; record the nearest Stagger point. Not recorded.

#### MIRI pilot: jump step, first group and the blue bins (no review file saved)

- Jump step. The review recommends clipping across integrations for every MIRI visit (high confidence), at
  the baseline's threshold 7 (medium). Its evidence, run again here: in the two-point run, 81.6 % of the
  trace pixels from 5 to 7 um carry a jump flag, against 6.8 % from 7 to 10 um and 1.0 % past 10 um, and 7
  blue rows are flagged in every integration [M, `records/reduction_checks/baseline_miri/pilot_w39/logs/
  jump_blue_check.log`]. Cosmic rays cannot do that, so two-point splits most blue ramps on a detector
  response. Dyrek et al. 2024 (arXiv:2403.00676) are cited for false early-group flags on bright pixels;
  Bouwman et al. 2023 (arXiv:2211.16123), Valentine et al. 2024 (arXiv:2410.08148) and Inglis et al. 2024
  (arXiv:2409.11395) for thresholds of 5, 15 and 16 [I: the papers exist, their content is not checked].
  REAL: adopted (`extensive_methods.md` "Where a setting comes from").
- First group. The review keeps the first group and drops the last (medium and high confidence), from the
  baseline, Morrison et al. 2023 (arXiv:2308.16327) and the STScI guidance for time series [I]. Against it:
  the WASP-80b paper drops both, and one HD 209458b reduction preferred both dropped [I]. WASP-39b has 100
  groups [M, file header]; HD 209458b has 7. REAL: adopted, and listed as not clear cut.
- The two choices overlap and are not the same: after their means are removed they change the 20 bins by
  46 and 48 ppm rms, with a correlation of 0.69 [I, the review's count from the fit tables]. The arm with
  clipping and the first group dropped, from raw data on the frozen `52c9295` code, against production: +10.7 ppm
  in the mean, 28.6 ppm rms (0.17 errors), at most +67 ppm (8.875 um; 0.35 errors at 5.125 and 8.375 um); it passes
  the bar (median 0.497, error ratio 0.845, slope 1.61). A rerun of the production recipe from the same raw data is
  byte-identical to production (spectrum, white-light fit, pass bar), so the repeat floor is zero and the whole
  change is the first group [M, `records/reduction_checks/baseline_miri/first_group_arm/`]. SUPERSEDED: the first
  group is dropped since the full rerun ("MIRI: one settling rule, trace terms and extraction width"); the change is under a third of an error bar in every bin.
- Core count of the jump step with clipping across integrations: on WASP-39b MIRI LRS seg001 and seg005 (198
  integrations x 100 groups), 1 against 12 cores gives bit-identical group flags (93,323 and 26,158 flagged samples)
  [M, `core_test/` in `scratch/miri_tests.tar.zst`, numbers kept here]. stcal 1.22.0 warns that clipping "may be inaccurate for
  unevenly sampled ramps" on this visit; its condition seems to fire whenever clipping is on [I, not checked].
- The blue bins. The review finds the elimination incomplete and accepts the pilot provisionally (medium).
  - The record does not mask the first integration of a segment in its spectral light curves; removing
    those points changes the five bins by 1 to 3 ppm [I, the review's refit]. REAL: the pilot's report was
    wrong on this point, and the notes entry does not repeat it.
  - A constant fitted to ours minus the record's light curves is -34 ppm; after it the median is 0.19 and
    the largest 0.61 sigma [I].
  - The "largest" column of the pilot's logs gives the bin with the largest difference in ppm, with that
    bin's value in error units; it is not the largest in error units [M, `scripts/compare_fit.py`]. REAL:
    stated in the notes entry.
- Template. The review agrees with the gain file of Stage 1, no trace terms (it reproduced the BIC
  differences), the bad-row rule turned to detector rows, and least squares at 1e-8. It asks that the
  neighbour rows be tested apart: rows 351-353 are half of the native 6.75-7 um bin. TESTED: "MIRI neighbour rows of
  the static-flag rule".
- Not clear cut, by the review: the first group, threshold 6 against 7, no trace terms for every visit, the
  neighbour rows, the blue slope.

#### Limb darkening in the driver (independent review of the change; no review file saved)

- The interpolation, the file's layout, the refusal of a host the grid does not bracket, the fixed
  coefficients in Stage 5, the throughput extension on the custom route, and no raise of the Stage 3
  revision: all correct (high confidence). SETTLED.
- ExoTiC-LD's integration on the model's coarse rows is a numerical issue, and the review's sizes match ours
  [M]. It first recommended interpolating the rows in wavelength before any refit. REAL as an issue; that fix
  was tested against a known answer and NOT ADOPTED: it is worse in the SO2 band ("Limb darkening: model rows
  per band"). After the test the review recommended ExoTiC-LD's integration unchanged for G395, with a
  coverage guard (medium-high confidence). Done: the guard is `check_ld_rows` in `reduce.py`. Superseded later:
  every band is integrated whole, each row held over its interval ("Limb darkening: model rows per band on the
  SOSS and MIRI LRS bins").
- The review reran the test with wavelength-weighted averages, corrected interval edges, the throughput
  extension and a fitted baseline, over 596 channels: rms 1.63 (A), 1.02 (B), 0.88 ppm (C); largest 19.0,
  8.4, 8.7; largest in the SO2 band 3.48, 5.81, 2.45 [I, the review's numbers]. SETTLED: same ranking.
- A restart of the queue skips every finished visit. REAL: the `.done` markers are deleted for the refit.
- Tests asked for: the comparison with ExoTiC-LD's public trilinear route (added); a test of the Stage 4
  model step end to end and one on sparse rows (not added: the step ran once on a copied tree); the model
  file's origin saved with each reduction (not done). OPEN, small, not planned.
- Narrow NIRCam bins: A and B differ by up to 32.8 ppm on WASP-80b, 10.5 on NGTS-2b and 12.9 ppm on WASP-94Ab
  [I, the review's numbers, not rerun]. REAL in size, measured for the NIRCam visits: on WASP-80b's own model A
  minus B is at most 29.2 ppm on its published F322W2 bins and 7.1 ppm on the science bins; against a known
  answer A's largest error there is 20.6 ppm and B's 15.0 ("Limb darkening: model rows per band on the NIRCam
  bins"). A was kept then; the whole-band integration (C) replaced it.
- If held intervals (C) were ever used: widths 100 A below 3.2 um, 200 A to 6.4 um, 400 A to 10.02 um, and
  no interpolation across 10.02 to 20 um [I]. Used since, in the whole-band integration, with no row used past
  10.04 um.

#### Whole-band limb-darkening integration (independent review of the change; scripts in the record)

- The integration is right: on eight real bins (SOSS, G395H and MIRI LRS, across the 1.0 and 6.4 um spacing
  changes) the driver's I(mu) equals a 10^6-point brute-force integral of the rows held over the same intervals
  to 7e-9, and its coefficients to 7e-8 (1.7e-6 and 2e-6 when the brute force takes midpoint edges) [M,
  `records/reduction_checks/ld_band_soss_miri/step_repair/review_brute.py`, `logs/review_brute.log`]. SETTLED.
- The SOSS remainder against Stagger depends on how Stagger is averaged to the rows: 17.02 ppm with sample means
  (the record's), 16.75 ppm with integral means [M, `review_stagger_spot.py`]. REAL, small: the limitation is
  stated as about 17 ppm.
- No test showed that Stage 4 applies the repair: deleting the call passed every test. REAL; fixed by
  `test_stage4_runs_eureka_with_both_limb_darkening_repairs`.

#### Raw-ramp injection tool and test design (no review file saved)

- The injection is right in implementation (high confidence): one pixel followed by hand from the table to
  the written ramp matches the file; the approximations (white radius for every channel, mid-point times, the
  polynomial's zero point) are under 0.3 ppm at +200 ppm and under 4 ppm at +1 % [I, the review's numbers].
  SETTLED.
- The test measures a response, not an absolute spectrum: an additive bias cancels, and a 1 % dilution passes
  at +200 ppm. REAL: stated in the entry, and a flat +1000 ppm variant is added to the plan.
- The launchers stop at Stage 5 and write no spectrum and no comparison. REAL: the spectrum is exported with
  the driver's `write_science` and compared by `compare_injection.py`, both from the launcher (`run_full.sh`).
- Refit the injected run with the unchanged run's orbit as well, to separate the orbit's part. REAL: the
  launcher has the mode (`origorbit`), and it ran ("Injection into the raw ramps").
- The statistic: bin means of the table ignore masked columns and flux weights (up to 2.9 ppm); the two
  feature bands overlap, so the features should be fitted jointly with a line; the printed "rms" is a
  standard deviation [I, the review's numbers]. REAL, done: the expected change is weighted by the extracted
  flux without the masked columns, and offset, slope and features are fitted together (`compare_injection.py`;
  `known_answer.py` shows the fit can fail).
- The resume launcher checks little (one detector, no check of the variant or of the segments), and neither
  launcher clears old markers. REAL, small, done: one launcher, which clears its markers at the start.

#### Four open points of the reductions (asked after the six passed visits; no review file saved)

- WASP-166b red excess. The review assigns it to neither reduction (low confidence) and suspects an additive
  residual such as the background. Its three checks, run again here:
  - the worst red bin (4.966 um, +152 ppm) has 5 of its 10 columns in our static-flag mask; red bins with no
    masked column still read +20.9 +- 3.8 ppm (28 bins) against +6.8 +- 1.5 ppm in the blue (81 bins) [M,
    `records/reduction_checks/baseline_w166/mask_check.log`]. REAL: the excess is not one bin;
  - today's archive rate files are jwst 3.0.0 under jwst_1584.pmap [M, the six file headers]; Mayo et al. 2025
    used the files of jwst 1.13.3. REAL: the earlier "+4.8 ppm from our Stage 1" compares two present-day
    calibrations and does not test the published one ("WASP-166b replicas");
  - a 3 sigma clip in a 5-point box changes the red mean by +0.8 ppm [I, the review's number, not rerun].
  SETTLED: the archive rate files went through both recipes with one fit, and the excess is the sum of
  stated choices ("WASP-166b red excess: four arms").
- Limb darkening. The review recommends normal priors around interpolated model values, with white-light
  geometry and limb darkening fitted together (medium confidence), and cites Gapp et al. 2025
  (arXiv:2506.02199), Sing et al. 2026 (arXiv:2609.00263) and Coulombe et al. 2024 (arXiv:2409.03812); the
  three exist [M, titles read], and what they say is not checked against the review. It also said
  `errors_found.md` item 17 rested on one noise draw a channel and on a comparison with least squares, not
  with the truth. REAL and done: the 200-draw test with correlated residuals and both truths ("Limb-darkening
  rule test"); item 17 now rests on it. SETTLED: the maintainer keeps fixed coefficients; the test shows the
  prior changes a constant only.
- Injection through the full pipeline. Inject into the raw ramps, differentially (keep the real transit and
  add a known depth change), on WASP-166b and WASP-15b: a flat +200 ppm, and a slope of 50 ppm/um with features
  of 75 ppm at 4.05 um and 150 ppm at 4.3 um; pass when the mean and the feature contrasts return within 10 ppm
  and the slope within 5 ppm/um (high confidence). REAL and done ("Injection into the raw ramps").
- Slope test. The review reproduced the ten slopes (WASP-166b +21.9 with errors 10.8 independent, 3.9 scaled
  and 3.8 by a heteroscedastic estimate; WASP-15b NRS2 -53.1 with 46.0, 15.5 and 18.4 ppm/um) and recommends
  keeping the bar and adding a 3 sigma scaled-slope trigger that starts an investigation and rejects nothing
  (high confidence). REAL and acted on: the slope is a fourth check of the bar, and by the maintainer's
  decision a visit over 3 scaled errors is held, not passed.
- Review of the slope check's code before it landed. Must-fix, all acted on: a difference with no scatter gave
  0/0 (now refused); an infinite, zero or non-finite error could pass (now refused, with the bin named); a
  comparison judged before the slope check was still accepted (the spec builder now refuses a `compare.json`
  that lacks any of the four checks, and a test ties its list to the driver's). Should-fix, acted on: the
  limit is described as three estimated errors, and the test has a negative slope and a numerical check of
  the error. Its simulation [M, the review's own, not rerun here]: with independent errors 0.57 % of flat
  comparisons exceed 3; with a correlation of 0.3 between neighbouring bins 3.6 %; with 0.5, 10 %. The 17
  detector fits have lag-one correlations of -0.21 to +0.17. It also names the limb-darkening bands that
  Eureka! builds from successive lower edges where published bins have gaps (TOI-1130b NRS2, up to 0.0028
  um): SETTLED, already measured at 0.43 ppm at most ("Eureka! 1.4's limb-darkening bands, repaired").

#### Bin-width test at the detector's own resolution (script of `56b3fbd`; no review file saved)

The review refitted all 5,742 columns and 176 direct light curves and reproduced every table entry [I].

- The printed "rms" was a standard deviation. REAL, fixed: a true root mean square.
- The clip wrapper could drop a mask that was already set. REAL, fixed; no result changed (the only partly
  masked column samples were not finite, and those are masked again).
- Agreement of the flux-weighted arm is partly by construction. REAL: stated in the script and in "Bin width".
- "No change of limb darkening inside a bin" was too strong: the stellar model has 1 to 4 rows per science
  bin. REAL: the claim is removed; the band integration has its own known-answer test.
- Separate the clip from the order of the steps with one shared mask. REAL, done: a third arm; the largest
  differences fall to under 0.03 of a bin error [M, our rerun].
- The errors are conditional on independent points; a robust slope error for HAT-P-12b is about 2.8 ppm/um
  [I]. REAL: stated; no trend either way.
- Least squares is not the production sampler on single columns. REAL: stated as a limit.
- Missing checks: fit success, one file per pattern, equal times, a rebuild tolerance, more digits. REAL, done.

#### Driver brought to the WASP-15b baseline (commits `20c397e`-`cecce67`; acted on in `bb85740`)

- Trace filter `nearest` let an edge pixel vote for itself. REAL and fixed: `bb85740` (`mode="mirror"`,
  `reduce.py`; a test fails with `nearest`).
- Revision check could certify old fits. REAL and fixed: `bb85740` (older light curves or orbit refused;
  revision 4). Remaining gaps: next review.
- Column experiment used another trace estimator; check WASP-166b columns 1095-1096 under the new code. REAL,
  settled since: the bin reads 2861 +- 49 ppm (`outlier_bins/column_rule.log`).
- Empty-bin guard rounded edges differently from Eureka!. REAL and fixed: `bb85740`.
- WASP-15b stellar numbers (6300 K, 4.35 against 6371 K, 4.18) select another Stagger point [I]. REAL, measured
  -7 ppm with u2 fixed [M, records/reduction_checks/baseline_w15/stellar_step.log]; Archive values kept.
- Stage 3 record without `masked_columns` passed. REAL and fixed: `bb85740`.
- A visit with no integration masked every column. REAL and fixed: `static_dq_columns` raises (`reduce.py`).
- RECIPE_USED nits (bin count, 5.205 um edge, `p5thresh`, queue list, "rolling median"). REAL and fixed in the
  settings page and `bb85740`.
- Stage 3 `p3thresh` acts at `bg_deg` 0 but was tested at -1. SETTLED: both detectors take the NRS1 file's pair
  (`bg_deg` 0, `p3thresh` 5), a published setting (extensive_methods.md "Where a setting comes from").

#### Four fix commits (`bb85740`, `bfaaf9d`, `7139760`, `c671a0e`; review saved `6a1e3e8`)

- `ncpu` sets jump-step row slices: a synthetic row-wide jump flags 0 or 384 pixels at 32 or 18 slices [I];
  WASP-15b NRS1 identical at both [M]. REAL in stcal 1.22.0, no effect on NIRSpec or NIRCam: JUMP flags
  bit-identical at 1 against 2-64 processes on WASP-166b NRS1 seg004 (120 and 76 integrations) and HD 189733b
  F322W2 seg004 (742 and 76), rateints identical at 1 against 18 [M, `records/reduction_checks/jump_core_count/`].
  The slice-wide rule needs a row all JUMP or DO_NOT_USE; the reference columns have gain 0 in the jump step and
  are never flagged (peak row fraction 0.053). MIRI LRS: measured later, the flags are the same at 1 and
  12 cores (`records/reduction_checks/jump_core_count/`).
- A failed detector lookup reaches the raw-file delete. REAL and open, not planned.
- `.done` skips the revision check; a second launch clears the first one's claims. REAL and open, not planned.
- `.downloaded` is touched before `.staged`, so a lane can start Stage 1 without raw files. REAL, fixed (`2c0f53d`).
- Provenance: `stage3_is_current` ignores target, detector and inputs; the spectrum file's time is not checked; a
  swapped bin file relabels depths; compare.py can overwrite CSVs before failing. REAL and open, not planned.
- Limb-darkening band of a comparison bin 7.8 % too wide (TOI-1130b), at most 0.02/0.43 ppm [I]. REAL and fixed:
  "Eureka! 1.4's limb-darkening bands, repaired".
- Edge join moves an edge by at most 1e-6 um (about 0.0015 pixel) and can hide a gap near 2e-6 um [I]; no column
  moved on WASP-15b at revision 4 [M]. Checking the other wavelength solutions: not recorded.
- The edge-join test passes with the join removed. REAL and fixed: its grid now misses the shared edge by one
  rounding step, and the test fails with the join removed.
- A NaN chain statistic passes the floor. REAL and fixed: `chain_over_tau` refuses a ratio that is not finite.
- WASP-94Ab: predicted midpoint 9.7 min early, since the Archive pairs an older period with a newer epoch (that
  epoch's own period is 3.9502001 d); its stellar inputs select log g 4.5 against 4.0 [I]. Not recorded.
- NGTS-2b: predicted midpoint 35.4 min late; both midpoints pass the start-time guard [I]. Not recorded.
- Tiberius is a fair cross-pipeline known answer for NGTS-2b, not an exact reproduction of Eureka!. On the
  archived R = 100 spectra, ExoTiC-JEDI minus Tiberius is +5.7 / +17.7 ppm (NRS1/NRS2), median residual 0.215 /
  0.226 sigma, error ratio 1.049 / 1.008; WASP-94Ab Eureka! against Tiberius 0.169 / 0.154 sigma [I]. Expect
  pipeline offsets of tens of ppm; no case for a looser bar. SETTLED: NGTS-2b is compared with the Tiberius
  spectrum (`extensive_methods.md` "Where a setting comes from").

#### Visit-audit settings batch (`d642ff6..4383f7e`; no review file saved)

- TOI-1130b SOSS order 2 (one published bin) would stop at Stage 4: Eureka!'s `wave_input` reader fails on a
  one-row file. REAL and fixed in `c503669`: a `not_compared` detector runs no published-grid Stage 4-5.
- The spec builder accepted an uncompared detector's file. REAL and fixed in `c503669`: `compare.json` names the
  file under `not_compared` and the builder refuses it.
- `removed_integrations` past the light curve's end clipped fewer integrations, silently. REAL and fixed in
  `c503669`: refused in `render_s5`.
- TOI-1130b: one removed integration at the kink is our choice, not the paper's; the white-light statistic peaks
  (3.1) at integration 237, near the UTC reading (240). REAL, documented; the step's integration stays 217,
  marked provisional in `targets.toml`.
- The tilt test passed with the step origin taken from the start trim alone. REAL and fixed: a removed range
  that meets the trim is now a test case, and fails under that change.
- Stale docs (visit-table references of HD 189733b and WASP-80b F322W2, white-light band and SOSS bins rows,
  tilt-origin wording, a fixed bug still listed open, todo item 1). REAL and fixed in `c503669` and `ef41ae0`.
- Verified by the review: tilt timing through Eureka!'s clip and step model, both spot windows and the Welbanks
  clip against their records, HAT-P-1b's values, the four MIRI pins, GJ 3470b's rows 130-140 outside the Stage 3
  crop, and the F444W band cut.

#### SOSS patch (SUBSTRIP96, published masks, limb-darkening bands; `cf32f25`)

- Real and fixed: rebase onto the release guard; a mask could remove a published bin from the pass bar unnoticed
  (compare.py now refuses it unless `pass_bar_excluded_um` lists it with a source); a grid of 0 or 1 bins after the
  mask (refused); test coverage of a repo-relative background path and of both grids and the white light through
  Stage 4.
- Settled: SOSS `stage3_revision` stayed 1 then (a SUBSTRIP256 visit renders byte-identical files); it is 2 since the wavelength
  repair. The maintainer decided:
  a partly masked bin keeps its other columns; WASP-39b follows Carter et al.'s record (since widened by columns 841-846 near 2 um, decided); WASP-166b keeps our recipe
  where Mayo et al. differ; the two WASP-96b R=300 reference bins the zeroth-order mask covers leave its pass bar.
- Recorded, not changed: the MAD outlier test runs before `mask_columns` (measured: `errors_found.md` item 26);
  exoTEDRF's first-pass white light sums every column; a partly masked bin keeps its whole-bin limb darkening.
- Done: the masked detector columns are confirmed on the products (`f942843`,
  `records/reduction_checks/masked_columns/check_masks.log`, all pass).

#### Third bug hunt: products, settings, Stage 4, SOSS, test strength, spec inputs (six Claude reviewers)

- Products against settings: stale flat-layout channel control files tracked, the live ones ignored; one `uncal`
  link tracked; white-fit control folders of the unused ramp tag; WASP-80b MIRI's white fit at 6000 steps after
  the visit moved to 12000; TOI-1130b SOSS's flat sampler record. REAL, fixed (both visits
  refitted). WASP-80b MIRI at 12000 white-fit steps (`2d010fd`): depths move by at most 5 ppm (0.08 errors), the
  bar is unchanged (median 0.639, 6.20 um at -2.21), so its two accepted rows now name that commit.
  WASP-127b's old products: SETTLED (a dropped planet; the builder refuses them). WASP-96b SOSS had no
  comparison: REAL, its Stage 5 had stopped part-way; rerun (`079f972`), both orders pass.
- Settings against sources: every period, epoch, duration, geometry and host value matches its table and paper.
  WASP-39b SOSS's baseline window ran about 5 min into ingress (catalogue epoch 21.2 min late). REAL, fixed and
  rerun. WASP-94Ab's a/R* and T14 come from different papers. SETTLED (a dropped planet). The methods.md
  eccentricity sentence missed HAT-P-26b and HAT-P-30b and two planets' bias. REAL, measured and corrected.
- Stage 4: bin membership in float64 against Eureka!'s float32. REAL, fixed (no product changed). Bins, masks,
  limb-darkening coefficients (bit for bit on 24 visit-grid pairs) and host rows reproduce.
- SOSS: two stale HAT-P-12b numbers in `extensive_methods.md` (REAL, corrected); the start trim acts at Stages 4-5
  only (REAL, stated). Template, baseline, time axis, orders and masks check out.
- Test strength: 49 driver guards and 9 of 10 builder guards survive a mutation that disables them. REAL: tests
  for the guards that protect products on disk added (`3fcb2f9`, `f13d90e`: driver 106 tests, builder 28), each
  shown to fail with its guard turned off; the config guards stay untested (one bad table each, low).
- Spec inputs: published SOSS and MIRI spectra were used where ours pass. REAL: every case now reads our own;
  WASP-107b and GJ 3470b have cases. The builder took a file without checking its detector was judged (REAL,
  fixed), read MUSCLES files from another repository's scratch (REAL, fixed), and the committed specs are older
  than the products (REAL: all 15 rebuilt, vulcan-retrieval `07591fb` and `649e0d2`).

#### Fresh search for problems in the 33 reductions (one independent reviewer; its scripts not kept)

- No large unnoticed error found. Its four findings, with our own check:
- WASP-107b NRS1: detector column 850 (2.912 um) reads 22,958 +- 242 ppm against about 20,800 around it and lifts the 2.918 um bin by 46 ppm (1.3 errors). REAL, small: on the raw ramps we get 22,414 +- 329 against 20,950, in both halves of the
  ramp, with normal light and noise. No other visit shows it there. Left in: masking one column by its depth would be a new rule.
- Columns inside a bin scatter by more than their errors, so the bin errors are too small by about 10 % on WASP-166b G395M and 7 % on WASP-107b NRS1. REAL, small: we get 8 and 3 %, and nothing above 3 % on the other near-infrared detectors, where the
  added column error covers it. MIRI's rows scatter 2 to 3 times their errors, but neighbours cancel (correlation -0.4 to -0.55), and means of six rows have 0.5 to 1.4 times the white-noise variance, so its bins are not affected.
- MIRI bin errors from the Gaussian process are uneven (WASP-107b 182 ppm at 5.88 um beside 57 and 50). REAL, on the safe side. SETTLED: one process a channel is the rule.
- Baselines. REAL, reproduced by running its script again: HD 209458b F322W2 prefers a curved baseline (chi-square 446 lower over 47 bins, 18 of them by BIC), which lowers its level by 41 +- 2 ppm and F444W's by 43 +- 4 and raises MIRI's by 33 +- 11, so about 75 ppm of the
  step between its MIRI and NIRCam hangs on the straight one. Shape changes by 1.6 bin errors rms, 3.5 at most (3.10 um). F322W2 levels also fall on WASP-80b (54 +- 8) and WASP-39b (140 +- 13), and WASP-107b F444W tilts by +132 +- 39 ppm/um. SETTLED: the straight baseline is the
  decided rule, the free offsets take the levels; the shape on HD 209458b F322W2 is a caveat.

### Outside reviews: retrieval

#### Referee report on the survey priors, with its evidence ledger (on the specs of that time)

- C/O log-uniform (prior median 0.13). REAL and fixed: uniform (methods.md table; VR notes "The survey model after
  the prior review").
- C/O top 0.70 cuts published tails (0.61-0.62; WASP-94Ab 0.75 +- 0.46) [I]. SETTLED: edge kept (methods.md
  table, "the edges are ours"). Reporting pile-up at the C/O and Kzz edges: covered, each run's
  certificate lists the posterior weight in every tenth of each prior (its `conditioning` block; on the saved
  WASP-39b run lnKzz has 0.01 in the lowest tenth and 0.00 in the highest) [M].
- log10 kappa_IR top 2 mostly rejected by the T-P window: 40-64 % of draws valid, 52-81 % with top 0.5 [I]. REAL
  and fixed in part: top now 1 (methods.md table).
- Spot term on G395-only F-star planets. REAL and fixed: no spot term in the main fit (methods.md "Starspots").
- H- by a wavelength rule alone. REAL and fixed: no H-, WASP-17b out (methods.md "Cuts").
- n_live 1000 untested at 16-18 dimensions (17-D stand-in: 0 of 4 seeds found the second mode) [I]. SETTLED:
  dimensions cut; a peak under 1 % of a prior width is missed at 1000, 2000 and 3000 alike [M]
  (extensive_methods.md "Sampler and warm starts").
- No cloud fraction; fixed mass (mass errors 17 %, 12 %, 11 %); no error inflation. SETTLED:
  extensive_methods.md "Decided, not reopened"; chi-square by instrument is reported (methods.md "Reporting").
- The 1.02 um cut needs a reason. Partly recorded: extensive_methods.md "Building the fit input" argues only
  against 1.6 um.
- Two generations of run files. REAL and fixed: all 15 specs are rebuilt (vulcan-retrieval `649e0d2`).

#### The fixed mass after the sensitivity test (no review file saved)

Asked with the test's report, logs and scripts, and the four choices: fixed, sampled in the radiative
transfer, sampled everywhere, or other.

- The test is sound as a local sensitivity test; four headline numbers were checked against the logs (high
  confidence). REAL, and three corrections: the "everything refit" chi-square with the box prior includes the
  prior's own penalty (1.57 without it, against 1.76) [I, the review's number]; two HD 189733b cloud-slope
  steps lie outside the prior's ceiling, which changes the S/O shift by under 0.001 posterior sd [I, the
  review's claim]; the 1 % solver-noise figure is not established, since a small step also has a real
  response. None changes a conclusion.
- By the criterion the fixed mass fails on WASP-39b (high confidence) and passes on HD 189733b (medium). The
  review measured it as a noise-weighted spectral change: a 1 sigma mass error gives 2.3 to 6.7 against 2.3
  for a typical chemical and thermal excursion on WASP-39b, and 1.2 to 1.3 against 2.2 to 2.3 on HD 189733b
  [I, the review's numbers, from the saved Jacobians]. HAT-P-26b and NGTS-2b are "at risk" (low confidence).
- The chemistry's gravity moving SO2 is credible: gravity sets the layer thickness, the UV attenuation and the
  mixing time. Peak SO2 at -0.25, 0 and +0.25 sigma of mass is 59, 43 and 31 ppm [I, the review's reading of
  the saved columns]. One row shows the mechanism, not its typical size (medium confidence).
- It recommends sampling the mass everywhere (chemistry, T-P and radiative transfer) for all 13 planets, with
  a normal prior in physical mass (medium confidence), and says the case for leaving the fixed mass is
  stronger than the case for everywhere over radiative transfer only. It would accept radiative transfer only
  if paired fits on the three planets with the largest mass errors moved the S/O median by under 0.1
  posterior sd and its width by under 5 %.
- It advises against the mass-marginalised reweight before deciding (high confidence): it tests only fixed
  against radiative transfer only, and the WASP-39b posterior already fails its cold check.
- DECIDED: the mass is sampled everywhere, with the published error as a normal prior.

#### A starspot term for every planet? (review saved `27bde0c`)

- Recommends no term in the main fit plus a sensitivity fit per planet. SETTLED: no term in the main fit, and the
  sensitivity fit dropped by the maintainer (methods.md "Starspots").
- Proposed form (covering fraction per visit, T_spot = 0.418 Teff + 1620 K, half-normal 0.03 cut at 0.20), its
  injection acceptance, residual estimates for HAT-P-1b and WASP-80b, and HD 189733b's visit monitoring: SETTLED,
  not needed once the sensitivity fit was dropped.

#### Cold spot-check statistic (VR `b222a6c`; acted on in VR `7cca28e`)

- A -0.1 sigma S/O tilt passes the mean (-0.114 sigma) but lowers the S/O bound 9.4 % [I]. SETTLED as a stated
  sensitivity: extensive_methods.md "Sampler and warm starts" (a 0.1 sigma bias found in 15-33 % [M]).
- One row at dL +7.25 leaves ESS 4.2 of 1484 and passes [I]. REAL and fixed: ESS-share guard 0.1 (VR `7cca28e`).
- The quoted 1.4 %/92.6 % ignored the lost-row guard; negative tilts untested. REAL and fixed: re-simulated with
  both signs and a lost share (`dac2630`): 1.4 % and 93 % [M,
  records/retrieval_method_checks/pre_final_review/mean_shift_sim.out].
- Tests could keep the old criterion. REAL and fixed: VR `7cca28e`.
- Means are of log C/O and log S/O. REAL and fixed: VR docs/method.md "Warm starts".
- "Same weights on both sides" should read "same rows". REAL and open, no todo item (extensive_methods.md
  "Sampler and warm starts"; VR notes "Warm starts").

#### Retrieval spec builder and the cold check's guard (review saved `7aa4ad5`)

- Stale or failed reductions accepted (5 planets) [I]. REAL and fixed: `7aa4ad5`.
- Generated files overwrite published references (WASP-94Ab, WASP-15b, HAT-P-30b, NGTS-2b) [I]. REAL and fixed:
  `7aa4ad5` refuses it (extensive_methods.md "Building the fit input").
- Overlap cut across a gap (WASP-39b NIRISS 2.533-2.553 um); overlaps by centres; empty-product crash; one-bin
  product; non-atomic writes; Mie without MIRI; outlier record before the final cut. REAL and fixed: `4854991`,
  `7aa4ad5` (extensive_methods.md "Building the fit input").
- Error per unit wavelength flips the NRS2/MIRI winner (27.18 against 52.85; per bin 121.52 against 105.70 ppm)
  [I]. SETTLED: chosen by the maintainer (extensive_methods.md "Building the fit input").
- MIRI tolerance admits an edge at 10.0000005 um; no current file affected [I]. SETTLED: the tolerance is the print
  rounding of the published edges (`EDGE_TOL` 2e-5 um, `build_survey.py`); every case builds to the same files with it [M].
- NaN likelihoods pass the cold check. REAL and fixed: VR `cfd1509`.
- ESS test not isolated; negative tilt too weak (-0.0871 sigma); wrong report caveat. REAL and fixed: VR `cfd1509`.

#### Referee pass through the methods and the open decisions (review saved `211235d`)

- Review verdict: hold the launch; three end-to-end pilots first. REAL and fixed: methods.md "Reporting".
- Fit input read the wrong files and could fall back to published inputs; planets.py visits wrong; WASP-80b MIRI
  (Zenodo 25105532) missing. REAL and fixed: `4854991`, `7aa4ad5`, `bc71006`.
- Warm starts make the likelihood history-dependent (states 39-69 ppm apart [M]); reweighting cannot find missing
  modes. REAL. The second cold solve of lost posterior rows is built and has run in the finished runs; a search for
  missing modes is not planned.
- extensive_methods.md claimed at most 10 ppm bottom error above 300 K against 398-628 ppm. REAL and fixed:
  `24eec2b`; the cold corner at 100 K is unmeasured (notes.md: a cold-corner test decided against).
- S/O contrast is not recoverability; classes set after the fits. SETTLED: no classes; S/O is
  reported as its posterior, and one drawing rule marks limits (`extensive_methods.md` "Reporting").
- Driver behind methods.md (column test, ramp, crossing). Column rule fixed (S4.ecf 7/21 [M]); ramp and
  crossings: coded (ramp by white-light BIC, `spot_windows`).
- Pass bar ignores shared photons; WASP-166b 38-42 ppm and WASP-96b offsets unexplained. REAL: the WASP-166b
  offset is now split ("WASP-166b offset ladder"), and most of WASP-96b's is traced ("WASP-96b G395H offsets").
- Orbit, limb-darkening, tilt-interval and covariance errors; S/H up to 30,000 x solar; UV, limb and mass
  sensitivity. REAL. Orbit and limb darkening are settled; S/H, UV and mass are open (todo.md item 12).
- "Sample fixed before any sulfur result" conflicts with the pilots and later additions. REAL, and still true
  in part: the sulfur rule was added after interim fits of WASP-39b and HD 189733b. It picks planets by published
  detections, not by our results, before any final fit, and every result is given with and without them; its
  condition on the binning came after the first fits of ten planets. The methods say so (methods.md "Cuts").
- 3000 effective samples need repeats. notes.md lists repeat seeds as decided against.
- Cosmic rays at 6 (NIRSpec, NIRCam), 7 (MIRI). REAL and fixed for NIRSpec: extensive_methods.md "Reduction";
  across four cuts the SO2 band contrast moves 2.4 ppm at most [M, recut_compare.log].
- CS2 in every fit; no hot line list found. REAL and fixed: `bc71006`; S/O without CS2 for WASP-80b: not
  planned.
- Mean shift at 0.125 sigma (0.86 % false alarms, 94 % detection) [I]. REAL and fixed: VR `b222a6c`.
- Keep the four settled choices (MIRI cut: chi-square 47.1/28 to 25.5/20) [I]. SETTLED.
- Mie on every MIRI planet plus a power-law-only fit. SETTLED: S/O read from Mie-negligible rows
  (extensive_methods.md "Reporting"); its report line: todo.md item 12.
- HSO bands at 4.30, 9.27, 9.91 um (NIST): repeat without them [I]. REAL and open, no todo item.

#### Pre-final review of the whole survey (two independent reviewers, read-only; no review file saved)

Both reviewed the 15 specs, their inputs, the notes and the folder layout at retrieval `649e0d2`, paper `b7623e1`.
Both say the inputs are ready and the run is not, until the items below are closed.

- Inputs. All 15 specs load and pass the input checks; the 101 files under vulcan-retrieval `data/survey` and
  `runs/survey` equal the builder's output byte for byte; the 1637 fit rows of 41 products equal the in-house
  spectra; every common key agrees across the 15, and the differences are planet identity, the MIRI cloud and band,
  and WASP-107b's NRS1-only fit [M, both]. SETTLED.
- The end of the run has never run on a GPU: the cold check's second build and solve run after about 46 h, and a
  fix to `src/` afterwards refuses the resume (the run's target binds each repo's source tree). REAL,
  done since: the end of the run, second solve included, ran on a GPU in the finished WASP-96b, HAT-P-26b and
  WASP-15b runs (VR notes "Runs").
- What the digests cover. At submission only the spec and chemistry config are hashed, so a change to a spectrum,
  input file or source tree before the first job starts is taken silently; once a run has started, its target binds
  the observations, case inputs and source trees, and a change refuses the resume. Both reviewers are right, on the
  two halves [M, `run_setup.py` `spec_digest`, `provenance.py` target]. REAL: freeze the three checkouts from the
  pull to the last resume (`todo.md` item 13).
- S/O thresholds. The rule "thresholds from injections before any final run" and "no GPU job over an hour before
  the suite" cannot both hold. SETTLED by the maintainer: no S/O classes and no injection runs. (Of the truths
  checked before that, WASP-15b and WASP-80b at S/O 1 certified in the lane evaluator; WASP-39b at S/O 1 certified
  solo but its lanes stopped at the 10000-step cap [M].)
- Submission: 15 runs at 46 h plus 8 h headroom do not fit in one job of 8 nodes (108 h). SETTLED by the
  maintainer: each planet its own job on one GPU, and all 15 at the same time (`todo.md` item 13; "Current state").
- The old WASP-39b and HD 189733b run folders on the NAS share the new specs' names and would refuse a fresh run.
  REAL, inferred: move them aside, not delete, before submission (`todo.md` item 13).
- Gates on shared settings, run on daw before the suite: the RT ladders on the four planets the 14-case ladder did
  not cover (HAT-P-1b, WASP-80b, WASP-107b, GJ 3470b), the absorber screen with C2H4 on all 15, the full test tier
  at the current pins. REAL, done except the tier:
  - RT ladders (25 ppm gate), layers 100 against 150 and the model top one decade higher: GJ 3470b 0.76 and
    1.09 ppm, HAT-P-1b 1.01 and 5.15, WASP-107b 2.41 and 13.02, WASP-80b 1.27 and 1.90. All pass [M].
  - Absorber screen on all 15 final specs (11 omitted species, C2H4 among them): the largest changes are NS on
    HAT-P-12b 5.46 ppm (0.03 sigma, 1 of 178 bins, at 8.1 um), CN on WASP-107b 4.66 ppm (0.11 sigma, 1 bin),
    NS on WASP-80b 4.00 ppm and C2H4 at most 2.93 ppm; every other species is under 2.6 ppm [M]. Under the old
    gate, min(5 ppm, 0.1 sigma), NS and CN failed by one bin each. The maintainer decided to leave both out and
    set the gate to a flat 10 ppm; all 15 pass it. Logs: vulcan-retrieval `scratch/prefinal_checks/logs/loo-*`.
  - The full test tier at the current pins passes: the job-path test (5018 s), the normal tier (455), and the 15
    other slow tests run one each (13 passed, 1 expected failure). One test failed on its own setup, a required
    key it left unset; fixed in vulcan-retrieval `e410660`, no run input changed [M, vulcan-retrieval notes
    "Current state"].
- A finished run can still be unfinished: the 46 h governor exits 0 with `finished: false`, and a failed or skipped
  check writes its files and certificate before the error. REAL: a result is copied to `data/retrieval_results/`
  only when `finished` is true, n_eff >= 3000, the cold check is done with no warning and the guards have none
  (`todo.md` item 13). It needs no change to `src/`.
- C/O prior edges 0.02502-0.70044 (0.549 rounds 0.00295/0.00537) and the solar S/O at 0.998263 of Lodders' ratio:
  REAL, documented (`extensive_methods.md` "Literature across planets", solar reference; 30a82ac), no rebuild.
- Stale text: 14 absorbers, no case built for HAT-P-1 and WASP-80, WASP-107b missing from the Mie list, the offset
  reference, WASP-107b's NRS1-only fit. REAL, fixed (30a82ac). The UV check covered 13 old cases: rerun on the final
  15, all pass, every file identical to the rule's output [M, `records/planet_parameters/uv_check.log`].
- The chemistry configs' comment on line 23 calls the proxy star's Teff "the host's Teff". REAL, cosmetic; the
  config bytes are in the run's target, so it changes only with a builder pass before the freeze. Not fixed.
- Cold check: the judged mean shift fails 1.0 % of bias-free trials on the WASP-39b posterior, so about 14 % for
  one false stop in 15 runs if all were as hard [I]. SETTLED: a stop is a hard error by the maintainer's rule.
- Several taken small decisions set fit inputs (small decisions 1, 2, 7, 13 of the list then in `todo.md`): one reversed after launch
  costs that planet's run. REAL: all confirmed by the maintainer (`0abf988`).

#### SO2 significance: the method and its code

Verdict of the review: the general Bayesian gas-removal method is right, and is a fair extension of the WASP-39b papers with equilibrium gases and free SO2.

- The likelihood with its opacity tables was sent to the workers with every batch (1.2 GB a copy). REAL, fixed: each worker holds the model once.
- The chemistry table was too coarse near C/O 1 (H2O off by 0.7 dex at 0.99 and 1.01). REAL, fixed: 31 C/O nodes, closely spaced around 1.
- An equilibrium background can turn misfit into SO2 evidence. REAL, documented: the best chi-square is given beside each sigma. The quick tests show its size on WASP-166b ("Retrieval: SO2 significance").
- Samples and results could be reused after the calculation changed. REAL, fixed: a fingerprint of the inputs, settings and method is checked first.
- The SO2 prior reached a mixing ratio of 0.32. REAL, fixed: it ends at 1e-2, set before any result.
- The reported chi-square used offsets outside their prior, and the correlation and offset assumptions were not checked. REAL, fixed.
- The sigma from ln B was called an upper bound. REAL, fixed: under this conversion it is a minimum equivalent, and it is a convention, not a false-alarm rate.
- The WASP-39b check differs from the papers: PRISM starts at 1.02 um (157 of 207 bins), and the G395H bins are near the opacity tables' resolution. SETTLED: it is a transfer test, with G395H also run in pairs of bins.
- Limits set before the check: ln B 1.2-3.2 on PRISM and 7.7-11.7 on G395H, at most 0.2 between seeds, an abundance at the ppm level, and the improvement at 4.05 um. Judged: both ln B fail, the seeds and the place of the improvement pass, the abundances are 10-25 ppm ("Retrieval: SO2 significance").
- Second review, of the added free-gas fit. The model's physics, the fairness of the pair of fits and the unchanged equilibrium fit pass. Its findings:
  - The table could keep the result of an older spectrum when the new fit failed. REAL, fixed: only results with the present fingerprint get a row.
  - `refit.py` stopped on a planet with a Mie cloud. REAL, fixed. It now starts its temperature at 220 K, not 200 K, and allows heavy gases up to all of the gas, not 0.9: rows of
    `literature.csv` made before may move slightly if a fit sat on those limits.
  - The thread limit is checked once, before the fits start. REAL, kept: at most three fits of 24 threads run at once.
  - Whether the temperature and gas priors matter is not measured. OPEN for the planets: look for posteriors against the upper limits of H2O and CO2 when the fits are in. None on WASP-39b G395H.

#### Fresh search for problems in the 12 finished fits (one independent reviewer; its scripts not kept)

- No input, unit, code or sampler error that moves an abundance by more than 0.3 of its width. REAL as a null.
- Single bins carry part of a result. REAL, reproduced by reweighting: without HD 209458b's 3.949 um bin (F444W) ln O/H moves from -0.65 to -0.10 (1.0 width) and C/O by 0.6, from 108 effective rows; without WASP-80b's 4.728 um bin ln S/O moves from
  0.57 to 1.39 (0.8 width, 732 rows). Both bins are ordinary noise: their 40 and 45 columns scatter as their errors say (chi-square 40 for 39, 54 for 44), no bad column, halves and odd and even columns agree. They stay in; a caveat for both planets.
- F322W2's 3.900 um bin sits low against F444W (-52 +- 30 ppm on HD 209458b, -105 +- 78 on WASP-80b). Not significant.
- Stellar radius and mass come from different solutions for some hosts, so the run's gravity is off the one that the transit and the star's velocity give (Southworth et al. 2007), by a factor of 0.89 to 1.06. REAL, not fixed: it moves
  no abundance by more than 0.35 of its width [M, `records/retrieval_method_checks/reweighting/` (`scripts/gravity_shift.py`, `results/gravity_shift.log`), linear, from each fit's own samples; the review's own estimate was 0.17]. The largest are
  O/H -0.34 on WASP-107b (first fit) and -0.32 on HAT-P-26b.
  - HD 209458b is 6 % low, 3 sigma of its 2.1 % mass prior: 870 cm/s2 against 928. Cause: the mass is Torres et al. 2008's 0.685 MJ, for a star of 1.119 M_Sun and 1.155 R_Sun, and the radius is the composite's 1.19 R_Sun (Stassun et al. 2017, whose star is 1.23 M_Sun
    and planet 0.73 MJ). Gravity goes as the mass over the radius squared, and (1.155 / 1.19)^2 is 0.942. With its own radius Torres' mass gives 919.
  - Its size on the fit with the shared MIRI errors, tested directly: the spectra of 3,667 rows computed again with the mass prior centred on 928 give O/H -0.13, C/O +0.03, S/O +0.13 and log Kzz +0.14 of their widths, +- 0.06 (326 effective rows, chemistry not
    solved again); the linear estimate, which includes the chemistry, gives -0.12, +0.01, +0.17 and +0.19. Too small for a new fit.
  - The radius of the mass's paper is no general cure: it makes the gravity worse on HAT-P-1b and HAT-P-30b. Centring the mass prior on the transit's gravity would be, at the next full rerun. Proposed, not decided.

### Outside reviews: survey design

#### Comments of an external collaborator on the sample, the data and the model

- Read the SO2 shoreline paper (Crossfield et al. 2025); does the sample bracket the expected changes in SO2 and
  Kzz; a wider range in Teq would help (Komacek et al. 2019). REAL, not adopted: the sample does not bracket
  the 600 K edge, the maintainer keeps the 700 K floor, and the limit is stated ("Sample selection";
  `extensive_methods.md` "Literature across planets").
- Going hotter needs H-. SETTLED: the 2000 K ceiling stays and the model gets no H- (`methods.md` "Cuts").
- Cut the planets with strong limb asymmetry: WASP-94Ab and Kepler-12b. REAL: both removed; the sample was then 13,
  15 with the sulfur rule ("Sample selection"). The limit is 300 K on the measured temperature difference; the screen and what the
  rule does not show are in `extensive_methods.md` "Cuts".
- Use published data only. SETTLED: already the rule (`methods.md` "Cuts").
- Do a uniform re-reduction, with Eureka! or FIREFLy. SETTLED: already the rule (`methods.md` "Data").
- Ignore MIRI past 10 um, or 9 um to be safe. SETTLED: 5.0-10.0 um stays; the MIRI pilot reports how 9-10 um
  behaves.
- The wider the wavelength range, the better. SETTLED: every published mode of a planet is in its fit.
- Check whether the literature prefers an eccentric orbit for any planet. SETTLED: only TOI-1130b is
  eccentric, and a circular fit changes its depths by 0.013 ppm ("Reduction: light curves and fits").
- Do not fit light curves at R = 100: fit finer and bin down, or avoid binning. SETTLED by measurement: fits
  of every detector column, binned down, give the depths of the R = 100 fits on four detector spectra (means
  within 1.5 ppm, no slope, every bin within 0.51 of a bin error; "Bin width"). This holds for G395H and G395M
  with fixed limb darkening; the other modes are not tested. The survey keeps R = 100.
- Let Kzz vary with pressure. SETTLED: Kzz stays constant with height, stated as a limitation with its two
  sources (`methods.md` "Limitations to state in the paper").
- Do not fix the mass, least of all where it is poorly known. Published retrievals are split (22 fix, 14
  sample, of 43); the mass was first kept fixed ("Retrieval: model and priors"). The
  reviewer later gave a test: sample the mass, with a Gaussian prior, if its error moves the spectrum as
  much as the retrieved chemical and thermal uncertainties do, judged with forward models and Fisher
  information. The test is run ("Mass sensitivity test"): by that criterion the fixed mass fails on WASP-39b
  and passes on HD 189733b. DECIDED: sampled for every planet, one rule. Mass
  errors of the 13: WASP-39b 10.7 %, HAT-P-26b 11.9 %, NGTS-2b 16.9 %, the other ten 1.3 to 6.3 % [M,
  `records/planet_parameters/mass_most_precise.csv`].
- 1000 to 2000 live points are enough for nautilus. SETTLED: 1000.
- Test the effect of spots in the retrievals. Done by reweighting; no fit has a spot term ("Starspots and stellar UV"). Planets whose own
  JWST analysis prefers spots are dropped, but for WASP-107b, which carries a caveat (`methods.md` "Starspots").
- Doubt about the stellar UV rule as a whole. SETTLED: the rule stays as it is (decided by the maintainer).
  The reviewer later named two options: the MUSCLES spectrum where the host has one and the nearest MUSCLES
  star where it has none, which is the survey's rule (`methods.md` "Stellar UV"); or that spectrum with a
  fitted perturbation, which is not adopted.
- A hierarchical model if a trend is searched for. Not adopted for now.
- One line of the comments was cut off. Not pursued.

#### Kzz prior range, sulfur detections and unpublished MIRI visits (a review's claims, checked in the papers)

Record: `records/planet_selection/kzz_miri_check/report.txt` (each claim with the passage read). Two values
were read again here in the papers' text (Sing et al. 2024; Welbanks et al. 2024) [M]; the rest are the check's
readings [I].

- Published Kzz grids and priors are as the review listed, with one correction: the WASP-107b study of Konings
  et al. 2025 has a grid of 1e6-1e10 but a retrieval prior of 1e7-1e10. REAL.
  - Sing et al. 2024 (WASP-107b): 10^11.6 +- 0.1, grid 1e11-1e13. Welbanks et al. 2024 (same planet): 10^8.62,
    grids 1e7-1e9 and 1e7-1e10. Tsai et al. 2023: 5e7 (5 bar / P)^0.5, times and divided by 10. Parmentier et al. 2013:
    5e8 / sqrt(P in bar) cm^2/s. Crossfield et al. 2025: three values, 1e5, 1e7, 1e9. Kawashima and Min 2021:
    prior 1e0-1e15. Bardet et al. 2025: 1e6-1e14. Dubey et al. 2026 (20 planets): grid 1e6-1e10.
- No chemistry fit found has a floor at 1e8 or above, other than Sing et al. (1e11). REAL: a 1e8 floor would
  have no precedent and would have to be stated as a convergence choice.
- JWST-era fits against our 1e7-1e12 prior: none above it. Below it, only three planets of Dubey et al. (WASP-39b
  10^6.15, WASP-15b 10^6.43, WASP-127b 10^6.65), each at that grid's own floor. Two of them are in our sample.
  REAL, and it argues against raising the floor. Decided: the prior stays 1e7-1e12.
- Crossfield et al. 2025: SO2 depends weakly on Kzz only above about 600 K; the shoreline needs a metallicity
  of 10 x solar or more as well; four planets have clear SO2 (WASP-39b, WASP-107b, HAT-P-26b, GJ 3470b). REAL.
- Kzz convergence trouble at low Kzz in Konings et al. 2025: they lowered tolerances for single models. REAL.
- The MIRI LRS visits of HD 189733b (2001/1), HAT-P-26b (1177/6), HAT-P-1b (2950/1) and WASP-69b (3712/2): no
  published transmission spectrum found on arXiv through December 2026. The HD 189733b transit of Deming et
  al. 2024 is an MRS visit of program 1633, not this one. SETTLED as unpublished; the search is not exhaustive.
  Decided: no author is asked; the visits stay out.
- Other published JWST sulfur claims found beyond the review's list: TOI-1130b (SO2, 3.6 sigma; in the sample),
  WASP-15b (SO2 evidence; in the sample), HAT-P-12b (H2S in Heinke et al. 2026; in the sample), TOI-5205b
  (H2S), Kepler-12b (H2S evidence). REAL: a rule "every planet with a published JWST sulfur detection" needs a
  stated threshold, or it also brings in TOI-5205b and Kepler-12b. Decided: SO2 detections only, and only those that hold when the binning
  changes ("Sample selection", the sulfur rule).
- GJ 3470b (Beatty et al. 2024): 11.1 +- 0.9 Earth masses (0.035 MJ), host 3650 K, Teq 600 K. REAL: the review
  had 0.044 MJ and 594 K (the Archive composite values were not checked here).

### Outside reviews: findings of our own work that are still open

- "Not planned" means that the maintainer closed the work item: the finding stands and no work on it is scheduled.
- Reduction driver code: 88 Ruff findings whose fix changes code, `reduce.py` at 967 lines (limit 800), mypy's
  missing-import settings, hooks not installed: not planned.
- A planet search with the temperature floor near 400 K, and another look at the limb-asymmetry cut: not planned.
- Durable Stage 3 and fit provenance: not planned.
- Core count in the jump step; delete after a failed lookup; `.done` against revision; one queue: not planned.
- emcee moves unseeded: WRONG (they are seeded, and equal inputs repeat bit for bit). (A chain
  statistic that is not finite is an error now, and all 1,609 kept chains of the ten visits are finite; the
  edge-join test fails with the join removed.)
- WASP-166b columns 1095-1096 under the new static-flag code: done; ramp rule
  and crossing masks: coded.
- Correlated-noise ratio not computed by the driver: closed. It is listed by the record script for every
  fitted bin of the nine reduced visits, and the docs say where it comes from.
- Screen limits: measured by injection ("Outside reviews: reductions"); decided: residual limit 7.
  `listed_event_sigma` is recorded and not tested; no contact exclusion: no todo item.
- TOI-1130b exposure boundaries: measured, not significant; decided: no step, limit stated ("Steps at
  TOI-1130b's exposure boundaries").
- `p7thresh` 60 against smaller values untested: not planned.
- Orbit and limb-darkening errors: settled (`4a94368`). (The pass-bar slope limit is in the bar now.)
- Limb-darkening band on gapped comparison grids: fixed ("Eureka! 1.4's limb-darkening bands, repaired"); edge
  join elsewhere: not recorded.
- Mode diagnostics of the two repairs: register rows, settled by test on NIRCam and MIRI, inactive on SOSS.
- One column mask for all grids; bins under half their columns flagged: not recorded.
- Wording: "none ran the outlier test"; "every published file agrees"; `lsq_first` source: no todo item.
- WASP-94Ab grid point and midpoint; jump-rule injections; `minmu` through the full fit: not recorded.
- Lost rows solved again: built, runs inside the suite (todo.md item 13). S/O injections and class thresholds: dropped
  by the maintainer.
- S/H corner, UV and mass sensitivity, repeats at 3000 samples (conflicts with notes.md), Mie line: todo.md 12.
- Spot sensitivity design and estimates: dropped by the maintainer (methods.md "Starspots").
- S/O without CS2 for WASP-80b: not planned. The absorber screen with C2H4 is done.
- Final specs rebuilt by the builder: done (vulcan-retrieval `649e0d2`).
- MIRI edge tolerance 1e-6 um; "same weights" wording of the cold check: no todo item.
- Sample-freeze claim and Kepler-12b epoch evidence; HSO excluded-band test: no todo item.
- C/O and Kzz edge pile-up report: closed, the certificate's `conditioning` block holds it. Reason for
  1.02 um against a bluer edge: not recorded.

### Outside reviews: field audits

- Three outside audits compared the survey's reduction choices with published JWST reductions, mode by mode. The
  full text and briefs: `git show 580ea58^:docs/reviews/field_audit_<g395|prism_nircam|soss_miri>.md`.
- An audit's number is [I] unless a records/ log is named. Verdicts: REAL, SETTLED, WRONG, OPEN. "todo item 2" in
  these entries (NIRCam, MIRI, SOSS) is closed, so those findings are open and not planned; "todo item 9" is
  `todo.md` item 12 (the review's should-fix list).

#### G395H and G395M audit

- Audited: an earlier G395 driver (shared orbit, step search, jump 10, `mad_sigma` 15, `minmu` 0.2), seven visits,
  against BOWIE-ALIGN, ERS WASP-39b, Mayo 2025, Crouzet 2025, GJ 1132b papers; since replaced by the baseline rule.
- BOWIE-ALIGN Eureka! papers vary settings by target (Kirk et al., arXiv:2612.07154 App. A.2). SETTLED: one record
  is the baseline (`extensive_methods.md` "Where a setting comes from"). A shared orbit was recommended. ADOPTED,
  as one orbit per planet, in the full rerun (`extensive_methods.md` "Orbit"; "One orbit per planet").
- In the four items below the rule changed after the audit; which review caused each change is not recorded.
- Automatic step search unsafe: its median-based significance is overstated about 1.25 times (median variance
  pi/2 of a mean's); both TOI-1130b exposure boundaries and all but 6 WASP-96b times were outside its reach [I].
  SETTLED: steps only where a paper names the event, two screens that only stop a visit (`methods.md` "Light
  curves"; `extensive_methods.md` "Tilt events"); `notes.md` credits another review.
- The WASP-39b tilt integration (270) was not masked; removing it moved depths +15.7 / +12.7 ppm (NRS1/NRS2) [I].
  SETTLED: integrations 270-272 removed (`extensive_methods.md` "Tilt events").
- Chains: kept steps were 15.8-32.7 autocorrelation times on the seven visits; the white fitter called
  `integrated_time(tol=0)`, so no length check ran; 335 of 416 channel chains were under 50 times, though half-chain
  medians agreed to 0.03-0.05 sd (worst 0.14) [I]. SETTLED: a fit under 20 times stops the visit, a floor of ours
  (`extensive_methods.md` "Light curves"). The audit asked for 50.
- Dropping a bin 5 sigma from its six neighbours could drop a real band. SETTLED: listed, never dropped
  (`extensive_methods.md` "Light curves"); `build_survey.py` `_list_outliers` keeps them [M, code read].
- `p7thresh` 60 is far above published NIRSpec values: 7 and 19 (May & MacDonald, arXiv:2310.10711 sec. 3.1),
  20 and 30 (Bennett et al., arXiv:2508.10579 sec. 3.2), 10 (Mayo et al., arXiv:2501.00609, Table 11 of the
  saved text) [I]. The audit asked for a 10/20/30/60 test. OPEN, not planned (`extensive_methods.md` "Light
  curves": 5 against 60 untested).
- White-light correlated-noise ratios at 10 min: TOI-1130b 1.71 / 1.44, WASP-166b 1.61, WASP-39b 1.18 / 1.17 [I].
  SETTLED: beta is listed, nothing inflated (`extensive_methods.md` "Light curves", "Correlated noise").
- Pinned versions: on HAT-P-30b the old minus current depth is -129.5 ppm at 3.596 um (NRS1 column 1861) and
  -63.7 ppm at 4.736 um (NRS2 column 1353); with that column masked, -1.1 and +2.3 ppm [I, `records/reduction_checks/
  HAT-P-30b_checks/testB_version_bins/`]. SETTLED: pinned (`extensive_methods.md` "Where a setting comes from").
- TOI-1130b at e = 0.052162 (Borsato et al., DOI 10.1051/0004-6361/202450974): depths move under 0.03 ppm, while
  a/R* goes from 14.01 to 13.55 and i from 87.66 to 87.50 deg [I]. SETTLED: circular orbits (`extensive_methods.md`
  "Orbit").
- Smaller items [I]: downloads are checked by file size only (the audit asks for a checksum or FITS metadata
  check); `compare.py` carries the depth error to first order (2r times the radius error; the audit prefers
  transformed quantiles). OPEN, no todo item.
- The pass bar is no field standard. Two reductions share photons: median |z| is about 0.6745 sqrt(1 - rho), so
  0.5 needs rho > 0.45; with 30 bins two outliers fail, which independent Gaussian errors give about 40 % of the time
  [I]. Crouzet et al. 2025 find about -95 ppm of wavelength-dependent difference between their two HAT-P-12b
  pipelines [I]. OPEN: todo item 9.
- Four additions to the pass bar, since a coherent sulfur-band bias can pass the median: an absolute comparison
  before the offsets; a shape review (slope, runs of same-sign residuals); a band comparison (SO2 near 4.05 um
  against its continuum, and CO2); a comparison that exercises the science grid, since the bar runs Stages 4-5
  on the published grid only. OPEN: todo item 9.
- Three checks: limb darkening at the blue cut (Eureka! extends the G395H throughput by a polynomial,
  ExoTiC-JEDI cuts at 2.814 um, our NRS1 bins start at 2.7627 um); trace centring on every visit (the WASP-127b
  trace peaks at rows 17 and 18 against the extraction centre 15); an assertion and saved record of the CRDS
  context, which only `run_queue.py` sets [M, code read]. OPEN, no todo item.
- The audit listed native-resolution fitting (Barat et al. 2026) among candidate causes of the TOI-1130b failure.
  WRONG as a cause: ruled out (`notes.md` "TOI-1130b against the tabulated errors").
- `extensive_methods.md` "Light curves" said pipeline errors are photon noise only; Eureka! 1.4 reads `VAR_RNOISE`
  into the optimal-extraction variance, and `rate2count` scales a variance by the integration time once, not
  squared [M, code read]. REAL: the statement is corrected; the size of the single
  scaling on our spectra is in `errors_found.md` item 14 (`records/reduction_checks/error_budget/read_noise_scaling.log`).
- `bg_method median` sets only the clip scale; with `bg_deg` 0 the background is a clipped mean (`np.polyfit`),
  and the upper background region starts one row further out than `bg_hw` implies [M: Eureka! 1.4
  `background.py` fits rows below s-h and from s+h+2, with the trace at row s and `bg_hw` h]. OPEN: see
  "Outside reviews: public code and issue trackers".
- LD bands on a gapped grid: SETTLED ("Eureka! 1.4's limb-darkening bands, repaired"). The
  emcee move generator is not seeded: WRONG, the seed reaches it ("Outside reviews: findings of our own work that are
  still open").
- WASP-127b (white multipliers 3.13 and 5.08 [I]): SETTLED, a reserve (`methods.md` "Planets that could still be
  added").
- The phase guard compared MJD UTC with BJD TDB. Not fixed, left as it is: no visit's
  transit is near enough to an edge to matter. A
  second pipeline per known answer: SETTLED, one framework (`extensive_methods.md` "Decided, not reopened").

#### PRISM and NIRCam audit

- Audited: published reductions of 12 visits (WASP-39b, Kepler-12b x2, HATS-72b, WASP-6b PRISM; 7 NIRCam grism
  visits) and a proposed Eureka! 1.4 recipe per mode. Written before the baseline records were chosen (PRISM:
  Schleich et al. 2025, Zenodo 17295045, which it does not discuss; NIRCam: Triantafillides et al. 2026, Zenodo
  25105532; `extensive_methods.md` "Where a setting comes from").
- HATS-72b 5924/10 and WASP-6b 5924/16 are planets that could still be added (`methods.md`), not in the sample. Planned:
  SUB512, NRSRAPID, 3 groups x 23,585 and 4 groups x 19,400 integrations; no published spectrum; WASP-6b's
  visit-long slope -143 ppm/h (Alam et al. 2026) [I].
- WRONG, out of date: it found LD throughputs for G395 only; `data/reduction_reference_files/exotic_ld_data/
  Sensitivity_files/` holds PRISM, F322W2, F444, SOSS orders 1-2 and MIRI LRS [M, directory listing]. It found no
  public WASP-80b F444W controls; Zenodo 25105532 holds them (`extensive_methods.md` "Published control files").
  The Kepler-12b OSF record T654A it could not open is in hand (`data/published_spectra/raw/osf_t654a/`).
- An explicit review before the final spectra of Kepler-12b, HD 189733b F322W2 and WASP-80b F444W are accepted:
  their papers show systematics or spot treatments that the survey recipe does not fully reproduce. Done: both NIRCam
  visits are traced and accepted (`accepted_comparisons.csv`); Kepler-12b left the sample.
- Additions to the pass-bar report: residuals against detector column, group count and amplifier; agreement
  before and after the offset; the change with the start trim and with the limb darkening. OPEN: todo item 9.

PRISM (the mode was dropped later; OPEN then under todo item 2 unless marked; the baseline record supplies what
the instrument forces):

- Wavelengths: check the current pipeline's WCS against stellar features, extrapolate nothing past the detector
  edge, and record whether `wavecorr` ran (the audit's recipe keeps it on, as Sarkar et al. 2024 sec. 4.2.3).

- Saturation: Carter et al. 2024 (arXiv:2407.13893, Methods "NIRSpec PRISM Saturation") put the partly saturated
  WASP-39b range at 0.63-2.06 um (a 70-75 % threshold) and advise avoiding it. The audit proposes 2.06-5.348 um;
  Espinoza et al. 2024 (arXiv:2407.10294) used 2.0-5.0 um. Rule SETTLED (`methods.md` "Data": one automatic rule;
  `extensive_methods.md` "Light curves"); the column criterion is OPEN (register row "Saturated range").
- Candidate criteria: 70 % of well depth, 45875 ADU (Canas et al., arXiv:2502.06966 App. A.1); saturated in some
  group in at least 10 % of integrations, giving 0.69-1.91 um, `n_pix_grow_sat` 3 (Sarkar et al., arXiv:2405.06737
  sec. 4.1.1). Kepler-12b is unsaturated at every wavelength (Holmberg et al. 2026, arXiv:2611.41912 sec. 2) [I].
- Eureka! 1.4 keys [I, code read by the audit]: `dq_sat_percentile` is a percentile over the group DQ arrays, not
  a percent of full well, so a full-well column rule needs driver code; `ramp_fit_suppress_one_group` defaults to
  True; Stage 1 `fitbg` takes rows strictly outside `bg_y1` and `bg_y2`.
- Rustamkulov et al. 2023 (arXiv:2211.10487), 21,500 integrations of 5 groups. Eureka!+ExoTEP: jump skipped,
  custom bias, column mask at about 85 % of full well, group-level background from 6 rows at each edge (3 sigma),
  columns 14-495, Gaussian trace, optimal half-width 4, two 10 sigma time clips, one column per fit, linear trend,
  both LD coefficients free; the fit was not Eureka! end to end. FIREFLy trims 3000 integrations and masks the HGA
  move at 20750-20758; Tiberius trims 2000 and masks 20751-20765 [I].
- Audit's Stage 1: `skip_jump` True (Rustamkulov; Sarkar; Canas; Alam et al. 2026, arXiv:2610.32746, used 15);
  default superbias; `skip_refpix` True (SUB512 has no reference pixels); `refpix_corr` True, 6 rows; `grouplevel_bg`
  True, `masktrace` False, `bg_y1` 6, `bg_y2` 25, `bg_deg` 0, `p3thresh` 3 (Guzman Caloca et al. 2026,
  arXiv:2608.16990, and Canas use 7 rows). Eureka! warns that `refpix_corr` with GLBS may be redundant.
- Audit's Stages 2-3: flat and photom skipped, `wavecorr` on (Sarkar sec. 4.2.3); `xwindow` [14,496]; `spec_hw` 4
  (Rustamkulov), 3 in two other Eureka! runs; `bg_hw` 9, `median_thresh` 10, `p7thresh` 10 (Guzman Caloca; Canas);
  `ff_outlier` True with `bg_thresh` [10,10], dropped if the rejected fraction follows transit phase;
  `curvature` None (no precedent). For Kepler-12b a `p7thresh` 5 test (Holmberg).
- Bins: Carter et al. build native bins of whole columns, N_pix = ceil(lambda / (D R_inst)), 147 points; Holmberg
  two-pixel bins. Clip: Rustamkulov 3 sigma, box 20; Holmberg 4 sigma. SETTLED: blue PRISM bins are the baseline
  paper's, and the clip is 5 sigma for every visit (`extensive_methods.md` "Light curves").
- Kepler-12b: first 15 min trimmed in both visits, 10 integrations masked after an HGA move in visit 1 near phase
  0.01, no indices given [I]. Trim SETTLED: one elapsed time per mode from its baseline (`extensive_methods.md` "Where a setting comes from"),
  none for PRISM (`extensive_methods.md` "Where a setting comes from"). No rule
  covers an HGA move (the tilt rule names mirror tilts): OPEN, no todo item.
- Kepler-12b settling ramp: exponential over linear at ln B = 13.2, timescales 5.6 and 6.1 h, stronger in the blue
  [I]. `extensive_methods.md` "Light curves" then applied the line plus a BIC-10 ramp to every mode (since replaced by
  the per-visit list, "The ramp choice: three test rounds, then one rule"), while the register row
  "Baseline" is settled for NIRCam and MIRI (review "NIRCam and MIRI recipes after the first runs") and for SOSS from
  the rule (register: settled, maintainer). Its
  empirical LD offsets (+0.046, -0.093) [I]: SETTLED, fixed LD (register "Fixed limb darkening in this mode").
- Visit-long slopes -130 ppm/h on WASP-39b, strongest near 1.6 and 3.2 um (Alam et al. 2026 Table 1) [I]. A
  pre/post-transit slope diagnostic: OPEN, no todo item.
- References: Carter et al. native fixed-LD `bins_scale1.csv` without dilution correction (Zenodo 10161743); the
  archive table in hand (`5502_6`, 147 points) carries the dilution correction [M, `data/published_spectra/
  manifest.csv`]. Rustamkulov FIREFLy (207 points) has no bin widths [M, same]. JexoPipe minus Eureka! above 2 um:
  28 +- 20 ppm (Sarkar sec. 5.1) [I]. Kepler-12b: Holmberg per visit, OSF T654A. OPEN: the known answer is not set.

NIRCam (all OPEN under todo item 2 unless marked):

- Visits [I]: WASP-39b F322W2 SUBGRISM256, 12 groups, 366 integrations; HD 189733b F322W2 SUBGRISM64 3 / 10,437,
  F444W 4 / 7,877; HD 209458b F322W2 SUBGRISM64 4 / 9,473, F444W 6 / 7,107 (BRIGHT1 or BRIGHT2: read the header);
  WASP-80b F322W2 SUBGRISM256 6 / 1,227, F444W 12 / 639. NRCALONG only; short-wave images unused: SETTLED
  (`extensive_methods.md` "Notes on single visits"). F444 LD throughput ends near 5.045 um, below the published
  red bins (5.056-5.06 um): SETTLED, both grids are cut at 4.998 um, the throughput file's last row; the draft NIRCam
  recipe ended science bins at 5.045 um ("Outside
  reviews: draft recipes of the other modes").
- Stage 1: jump 6 sigma (Ahrer et al. 2023, arXiv:2211.10489; Xue et al. 2024, arXiv:2310.03245; Bell et al. 2023,
  arXiv:2309.04042; Triantafillides et al. 2026, arXiv:2604.13168); jump off for HD 189733b (Fu et al. 2024,
  arXiv:2407.06163, Analysis D). jwst 2.0.1 keeps separate 3- and 4-group thresholds (6 and 5) that
  `jump_rejection_threshold` does not set [I, code]. No group-level 1/f step (Ahrer 2023; Bell 2023; Maguire et al.
  2026, arXiv:2609.16834, where row-by-row "does not significantly improve the residuals").
- ROEBA: Bell 2023's Eureka! and tshirt depths differed by 161 ppm; ROEBA off moved tshirt 157 ppm [I]; not to be
  imposed. Stage 2: flat on, photom off; `extract_2d` cuts SUBGRISM256 to 64 rows, so a full-frame background
  must come before it. Stage 3 `bg_row_by_row True` subtracts rows, then sets `bg_deg None`, so no column fit
  follows [I, code read by the audit].
- Wavelengths: the early CRDS solution was off up to about 50 nm in the blue (Ahrer 2023 fitted a cubic, program
  1076); Zhang et al. 2025 (arXiv:2410.22398 sec. 3) report about 30 nm before a September 2023 update. Eureka!
  `poly_wavelength` True: cubic for F322W2, line for F444W [I, code]. A WCS check: OPEN, no todo item.
- WASP-39b F322W2, Ahrer 2023 Eureka!: x 4-1704, y 4-64, Gaussian trace, straightened, linear column background
  outside +-14, 7 sigma clips, optimal +-9, `p7thresh` 10, 15 nm bins over 2.420-4.025 um, linear in time, LD
  fitted, no trim [I]. Carter et al. R = 100 fixed-LD spectrum: Zenodo 10161743 `NIRCam_F322W2/R100.csv`.
- HD 189733b, Fu 2024 Analysis D Eureka!: jump off, row subtraction plus linear column background outside +-11,
  brightest-pixel trace, optimal +-7, 10 sigma time rejection, first 100 integrations trimmed, exponential plus
  linear plus quadratic y, x 4-1704 (F322W2) and 780-2000 (F444W), 15 nm bins, u1 fixed and u2 free [I].
- HD 189733b, Zhang 2025 SPARTA (the comparison spectrum, `extensive_methods.md` "Accepting a spectrum"): row
  medians from columns 1894-2044 (F322W2) and 4-600 (F444W), optimal half-width 5, 50 nm bins, exponential plus
  x, y and time, u1 fixed and u2 free, the 3.95-4.00 um bin dropped [I]. Fu Analysis C trims 30 min.
- HD 209458b, Xue 2024 Eureka!: group-level background, jump 6, linear column background outside +-13, optimal
  +-8, median frame cleaned at 10 sigma, 0.04 um bins, first 1176 (F322W2) and 990 (F444W) integrations trimmed,
  linear, Kipping LD fitted. Maguire 2026 Eureka! 1.2.1: pmap 1364, jump 10, no group-level step, background
  outside +-8, optimal half-width 3, 2.405-4.051 um and 3.857-5.056 um [I].
- WASP-80b F322W2, Bell 2023 Eureka!: jump 6, x 15-1709, y 5-64, 5 sigma background clip, optimal, profile window
  13, 113 channels over 2.420-4.025 um, 10 sigma against a 50-integration filter, linear plus position and width,
  LD fitted; no spot crossing; its 110-integration trim is for the eclipse only [I].
- WASP-80b, Triantafillides 2026 Eureka!: half-widths 9 (F322W2) and 5 (F444W), background outside 14 / 15, 4 sigma
  clip in 20 integrations, noisy columns masked by hand, F444W first and last 75 integrations trimmed, linear plus
  position, width and error inflation, 0.015 um bins; Pegasus masks a field star at rows 200-220 / 180-200 [I].
- HD 189733b F322W2 crossing: Zhang 2025 phase -0.000519 to +0.00695 (about T0 -1.66 to +22.21 min); Fu 2024 A/B
  -0.0005947 to +0.0068871; Fu Analysis D integrations 6500-7200 [I]. Rule SETTLED (`extensive_methods.md` "Light curves");
  `targets.toml` uses analysis D's integrations 6500-7200 (59820.936584-59820.953207 BMJD). No crossing is published for F444W.
- WASP-80b F444W crossing: no numerical window is published; the Eureka! fit has three spots at 18.3, 38.5 and
  60.1 deg longitude [I]. The audit proposed a window from F210M. SETTLED: the window comes from the paper's
  F210M white-light record, the paper's own source of the spot times (`extensive_methods.md` "Light curves").
- The audit warned that its driver's own white fitter ignored `manual_clip`. Now the white fit is Eureka!'s
  (`extensive_methods.md` "Orbit") and `reduce.py` sets `manual_clip` for tilt events and, since, for the
  start trim (`start_trim_s`), white fit included, with a test: DONE.
- Reference traps [I]: `compare.py` matches bins by edges alone; the Zhang table holds two 3.925 um bins, one per
  filter, so tables must be split by filter; Xue's SPARTA table repeats bins at the overlap (prefer Eureka!). The
  Bell 2023 table has no bin widths [M, manifest]. OPEN, no todo item.
- Smaller items [I]: published integration ranges (Fu Analysis D 6500-7200, FIREFLy 20750-20758) need a zero- or
  one-based check against the timestamps, and `manual_clip` takes zero-based, half-open slices; Xue 2024 dropped
  five channel curves with scatter above 1.6 times photon noise; the Xue record (Zenodo 10557924) was not
  opened then; it is on disk and used now ("HD 209458b F444W error-ratio trace"). OPEN, no todo item.
- Agreement [I]: Xue's Eureka! against SPARTA passes the survey bar (median 0.249 and 0.379, blue and red of the
  overlap); Triantafillides chi2/dof 0.14 and 0.12 after offsets, but pipelines disagree on the 4.6 um CS2
  evidence: a band-by-band residual check (also asked by the G395 audit) is OPEN: todo item 9.

#### NIRISS SOSS and MIRI LRS audit

- Audited: published reductions of 6 SOSS and 3 MIRI visits, the Eureka! 1.4 SOSS and MIRI code, the WASP-39b drop
  past 10 um, and a proposed recipe per mode.
- Eureka! 1.4 SOSS has no scaled STScI background, no F277W zeroth-order step, no ATOCA and no SOSS group-level
  1/f template. REAL: exoTEDRF does Stages 1-3 (`extensive_methods.md` "Reduction"). The register row "Order overlap, background
  step, zeroth-order contaminants" now names exoTEDRF 2.0.0 with the baseline record's configuration.
- The timing of the 1/f correction changes the spectrum's shape: group against integration level differ past
  about 1.7 um on WASP-96b (Radica et al. 2026, arXiv:2604.05049 App. B); 1/f only in the second stage moves
  HAT-P-12b by about 100 ppm, up to 400 ppm, and LD choices by at least 125 ppm (Heinke et al. 2026,
  arXiv:2604.01219) [I]. The audit recommends group level. OPEN: todo item 2 (the exoTEDRF settings).
- Heinke et al. HAT-P-12b 1281/3, an exoTEDRF record with its configuration files (Zenodo 19356398): exoTEDRF 2.0,
  jwst 1.12.5, pmap 1290; background from program 1541/5 scaled on x 350-549, y 230-249; group- and
  integration-level 1/f; 35-pixel box; first integration dropped; about R = 125; fixed Stagger LD in the channels
  [I]. `extensive_methods.md` lists no SOSS baseline record for a survey visit; `records/reduction_checks/
  baseline_soss/record_19356398/` compares a draft configuration with this record.
- Background scale per visit: 0.881 / 0.909 (WASP-39b), 0.448 / 0.466 (WASP-96b), 0.76582 (WASP-166b) [I]; one
  automatic estimate keeps one method; newer reductions scale the two sides of the step near x 700-750 apart.
- WASP-39b 1366/1 (9 groups, 537 integrations): Carter et al. use the supreme-SPOON extraction, Eureka! channel
  fits, a linear baseline and fixed LD, cut about 100 columns for a zeroth order, order 1 0.873-2.808 um and order 2
  0.630-0.853 um; Stage 4 controls in Zenodo 10161743 (5 sigma, box 10). Binning before against after the fit:
  3 +- 13 ppm with fixed LD, 32 +- 14 fitted, 123 +- 58 past 2.2 um [I]. Feinstein et al. 2023 trim 15 min.
- WASP-96b 2734/2 (14 groups, 280 integrations): Radica et al. 2023 (arXiv:2305.17001) find a zeroth order at
  x about 790 (2.04 um) over about 15 columns, up to about 750 ppm of dilution, trim 5 integrations, extract 25
  pixels with ATOCA and see a trace-width event near integration 200. Radica 2026: exoTEDRF, PCA, 30-pixel box,
  R = 100 file `WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R100.csv` in Zenodo 17065171 [I].
- WASP-166b 2062/4 (SUBSTRIP96, 2 groups, 4,836 integrations): Mayo et al. 2025 run Ahsoka Stages 1-3 (jwst
  1.11.4), a 30-pixel box on order 1, Eureka! 0.10 Stages 4-6, no jump step at 2 groups, a trace shift of about
  10 pixels for SUBSTRIP96; controls in Zenodo 14503926 and 15122285 [I] (the record in hand is 14503925).
- WASP-94Ab 5924/4 (3 groups, 1,458 integrations): Mukherjee et al. 2026 (arXiv:2505.10910) Eureka! with jwst
  1.15.1, no group-level 1/f, `bg_hw` 22, `spec_hw` 17, two 4 sigma background clips, R = 50; companion about
  229 pixels away; products in Zenodo 15085825 [I].
- TOI-1130b 3385/4 (2 groups, 1,320 integrations): Barat et al. 2026 exoTEDRF, no dark, three PCA components, box
  half-width 17, a kink near MJD 60546.56; 40 order-1 and 2 order-2 points [I].
- Field stars: published column exclusions are masked (`masked_wavelengths_um`): WASP-39b the columns left out of
  every light-curve grid of Carter et al. 2024's record, WASP-107b Krishnamurthy et al. 2026's four ranges, WASP-96b
  the zeroth order Radica et al. 2023 subtract. Not corrected: dispersed field-star light on WASP-39b (up to about
  250 ppm near 2.5 um, Holmberg & Madhusudhan 2023, arXiv:2306.04676) [I] and WASP-96b's first-order field star (up
  to about 100 ppm). The audit also asks for a Gaia projection, residual images and F277W where it exists.
- Charge migration on bright SOSS targets, 1-1.5 um (Schmidt et al., arXiv:2607.06708 sec. 3.3) [I]: OPEN, no
  todo item. Order 2 (0.60-0.85 um) lies below the 1.02 um blue edge: SETTLED (`extensive_methods.md` "Building
  the fit input"). No common SOSS trim (0, 1, 5, 10 integrations or 15 min) [I]: rule SETTLED (`methods.md`
  "Data"), value OPEN. Eureka! Stage 4 reads `optspec`, `opterr`, `optmask`: exoTEDRF output must be mapped in.
- exoTEDRF does SOSS Stages 1-3, so the 8 sigma trace-width screen has no width series to read. The audit asks for
  width monitoring added from outside, with a trace check per visit (predicted against measured trace, PWCPOS,
  width over time). OPEN: todo item 2.
- In the jwst jump step, three-group ramps (WASP-94Ab SOSS) have a separate short-ramp threshold that
  `jump_rejection_threshold` does not set (as for NIRCam above) [I]; how exoTEDRF Stage 1 treats them is not
  checked. OPEN: todo item 2.
- Two Eureka! 1.4 SOSS Stage 3 defects: `trace_offset` is set before its check, so a given `trace_yoffset` can
  be overwritten with None (SUBSTRIP96 then falls back to about -12 pixels); the background rows are asymmetric
  [I, code read by the audit]. No survey path meets them: exoTEDRF does SOSS Stages 1-3.
- Both Eureka! repairs act on the shared NIRISS and MIRI paths (MIRI must cut the gain map before its transpose)
  [I, code read]. SETTLED by test on NIRCam and MIRI (no repair), inactive on SOSS: register rows "Gain map cut
  on this instrument", "Median-frame outlier test on this mode".
- REAL and fixed: register row "Limb-darkening passband of a bin beside a gap" (every mode: `repair_ld_bands`).
- HD 209458b 2667/51, partial: REAL, orbit fixed from outside (register "A visit without a complete transit").

MIRI LRS (OPEN under todo item 2 unless marked):

- The drop past 10 um is in all three WASP-39b reductions. REAL: bins wholly inside 5.0-10.0 um for every planet
  (`methods.md` "Data"; numbers in `extensive_methods.md` "MIRI LRS past 10 um"). It is already full at 10-10.5 um:
  -1192 +- 331, -1029 +- 295, -1211 +- 419 ppm (Eureka!, SPARTA, Tiberius) against 9-10 um, before the 10.6-11.8 um
  shadowed region [I; its 10-11 um values match `records/reduction_checks/miri_red_end/published_drop.log`].
- Other spectra, 10-11 minus 9-10 um [I]: HAT-P-12b CASCADe +107 +- 158, TEATRO +357 +- 253; HD 209458b ExoTiC-MIRI
  L3 -97 +- 70 (other leaves -109 to -82); WASP-17b -328 +- 231 and -342 +- 207; WASP-107b -235 +- 89, -197 +- 71,
  -312 +- 85 (11-12 minus 9-10: -1167, -1079, -1617). So the published HAT-P-12b and HD 209458b spectra show no
  WASP-39b-sized drop; check 5 of "MIRI LRS past 10 um" is done on the five in-house visits, with the same
  answer ("Mismatches not shown to be errors").
- The ten tests before the range is extended (the rule's condition, `extensive_methods.md` "MIRI LRS past 10 um"):
  background (constant, linear, two-sided); extraction +-4/5/6 optimal and a box; ramp (common trim, elapsed-time
  trim, exponential); groups (first and last masked against last only); EMI (joint correction on and off);
  odd and even rows fitted apart; bin origin shifted at R = 100, 0.25 um and even-row bins; shadowed-region onset in
  ramp amplitude, sign and timescale; detector-level injection of smooth and stepped spectra; the 9-10, 10-10.5,
  10-11 and 11-12 um contrasts in every reduction.
- Powell et al. 2024 Eureka! (the baseline record, Zenodo 10055845): Eureka! 0.9, jwst 1.8.3, pmap 1045, jump 7,
  photom off, gain 3.1 e-/DN (CRDS then 5.5), columns 11-61 and rows 140-393, background the mean of pixels 11 or
  more from the source, optimal +-5, 5 sigma background and 4 sigma 20-point clips, 10 integrations trimmed by
  the text (120 tested; the record's Stage 5 file removes 9, `extensive_methods.md` "Where a setting comes
  from"), linear plus exponential plus position and width, 28 bins of 0.25 um over 5-12 um [I]. SPARTA drops the
  first 5 and last groups and trims 112; Tiberius skips jump and flat, trims 300, a box of 8, 26 bins to 11.375 um.
- Chubb et al. 2026 Eureka! (App. A): jwst 1.11.4, pmap 1149, first and last groups masked, no dark or flat, jump
  4, background outside half-width 12, box of 8, 10,000 integrations dropped with a linear baseline. ExoTiC-MIRI:
  jump 15, background columns 12-22 and 50-68, box of 9; leaf L3 masks both groups, drops 2,000, line plus
  exponential. Zenodo 20089901 `hd209_ExoTiC_tree_four_leaf_spectra.txt`: columns 1, 6, 7, depths as fractions [I].
- Public timing controls on WASP-39b and HAT-P-12b MIRI (arXiv:2610.19328, repository TTV_JWST_paper): last group
  masked, dark and flat run, RSCD skipped (`skip_dark_current False`, `skip_flat_field False`, `skip_rscd True` in
  their files [M]), jump 8,
  `bg_hw` 11, `spec_hw` 5, `p7thresh` 10, trim 50, 4 sigma 20-point
  clip, line plus exponential plus position and width [I]. HAT-P-12b's MIRI reduction is unpublished (Bouwman).
- Groups: the audit starts with first and last masked, reset on, RSCD off; with 7 groups HD 209458b cannot lose 5.
  EMI: `emicorr` (390 Hz, 10 Hz) exists since jwst 1.13, after Powell; never with `remove_390hz` too [I]: OPEN, no
  todo item. Gain: the current CRDS map, Powell's 3.1 e-/DN as a comparison: OPEN, todo item 2.
- R = 100 undersamples MIRI (Bell et al. 2024, DOI 10.1038/s41550-024-02230-x, 0.5 um bins; Stevenson et al. 2025,
  arXiv:2508.05961, 6-8 rows a channel) [I]. SETTLED: MIRI bins are the baseline paper's (`methods.md` "Light
  curves"). The 5 um blue edge sits above the wavelength fold below about 4.5 um: SETTLED (`methods.md` "Data").
- The survey bar fails Powell's own pipelines: Eureka! against SPARTA median 0.447 (offset +69.6 ppm), against
  Tiberius 0.566 (+85.1 ppm); error ratios 1.089 and 0.853, no bin beyond 2 sigma; inside 5-10 um 0.461 and
  0.592, past 10 um 0.300 and 0.421 [I]. OPEN: todo item 9.
- References [I]: WASP-39b SOSS Carter `5502_2` / `5502_3` (108 and 27 points); WASP-96b Radica 2026; HAT-P-12b SOSS
  Heinke `6155_3`; WASP-166b Mayo `5951_1` (119); WASP-94Ab Mukherjee FIREFLy `6047_1`; TOI-1130b Barat `6013_1`,
  `6013_2`; WASP-39b MIRI Powell Eureka! `5352_3`; HAT-P-12b MIRI CASCADe `6155_1` (39) and TEATRO `6155_2` (36), no
  bin widths [M, manifest]; HD 209458b Chubb L3. Archive `PL_TRANDEP` is in percent. OPEN: known answers not set.
- Smaller items [I]: Powell et al. tested a brighter-fatter linearity correction (under 1 sigma at every
  wavelength), and Grant et al. examined it on WASP-17b; second references `5078_1` (Feinstein, WASP-39b SOSS),
  `5995_1` (Wang, WASP-96b SOSS, 278 points) and the Chubb leaves L1, L2 and L4, whose reductions and bin origins
  agree within the errors; the Archive `BANDWIDTH` column is a full width in some tables and a half width in
  others. OPEN, no todo item.

### Outside reviews: draft recipes of the other modes

One independent reviewer read each draft recipe (control files, a table of every setting with its source, a
report) against its baseline record and the papers. No reduction was run. A number is [I] unless a tracked log
is named. The modes are built since; a finding marked OPEN here is open only where no later entry answers it. The full
reviews are not kept.

#### NIRCam grism (F322W2, F444W); baseline Zenodo 25105532 (WASP-80b)

- The baseline is kept: it is a survey planet and its files run in Eureka! 1.4. It has no stage products, and
  its F322W2 Stages 1-3 are from a 2022 pipeline. Zenodo 10780449 (WASP-107b) holds the same set of files.
- WASP-39b F322W2 runs first, as the stage-by-stage match: Stage 3 and Stage 4 against Zenodo 10161743 on its
  49 bins [M for Stage 4, `records/reduction_checks/baseline_nircam/`].
- Known answers that are not like for like: the Fu et al. 2024 HD 189733b spectrum carries stellar and
  night-side corrections. Against the uncorrected Zhang et al. 2025 spectrum it differs by -177 ppm at 2.42 um,
  -75 ppm at 3.8 um and -189 ppm in F444W (errors 24-31 ppm). Zhang et al. 2025 is the reference.
- Fixed limb darkening on WASP-80b: the Stagger grid has no dwarf below 4500 K, so the node used is 357 K too
  hot. A noise-free calculation against the baseline's own tables gives depths lower by 87-217 ppm, with a tilt
  of 130 ppm across F322W2 and 83 ppm across F444W (bin errors 69 and 97 ppm). That size is not the Stagger
  gap: every fixed grid sits as far below the baseline's shifted tables [M]. The Stagger gap itself is +36 ppm
  in mean and -102 ppm in tilt on F322W2. MEASURED: "Reduction checks: results", "Limb-darkening grid". Xue et
  al. 2024 report a mismatch of 3D-model coefficients on HD 209458b, with no size.
- `minimum_sigclip_groups 10` (the baseline's value) changes the cosmic-ray method for all of WASP-39b F322W2:
  its four files hold 91-92 integrations; every other NIRCam visit of the first seven has 106 or more per file;
  WASP-107b F444W (added later) averages 89.
- WASP-80b F444W: the baseline's three fixed spots overlap the planet from about 0.04 h to 0.93 h after
  mid-transit, in a 2.13 h transit. A mask in time removes most of the egress and weakens that filter's orbit.
- HD 189733b F322W2 spot crossing: phases -0.0005947 to +0.0068871 (Fu et al. 2024, analyses A and B).
- Start trim: the baseline gives 29 min and 42 min and an end trim; cadence runs from 2 s to 81 s over the
  visits. Recommended: 30 min at the start for both filters, no end trim. No paper gives the size.
- F444W wavelengths: with `poly_wavelength True` Eureka! uses a built-in straight line. Published errors of
  the archive scale are 30-50 nm, two thirds of an R = 100 bin. Check against the pipeline array and one
  stellar line (within 5 nm) before the first F444W visit.
- Saturation and the jump step are untested on the 3- to 6-group visits (HD 189733b, HD 209458b); Fu et al.
  2024 turned the jump step off.
- `nfiles 1` makes the median frame from the first file only (the settling part of a visit); the baseline
  used 4 and 100. Fixed on NIRCam and MIRI, where the driver uses every file; NIRSpec still has 1.
- 1/f: none, as the baseline; Bell et al. 2023 report a 157-161 ppm constant shift of unknown cause with it
  on. One measured run with it on.
- No science bin may start below 2.40 um or end above 5.045 um: the limb-darkening passbands end there.
- Kept as the baseline: `spec_hw` 9 and 5, `bg_hw` 14 and 15, the windows, wavelength ranges 2.45-3.95 and
  3.89-5.045 um. No thermal-dilution correction (4 ppm at 2.5 um to 28 ppm at 5 um on HD 189733b).

#### MIRI LRS slitless; baseline Zenodo 10055845 (Powell et al. 2024, WASP-39b)

- The baseline is right for Stages 1-4; no better record exists. It was made with Eureka! 0.9, jwst 1.8.3.
- WASP-80b 1177/1: its paper reports three occulted spots in the MIRI light curve and gives no time window, so
  the mask-in-time rule could not be applied as written (`targets.toml` holds a window since, with its source). Its only known answer is a spot-model spectrum with a
  GP, and Bell et al. name the visit for the shadowed-region effect.
- The driver's bad-column rule did nothing on MIRI (fixed: it reads the dispersion axis). It assumed dispersion along
  array columns, and
  Eureka! labels MIRI's dispersion axis with detector row numbers. Stage 4 only warns when nothing matches.
- `gain 3.1` of the baseline cannot run: the driver refuses a gain in the Stage 3 file. Recommended: the CRDS
  gain map through the existing repair (11 of 16 public slitless files use the CRDS gain).
- The ramp must be fitted and applied to every bin: see "MIRI: fits of the published light curves" under
  "Reduction checks: results" [M]. The 9-10 um bins move by 260-600 ppm although they do not prefer the ramp
  alone. Bell et al. report a sign change of the ramp with wavelength on WASP-43b: a per-bin guard is needed.
- The trim is a time: the baseline's 9 integrations are 145 s on WASP-39b and 11 s on HD 209458b. 145 s is 9,
  114, 31 and 7 integrations on the four visits. The settling time constant is about 30 minutes.
- The pass bar sits inside the published spread: on WASP-39b from 5 to 10 um the published pairs give 0.46
  (Eureka!-SPARTA), 0.59 (Eureka!-Tiberius) and 0.48 (SPARTA-Tiberius); the four published HD 209458b spectra
  give 0.26 to 0.57. The light-curve match has to carry acceptance. Superseded: MIRI is accepted on the four
  checks of `compare.py`, as every mode (`extensive_methods.md` "Where a setting comes from").
- Jump threshold 6 in jwst 2.0.1 is a different algorithm from the baseline's 7: with 100 or more
  integrations in a segment file the step clips across integrations. Segments hold about 198, 2500, 640 and
  116-118 integrations (the last is HAT-P-12b), so the branch must be guarded.
- `nfiles 1` is a step away from the baseline (100, and 15 of 16 public files).
- The wavelength solution changed (the baseline used the October 2022 one; the slitless calibration was
  updated in 2024), and the blue bins hold only 3 to 4 detector rows. Measure the shift before the comparison.
- Stagger has no dwarf node for WASP-80 (settled: the driver now uses MPS-ATLAS set 1, which brackets the host;
  `records/reduction_checks/wasp80b_spot_window/ld_check.log`). HD 209458b (7 groups) may reach saturation at
  5.0-5.5 um: count the saturation flags.
- Kept as the baseline then, and since changed for the first group (dropped), the 390 Hz noise (removed) and the decorrelation ("MIRI: one settling rule, trace terms and extraction width"): first group kept; 390 Hz removal and group-level background
  off; flat field on; decorrelation against trace position and width (15 of 16 public files use it).
- Thermal dilution: no correction; the worst case is WASP-80b (about 14 ppm at 5 um to 52 ppm at 10 um).
- The white band of 5.0-10.0 um is safer than the baseline's 5-12 um.

#### NIRISS SOSS; baseline Zenodo 19356398 (Heinke et al. 2026, HAT-P-12b, exoTEDRF 2.0.0)

- The baseline is right. Its one-choice tests are under "Reduction checks: results" [M].
- Bins: order 1 from 0.85 to 2.81 um and order 2 from 0.63 to 0.85 um, the limits of the limb-darkening
  passbands [M, throughput files].
- The software is the record's own (exoTEDRF 2.0.0, jwst 1.12.5), built by
  `records/reduction_checks/baseline_soss/env_baseline/build.sh`. A newer exoTEDRF differs: its saturation
  flag is a fixed raw count (0.80 x 62070 DN), which matters for the 2- and 3-group visits (WASP-166b,
  TOI-1130b, WASP-94Ab), and one of its 1/f options fails with the record's settings.
- The converter to Eureka! Stage 4 must mask exact-zero columns and NaN wavelengths, write wavelengths in
  microns and un-mirror the column index. Built: `soss_to_specdata.py` (`a820039`).
- WASP-166b uses the SUBSTRIP96 subarray. REAL and fixed in the driver (`cf32f25`): the background model is cut to
  its rows (10-105 of the 256-row model) and only order 1 is converted; exoTEDRF 2.0.0 writes order 2 as zeros there
  and scales on rows 5-21, columns 5-401, Mayo et al.'s box [M, `records/reduction_recipe_notes/downloads/
  2501.00609.txt`; the SOSS and MIRI field audit]. The visit has run and passes (`d95db28`).
- Zeroth-order contaminants: the standard ignores them; an F277W exposure exists for some visits only
  (HAT-P-12b and TOI-1130b have none), so one rule for every visit cannot use it.
- HAT-P-12b: a spot crossing at integrations 164-179 (about +21 ppm if left in).
- WASP-94Ab: the companion's wing sits in the rows used to scale the background (230-249).
- First known answer for Stages 4-5: Carter et al. 2024, WASP-39b.

#### NIRSpec PRISM; baseline Zenodo 17295045 (Schleich et al. 2025, WASP-39b, 2.2-5.3 um)

- Kepler-12b left the sample after this review, and PRISM was then dropped as a mode. The lines below are kept
  as written, as the record for bringing the mode back.
- The baseline is the only record with control files and products for every stage, and it is a survey visit.
  It says nothing below 2.24 um, and its fit differs from the survey's rules in almost every row.
- Time baseline: the record fits a quadratic in time; the white-light curvature is 0.0108 per day squared
  (23 sigma) and falls with wavelength. Projected size of a line alone: +141 ppm (2.2-2.5 um), +157 (2.5-3.0),
  +109 (3.0-3.5), +63 (3.5-4.0), +23 (4.0-4.5), under 10 past 4.5 um. The measured test is
  `records/reduction_checks/baseline_prism/` at `442aa4b` (see "Reduction checks: results").
- The background outlier rejection of the record (`bg_method std`, `p3thresh 5`) can never reject a pixel:
  with 11 to 13 background pixels in a column the largest possible deviation is 3.2 to 3.5 standard
  deviations. The record's hand mask covered for it. Recommended: match the record with `std`, then move to
  `median` as one measured step (all 21 timing-study PRISM files use it).
- The blue half (0.6-2.2 um; both Kepler-12b visits) has no published stage-by-stage answer. Assembled from:
  the baseline's detector and extraction keys; blue window edge at column 14 (Rustamkulov et al. 2023);
  3-column bins (the Carter & May et al. 2024 native grid); ramp and visit facts from the Kepler-12b paper;
  known answer its per-visit spectra (`data/published_spectra/raw/osf_t654a/native_spectra/`). It needs an
  injected-spectrum test.
- The saturation rule as drafted does not return the record's window [160, 512]: the paper keeps column 162
  as an exception, tests row 16, and "full well" must be defined (raw or bias-subtracted). The 60 % threshold
  is the record's.
- `spec_hw 6` and `bg_hw 9` mean 13 aperture rows and 11 background pixels in Eureka! 1.4, against the
  record's 12 and 12. No key undoes this.
- The record's spectrum fails the survey's bar against the six other published spectra of the visit (median
  0.60 to 0.75 sigma, after constants of -89 to +132 ppm). By the Carter & May errors, PRISM bins of WASP-39b
  would win the overlap rule at 2.24-2.8 um and narrowly at 4.0-5.15 um.
- Fixed limb darkening shifts WASP-39b by +77 ppm (2.06-3.0 um), +40 (3-4 um) and +34 (4-5.6 um).
- Kepler-12b: its paper cut 15 minutes and fitted a 5.6-6.1 h exponential; with no trim one exponential may
  follow the short settling (up to about 100 ppm at 1 um). It prefers correlated noise by ln B = 27.7, so our
  errors may fall below the 0.7 error-ratio limit.
- The sampler settings in the draft are the record's (20 walkers, 5000 steps); the driver's are 50, 3000.
- `nfiles 10` depends on machine memory; the driver should refuse a batch smaller than the number of segments.
- The automatic column rule at 7 sigma misses 2 of the record's 5 hand-listed columns (noisier bins, no bias).

#### NIRCam and MIRI recipes after the first runs

Two independent reviews read the shipped NIRCam grism and MIRI LRS recipes against the code, the records and the
papers once the first visits had run. A later pass checked each finding against the files. Verdicts: REAL (a defect
or misstatement not yet recorded), RECORDED (real, already written down as open or unmeasured), SETTLED (the docs
hold a decision with its reason), WRONG. The full reviews are not kept.

- NIRCam, F444W has no known-answer pass. RECORDED: the HD 189733b F444W run stopped at the white-light chain floor
  (commit `7ef2df3` changed what the floor gates). The stale "against Fu et al." line in "HD 189733b F444W (1633/5)
  through the driver" is corrected (the reference is the Zhang et al. 2025 spectrum). The rerun is done
  (`dc15d76`; accepted on its slope), and WASP-107b F444W passes.
- NIRCam, the F322W2 reference is the Carter et al. R = 100 spectrum and not Ahrer et al. REAL (wording); the known
  answers in "Reduction" are corrected, and the stage-by-stage match stays on the Ahrer et al. control files.
- NIRCam, "reproduced first, each setting a measured step away" overstates. REAL (wording); "Where a setting comes
  from" is reworded.
- NIRCam, the 1/f steps of the visit papers, the 30 min start trim, and the trace-position, width and quadratic
  terms are not used. SETTLED ("Data", "Light curves"); sizes are measured on the pilot only.
- NIRCam, the jump threshold depends on the branch. Partly REAL: WASP-107b F444W has 89-90 integrations in every file, so
  the two-point method applies on all of them; the notes entry and the table row are corrected. Fu et
  al.'s jump-off setting on HD 189733b is RECORDED, unmeasured.
- NIRCam, aperture, clipping and hand masks. SETTLED. OPEN: the reconciliation with the records' hand masks for
  WASP-80b NIRCam, WASP-107b and Xue et al.'s five channels.
- NIRCam, the WASP-80b F444W spot mask removes 58.4 min of the transit (46 %). The choice is SETTLED; the wording
  was REAL and now states the sizes. OPEN: the effect on the orbit, and a mask against the paper's spot model.
- NIRCam, fixed limb darkening, and a band-integration test that covers seven visits. SETTLED and RECORDED; the gap
  was REAL; the band integration has since run through the driver on every visit, these two included
  (`records/reduction_checks/ld_band_soss_miri/step_repair/logs/driver_path_step.csv`).
- NIRCam, the release guard did not cover NIRCam, and `nfiles` is a ceiling. REAL: the guard is patched in commit
  `1d02cd8` (every Eureka! step of every mode refuses another release, with a test); the two `nfiles` table rows
  are reworded.
- NIRCam, `poly_wavelength` "in every public file". REAL: the ERS WASP-39b file leaves the key out; the F444W
  stellar-line check was both owed and done. Both corrected; the stellar-line check is owed. The HD 209458b "1 bin
  cut" was stale (the re-placed grid keeps all 25): corrected.
- NIRCam, the inferred column correspondence of the comparison references. RECORDED; no change.
- NIRCam, GJ 3470b `_R100` file names hold 0.015 um bins. REAL (naming): stated in "What the papers on each planet
  did". The rename is the maintainer's call.
- MIRI, the rule in `methods.md` ("accepted on the light-curve match") against the four-check bar that `compare.py`
  applies. REAL: both docs now describe the four checks, and WASP-39b MIRI passes them.
- MIRI, the pass-bar grid on the same detector rows of a new map. SETTLED; one sentence was unclear and is reworded.
- MIRI, the start-trim counts. REAL: corrected (9, 114, 6, 31 and 23 integrations). Longer published trims: SETTLED.
- MIRI, "reference pixels run" and RSCD "run" (the public timing controls). REAL: jwst skips the reference-pixel
  step on this subarray, and the public controls skip RSCD; both corrected.
- MIRI, the first group kept, the jump branch, the 390 Hz and group-level background steps, and the extraction
  against other visits. SETTLED or RECORDED; no change.
- MIRI, the static-flag trace runs over every row. REAL in the code; its effect on MIRI is not recorded. Restricting it
  to the window needs a `stage3_revision` raise in every mode. Not changed; the maintainer decides.
- MIRI, the WASP-80b hand mask. The review's three retained rows are WRONG: 193 and 352 are in the static-flag rows
  and 389 is outside 5-10 um (reconciliation in the `mask_columns` row). Rows 351-353 are half of one native bin
  (RECORDED); TESTED: "MIRI neighbour rows of the static-flag rule".
- MIRI, the r0 prior bound is unsourced. REAL (doc): the row now says it is ours and gives the two papers' priors. The
  r1 bound 5-500, a Gaussian process and a quadratic term: RECORDED or SETTLED.
- MIRI, "free limb darkening is not in Eureka! 1.4". Half REAL: free limb darkening is possible, starry was dropped.
  Corrected.
- MIRI, the WASP-80b mask against the fleck model (47.6 min, 37 % of the transit), and HD 209458b's fixed
  geometry. SETTLED; the sizes of the mask are stated, the size of the geometry is not recorded.

### Outside reviews: public code and issue trackers

A search of public repositories and of the Eureka! issue tracker, for choices that the saved records do not
settle. Each find was opened; a line is [M] only where this project re-read the source.

- **Background rows differ by Eureka! release.** Stage 3 sets the rows from `bg_hw` on every pass, whatever
  `bg_y1` and `bg_y2` say. Release 0.9 fits rows from s+h+1 above the trace, 0.10 to 1.4 from s+h+2, and the
  development branch from s+h+1 again [M for 1.4; the other releases as read by the search]. The PRISM, MIRI and
  NIRCam F322W2 baselines ran 0.9, so a stage-by-stage match of those modes crosses this one-row change. OPEN:
  measured as one step of each mode's replica; the G395 baseline (WASP-15b) passes with 1.4 as it is.
- **Stage 3 row-by-row background is broken in 1.4** (it runs before NaN and flagged pixels are masked; Eureka!
  issues 719 and 905, the first on HD 189733b 1633). The developers advise the group-level correction in Stage 1.
  For NIRCam neither is run: `grouplevel_bg False` in the template and every saved Stage 1 file, and Stage 3
  fits the background per column only. The 1/f noise left in the light curves is under "Outside reviews:
  reductions", the review of the NIRCam, MIRI and SOSS recipes.
- **Flux drops in the last segment of a MIRI visit** went away with a jump threshold of 8 and
  `minimum_sigclip_groups` 10 (Eureka! issue 846, open). OPEN: evidence for the NIRCam and MIRI jump rows; the
  same symptom as the missing cosmic-ray flags of `errors_found.md`.
- **Saturation flags can be overwritten by DO_NOT_USE flags** (Eureka! issue 724, open). OPEN for the PRISM
  saturation rule.
- **Fixes on the development branch after 1.4** that can move a spectrum: Stage 4 binning with temporarily masked
  columns, the `wave_max` column of the Stage 4 outlier test, the first bin edge (moved to the midpoint to the
  next pixel, f183b3ac4b [I]). OPEN: whether each was checked against
  the driver is not recorded; the other modes are built on 1.4. The gain-map and median-frame issues are closed upstream.
- **A public exoTEDRF-to-Eureka! converter** and exoTEDRF Stage 3 configurations exist for four survey SOSS
  visits (HAT-P-12b 1281/3, WASP-39b 1366/1, WASP-96b 2734/2, WASP-166b 2062/4) in the repository of a timing
  paper (repository TTV_JWST_paper, MIT). Its jump and outlier thresholds are far below the exoTEDRF defaults
  (jump 4 to 8 against 15; outliers 3 against 15 and 10). Three cautions: it averages two wavelength extensions,
  which is wrong for exoTEDRF 2.2.0 and later; it labels the flux in electrons where the product is in DN/s; it
  masks nothing. Not used: our own converter is built (`soss_to_specdata.py`). It is not a source of settings (the SOSS baseline is the
  HAT-P-12b record).
- **stcal 1.22.1** "fixed logic that could turn sigma clipping off" in the jump step; the survey runs 1.22.0 [I,
  the change log as the search read it]. Whether it touches our runs is not checked. OPEN, not planned.
- **exoTEDRF 2.4.2** fixed an optimal-extraction error swap and zero flux when the aperture leaves the detector [I,
  the change log as the search read it]. The published HAT-P-12b record ran 2.0.0, before it.
- **jwst 1.8.2 and 1.8.3 have no sigma-clip branch in the jump step** (stcal change log). SETTLED for the PRISM
  and NIRCam F322W2 baselines: their Stage 1 used the two-point difference.
- **CASCADe's MIRI LRS bin files** give the edges of the HAT-P-12b CASCADe spectrum, which is on disk with centres
  only (the CASCADe repository on GitLab, GPL-3.0). The bin file and `cpm_model.py` are copied in
  `records/reduction_checks/miri_pass_bar_traces/hatp12b_cascade/downloads/`.
- **Group trimming by group count** (ExoTiC-MIRI documentation) and **Tiberius's PRISM saturation override**
  (a whole column is flagged at 0.9 of full well) are second statements for two not-clear-cut rows. OPEN.
