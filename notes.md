# Notes: methods tried

The methods tried in the survey, so that none is tried twice. One entry per method, grouped by topic. Each entry
says what was tried, the result, the verdict and why, and where the record is. The rules are in `methods.md`; their
detail is in `extensive_methods.md`, named here by heading. Numbers are tagged [M] measured, [E] estimated or [I]
inferred. Retrieval entries that rest on vulcan-retrieval name its `notes.md` heading ("VR notes").

## Current state

- Sample: 15 planets and 30 visits: 21 NIRSpec and NIRCam visits reduced in house, 9 NIRISS SOSS and MIRI LRS
  visits used as published until their mode passes (`methods.md` "The 15 planets").
- Reductions: only G395H and G395M have run; all made before the two Eureka! repairs are stale. HAT-P-30b and
  WASP-166b (offset +38 to +42 ppm, unexplained), rerun with both repairs, pass. PRISM, NIRCam, MIRI, SOSS: not run.
- The G395H baseline (WASP-15b): the published Stage 1 images reproduce the published spectrum. From raw data, NRS2
  is 72-76 ppm below it, traced to unflagged cosmic rays in the published Stage 1; it still passes the bar, which
  removes a constant offset (NRS2; NRS1 is being redone). The cause is the jwst cosmic-ray step at threshold
  15: what it flags depends on the length of each file (`docs/errors_found.md` item 8). One rule for the survey is open.
- Errors found in published reductions, in Eureka! and in our work are listed in `docs/errors_found.md`.
- Retrieval: interim specs on published spectra. The HD 189733b fit finished; the WASP-39b fit stopped unfinished and
  failed its cold check. On that saved WASP-39b posterior the full-batch cold check passes its shift limit and
  fails its lost-rows limit (19-21 % against 15 %), so a final WASP-39b run would stop on it; open in `todo.md`.
  The final runs wait for the in-house spectra.

## Sample selection

- **Ranking by expected sulfur information.** The planets that pass the cuts were ranked by one scale height against
  the bin error near 4 um, mass precision, coverage and population spread. It gave a sample of 20.
  Superseded, not failed: the later rule "no unpublished data" moved five of the 20 to "Planets that could still be
  added" and left 15. Record: `extensive_methods.md` "Ranking"; `records/planet_selection/`.
- **A cut on mass precision.** Considered at 15 %. Not adopted: it would remove NGTS-2b. Record:
  `extensive_methods.md` "Cuts".
- **Reducing unpublished 4 um visits ourselves.** The first sample counted any public NIRSpec or NIRCam transit,
  published or not. Not adopted: data with no paper by their own team are not used, and no author is emailed.
  Record: `methods.md` "Public data that are not used".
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
  comes from"). Commit `bbabd0e`. Record: `docs/records/reduction_check_results.md` "The four settings adopted".
- **One-setting runs on HAT-P-30b from raw data** (register test set 1). Ten single changes (background method,
  trace mask 8, gain repair alone, `ignore_low`, `minmu`, Stage 1 `p3thresh`, saturation step, slit rows, y window,
  `median_thresh` 3; meanings from the arm labels [I]). Largest bin change 51.5 ppm (y window, NRS2, 0.47 errors);
  largest in errors 0.67 (background spread, NRS2); all pass [M]. The slit-row change moves nothing. Inconclusive for the choices: each is to be measured again against the WASP-15b files. Record:
  `records/reduction_checks/register_set1/set1_table.log`.
- **The WASP-15b baseline, rung 0.** The record's Stage 1 images through its Stage 2-5 files reproduce the published
  spectrum to +3.7 +- 10.4 ppm (NRS1) and +0.3 +- 9.6 ppm (NRS2) [M]. It needs a 3 sigma binned clip (box 5) and no
  NRS2 unbinned clip, which the record's files do not hold. Worked. Record: `docs/records/reduction_check_results.md`
  "WASP-15b baseline, first rung"; `records/reduction_checks/baseline_w15/`.
- **The WASP-15b baseline, rung 1 (raw data), NRS2.** Our jump step flags 0.39 % of pixels across the whole visit;
  the published Stage 1 flags none after integration 519. Our depths are 72-76 ppm below the published table [M].
  With the jump step skipped on the last file, -11.5 ppm [M]. Verdict: the difference is found; the published NRS2
  spectrum is about 70 ppm too deep [I]. In the pass bar's form (one offset removed, both errors) ours passes: offset
  -60.9 ppm, median 0.31 against the 0.5 limit [M]. Commit `77c40e0`. Record:
  `docs/records/reduction_check_results.md` "WASP-15b baseline, second rung".
- **Pinned versions against the papers' versions.** A HAT-P-30b rerun under jwst 1.12.2 moved two bins (3.1 and 1.0
  sigma) from a hot pixel per detector that the older reference files leave unflagged [M]. Verdict: keep jwst 2.0.1
  and `jwst_1535.pmap` pinned. Record: VR notes "Design records" (the in-house HAT-P-30b check);
  `docs/records/reduction_check_results.md` "HAT-P-30b also has an earlier known-answer reduction" (which says "a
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
  `docs/records/reduction_check_results.md` "WASP-15b baseline, first rung".
- **Bad columns: Eureka!'s column test at 15 sigma, box 20.** Meant to stand for the HAT-P-30b paper's count test.
  On WASP-166b it masks 3 of 1274 columns and none in the outlier bin [M]. Failed.
- **Bad columns: 10 columns by hand (Mayo et al. 2025).** Fixes the WASP-166b bin (2874 +- 52 ppm against 2857 +- 56)
  [M]. Not adopted: no hand masks.
- **Bad columns: the automatic rule** (7 sigma, box 21, plus columns beside a permanently flagged pixel). WASP-166b
  bin 2861 +- 49 ppm; HAT-P-30b still passes [M]. Worked: adopted. Record: `records/reduction_checks/outlier_bins/
  column_rule.log`.
- **A trace-position and width baseline on WASP-166b** (as Mayo et al. 2025 fit). Changed one channel by 0.46 sigma,
  most much less [M, outside review]. Not adopted: a line in time is the baseline's model. Record:
  `docs/reviews/reduction_reviews.md` Q7.

## Reduction: light curves and fits

- **One orbit shared by the two detectors.** The first six reductions used it. Recommended by one outside audit.
  Not adopted: each detector is fitted alone, as BOWIE-ALIGN does. The change moved WASP-39b by 0.36 sigma median on
  NRS1, 0.72 at most [M]. Record: `docs/records/reduction_check_results.md` (WASP-39b); `docs/reviews/field_audit_g395.md`.
- **An automatic step search on the white-light residuals.** A jump over 10 "sigma" was added as a step. Injected
  jumps of 100-2500 ppm escaped and biased depths by +49 to +169 ppm, and by -207 ppm on WASP-96b, whose
  searchable window was 6 integrations [M, outside review]. Failed: replaced by steps only where a paper names the event, with two screens
  that only stop a visit. Record: `docs/reviews/reduction_reviews.md`.
- **Steps at TOI-1130b's exposure boundaries.** Fitted as a test in the review of the superseded step search, on
  the old reductions: median depths moved by -104 ppm (NRS1) and -3 ppm (NRS2) [M, outside review]. Not adopted: no
  paper names an event there. Inconclusive whether a jump is real; not yet checked on the current reductions.
  Record: same review, section 4; `records/reduction_checks/ephem_check/`.
- **Removing one integration of the WASP-39b tilt event.** The first six reductions removed only 270. Changed to
  three (270-272), as Alderson et al. 2023; the bin scatter against the shared-orbit run rose from 0.10 to 0.19
  sigma [M]. Commit `7ed5379`. Record: `docs/records/reduction_check_results.md` (WASP-39b).
- **Clipping the unbinned light curves.** On HAT-P-30b: NRS2 -12 ppm, bins up to 31.5 ppm, white-light error
  multipliers 1.59 and 1.45 to 1.69 and 1.72 [M]. Not adopted. Record: `docs/records/reduction_check_results.md` "The
  four settings adopted".
- **A 3 sigma binned clip for every visit.** It reproduces the published WASP-15b light curves, but the published
  HAT-P-30b ones mask 1 point of 56,425, as 5 sigma does [M]. Not adopted: 5 sigma for every visit. Record:
  `records/reduction_checks/baseline_w15/published_mask_counts.log`.
- **Inflating errors by the correlated-noise ratio, and stopping a visit above 1.5.** Proposed by an outside
  review; WASP-166b's white-light ratio is 1.67 and would stop [M]. Not adopted: the ratio is listed only, as in the
  papers the recipe follows. Record: `records/reduction_checks/red_noise/white_beta.log`; `register/outside_choices.csv`.
- **No error multiplier.** The HAT-P-30b run without one; adding a free multiplier gave 0.25 and 0.32 sigma from the
  published bins [M]. Worked: a multiplier on every light curve. Record: `records/reduction_checks/HAT-P-30b_checks/`.
- **Chain length 50 x 3000.** Kept chains are 26-31 autocorrelation times (white light) and at least 36 (channels)
  [M]. Worked, but to be measured again against the WASP-15b files (50 x 1000). Record: `extensive_methods.md`
  "Light curves".

## Reduction: comparison with published spectra

- **NIRISS SOSS with Eureka! 1.4 alone (pilot on WASP-39b and WASP-96b).** Two of seven comparisons pass clear of
  the bar, five sit within chain noise of it or fail, and WASP-96b order 1 is 163 +- 32 ppm too deep past 1.7 um
  for a reason not found [M]. Eureka! 1.4 has no group-level 1/f correction for SOSS, no scaled background model
  and no order decontamination [I]. Failed as the SOSS pipeline: Stages 1-3 go to exoTEDRF. Record:
  `records/reduction_checks/soss_pilot/`, `docs/records/reduction_check_results.md` "SOSS pilot".
- **TOI-1130b against the tabulated errors.** Failed the error ratio (1.40 and 1.49). The tabulated errors carry no
  inflation; with the paper's own factor (about 1.38) it passes, 0.46 and 0.44 sigma [M]. The common-mode method and
  native-then-bin fitting are ruled out as causes [M]. Record: `records/reduction_checks/TOI-1130b_checks/`.
- **WASP-96b against the exoTEDRF table.** Failed (error ratios 1.48 and 1.59). Against the paper's Eureka! spectrum
  it passes, 0.08 and 0.39 sigma [M]. The paper's own two reductions fail against each other. An offset of 48 and 124
  ppm remains; orbit and limb darkening explain about -27 and +14 ppm [M]. Inconclusive for the offset. Record:
  `records/reduction_checks/WASP-96b_checks/`.
- **WASP-166b against Mayo et al. 2025.** Passes (0.25 sigma) with a +42 ppm offset; the column-rule arms give +38
  ppm [M]. The cause of the offset is open. Record: `records/reduction_checks/rerun_4d06b6b/`,
  `outlier_bins/column_rule.log`.
- **HAT-P-30b known answer.** Passes from raw data, 0.09 and 0.17 sigma, offsets 13 and 12 ppm [M]. The +12 ppm comes
  mostly from the white-light orbit, inside 1 sigma [M]. Worked. Commit `4d06b6b`. Record:
  `records/reduction_checks/rerun_4d06b6b/`.

## Retrieval: model and priors

- **A grey cloud deck.** Eight fits ran under it. On WASP-39b the deck gave S/O 0.17 x solar against 2.70 under the
  power-law cloud, with a best log-likelihood 18.1 lower [M]. Failed: all eight fits withdrawn; the power-law cloud
  for every planet. Record: VR notes "Survey: wasp39b_soss_powerlaw", "Survey: the grey-deck fits (withdrawn)".
- **A 10 bar chemistry bottom.** Moved the WASP-39b spectrum by 43-583 ppm against 100 bar at Tint 100-300 K [M].
  Failed: the bottom is 100 bar. 1000 bar was rejected as too deep. Record:
  `records/retrieval_method_checks/grid/deep_bottom/`.
- **Tint floor 200 K, then 100 K.** At 200 K the WASP-39b fit sat on the floor; its likelihood is flat to 100 K [M].
  The 200 K floor did not protect the NIRSpec band from the bottom error [M]. Adopted: 100 K. Commit `92cc521`.
  Record: `extensive_methods.md` "The Tint floor".
- **T at 1 bar in place of Tint.** Kept 13-27 % of the T-P box against 62-77 % with Tint [M]. Not adopted. Record:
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
- **Dropping outlier bins in the spec builder.** `build_survey.py` drops a bin 5 of its errors from the median of
  its six neighbours [M, code]. methods.md says outlier bins are never dropped. Open: a contradiction for the
  maintainer. Record: `code/retrieval_spec_builder/build_survey.py`.
- **Absorber screen.** Leave-one-out on six planets: H2CO and CS passed the gate on one planet each [M]. Adopted:
  both in every spec. A full-band screen of the 15 is owed. Record: VR notes "Design records" (absorber screen).
- **RT layers and model top.** 100 against 150 layers: 8.94 ppm at most; top one decade higher: 19.44 ppm at most;
  all 14 pass the 25 ppm gate [M]. Adopted: 100 layers. Record: VR notes "Design records".
- **Network row `N + CS -> S + CN` against upstream's reverse.** A tail of draws moves, up to 10.3 sigma in one bin on
  WASP-107b [M]. Kept, with an HCN caveat. Record: VR notes "Design records" (second campaign, two choices).

## Retrieval: sampler and warm starts

- **Sampler choice.** On stand-ins, nautilus had lnZ error at most 0.03 and posterior bias at most 0.01 sd [M]. SMC
  with MALA failed a funnel (lnZ error 2.02); pocoMC missed its width; NUTS found one mode [M]. Adopted: nautilus.
  Record: VR notes "Sampler".
- **A forked nautilus with spreading.** the stock package needs 62 % more calls, but the fork biases lnZ about 0.02 low and overstates n_eff [M]. Not
  adopted: the stock package. Record: same.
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
  sigma and S/O by -0.08. Verdict: the shift limit works; the lost-rows limit is open. Record:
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
- **A starspot term for every planet.** An outside review recommends no term in the main fit and a sensitivity
  analysis for every planet; one parameter would not bring back the three dropped planets [I]. Adopted as reviewed:
  no term in the main fit, a sensitivity test for every planet. The test is not designed or run yet. Record: `docs/reviews/retrieval_reviews.md`.
- **A HAT-P-26 companion correction.** Not adopted: the candidate is unconfirmed and no paper corrects for it. Stated
  as a limitation. Record: `extensive_methods.md` "Notes on single visits".

## Reference abundances

- **Host-star abundances in place of solar.** Every ratio is quoted against Lodders 2020 solar values; the fit
  itself is in absolute abundances, so a host-relative number is post-processing [M, code]. Of 46 saved papers, 23
  quote solar only and 11 use a measured host C/O or C and O; none normalises sulfur to a measured host sulfur [I].
  Host sulfur exists for about 9 of the 15 hosts, and sources differ by up to 0.55 dex in [S/H] - [O/H], more than
  the 0.20 dex error on WASP-39b's S/O [M]. Not decided. Record: `records/planet_parameters/host_abundances/`.

## Retrieval: proposals not adopted and runs decided against

For the retrieval method. The settled choices are in `extensive_methods.md` "Decided, not reopened".

- Five proposals were not adopted:
  - an S/O contrast requirement per planet before the runs;
  - reweighting to a narrower Tirr prior;
  - the papers' composite UV spectra;
  - Mie in place of the power law;
  - a two-limb injection test.
- Six runs were decided against:
  - new RT ladders per planet;
  - repeat seeds;
  - a second HD 189733b fit on the spectrum of Zhang et al. 2025;
  - Mie on/off runs;
  - wider absorber-screen states;
  - a cold-corner test.
