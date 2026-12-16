You are an independent expert on JWST NIRSpec transit data reduction. Read-only: change no file. You may search the
web and read papers; cite only papers you have checked exist (arXiv id or DOI, with the section), and quote the key
sentence. Check independently: do not assume the project's notes are right. Where you cannot establish something,
say so.

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey of 15 planets reduces public JWST transits in
house with Eureka! 1.4 (jwst 2.0.1, CRDS jwst_1535.pmap; python at
/home/imalsky/VULCAN_Project/.eureka-env/bin/python, source under its site-packages/eureka). The rule is one method
for every planet, no per-planet special case, and to follow the published papers and the field as closely as
possible. This brief is about the NIRSpec G395H (9 visits) and G395M (2 visits) recipe, which follows the
BOWIE-ALIGN Eureka! reductions (HAT-P-30b: Claringbold et al. 2026, arXiv:2601.13104).

Read first:
- code/reduction_pipeline/RECIPE_USED.md (every setting with its source), reduce.py, white_fit.py, compare.py,
  templates/, targets.toml.
- records/reduction_recipe_notes/register/open_choices.md and choice_register.csv (every choice, its status).
- records/reduction_checks/results.md, section "Bad pixels in the extraction".
- records/reduction_checks/outlier_bins/ (repair_grid.log, gain_offset_test.log, w166_rerun_columns.log, HAT-P-12b.log).
- records/reduction_recipe_notes/reviews/field_audit_g395.md (an earlier audit), public_control_files/, and the
  BOWIE-ALIGN control files under data/published_spectra/raw/zenodo_18682265 and zenodo_14779026.
- records/reduction_recipe_notes/downloads/2501.00609.txt (Mayo et al. 2025, WASP-166b), 2507.18722.txt (HAT-P-12b).

Questions. For each: your verdict, the evidence (papers and what you verified in code or files), the value or rule
you recommend for ALL visits, and whether it is PUBLISHED (a named paper states it), DEFAULT (Eureka!'s), or
NO-PRECEDENT.

Q1. The median-frame outlier test. The driver repairs two defects of Eureka! 1.4 in Stage 3 (reduce.py:
repair_gain_map_cut, repair_median_frame_clip). The first is Eureka!'s own later fix. The second makes the
median-frame sigma clip (median_thresh, window_len) run on every row; as shipped it never acts on NIRSpec, so every
published Eureka! 1.x G395 reduction effectively ran without it. Without it an unflagged hot pixel biases HAT-P-12b's
bin near 4.17 um by 3.8 sigma. (a) Verify both defects in the installed source. (b) Should a survey that "follows
the papers" keep the clip repair on, or use the gain fix alone? (c) median_thresh 5 (most control files) or 3 (the
HAT-P-30b files)? (d) Any risk that the repaired clip removes real signal on bright stars (the profile peak)?

Q2. A rule for bad detector columns. WASP-166b (G395M) has an outlier bin at 3.465-3.483 um: ours 3304 +- 41 ppm,
Mayo et al. 2857 +- 56 ppm. After both repairs, detector columns 1096 and 1097 still give depths of 5116 and 3930 ppm
against 3059 +- 275 for the 80 columns around them (w166_rerun_columns.log); 1096 holds a dead pixel next to the trace
peak. Mayo et al. (App. A.4) masked 10 columns by hand. Our Stage 4 column test is mad_sigma 15, mad_box_width 20
(from the HAT-P-30b paper's text); it masks 3 of 1274 columns and none of these. Eureka!'s default (7, 21) masks 18,
including 1095 and 1096 but not 1097. We want one automatic rule for every visit and no hand masks. What do published
G395 reductions do about such columns (manual masks, DQ-based masks, thresholds)? Which rule do you recommend: the
Eureka! default, the paper's 15/20, a DQ-based rule (mask a column whose aperture holds a DO_NOT_USE pixel within N
pixels of the trace centre), or a test on per-column depth? Give the exact rule and its risks.

Q3. Light from other stars. For each of the 15 hosts (HAT-P-12, HAT-P-26, HAT-P-30, HAT-P-1, HD 189733, HD 209458,
Kepler-12, NGTS-2, TOI-1130, WASP-15, WASP-39, WASP-80, WASP-94A, WASP-96, WASP-166): is there a known companion or
field star that can put light in the NIRSpec S1600A1 aperture or in the background rows of SUB2048, and how large
is the dilution at 3-5 um? What do the papers on these visits do about it? State which you verified.

Q4. Correlated noise. The driver fits one error multiplier per light curve and lists the binning (Allan) curve of the
residuals, with no further inflation. What do published G395 analyses do (a red-noise beta factor, nothing, a GP)?
Recommend one rule for all visits, and say when a visit should be stopped for it.

Q5. Settings where the driver differs from every BOWIE-ALIGN control file (rows marked "ours" in the register):
Stage 3 ywindow [0,32] against [1,30]; Stage 2 slit_y_low/high left at Eureka!'s -1/50 against None; NRS2
ignore_low None against 600 in Stage 1 group-level background; bg_method median on both detectors against std on
NRS2 (note that in 1.4 it only sets the scatter estimate of the outlier rejection); skip_saturation False on both
detectors; minmu 0.2 against Eureka!'s code default 0.1 in the limb-darkening calculation; clip_unbinned off against
on in the HAT-P-30b files; channel fits at 50 walkers, 3000 steps, 1000 burn (the paper's text, stated for the white
fit) against 100 or 50 walkers, 5000 steps, 2000 burn in the files; lsq_first True (paper text) against False
(files). Each is being measured on HAT-P-30b from raw data. For each, say which value a survey that follows the papers
should adopt if the measured effect is below the noise, and flag any where the choice can matter on other targets
(bright stars near saturation: WASP-166b, HD 189733b) even if HAT-P-30b shows nothing.

Q6. Code review of two commits in this repository (git show): bbabd0e ("adopt the four settings on which every
published control file agrees") and the Stage 3 revision guard (STAGE3_REVISION, stage3_is_current, and its use in
reduce.py and queue.sh, commit 966e480). Report real defects only, with file and line.

Q7. Anything else in the G395 recipe that you judge wrong or risky for a published-quality spectrum, in order of
importance, limited to what can change a spectrum by more than about 0.3 of a bin error.

Answer compactly: one section per question, tables where they help, and end with one table of recommended changes
(setting, from, to, class, evidence).
