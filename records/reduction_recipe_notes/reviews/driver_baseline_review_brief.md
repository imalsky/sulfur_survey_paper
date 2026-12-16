You are an independent reviewer of a numerics change to a JWST data-reduction driver. Read-only: change no file.

Repository: workspace:sulfur_survey_paper (a wrapper around Eureka! 1.4, jwst 2.0.1, for NIRSpec
G395H and G395M transit time series). The change under review is the diff in
(a scratch file) (four commits, `git diff 480ec6d HEAD -- code/`). The code is in
code/reduction_pipeline/ (reduce.py, compare.py, templates/S1-S4.ecf, targets.toml, RECIPE_USED.md, tests/).
Installed Eureka!: workspace:.eureka-env/lib/python3.12/site-packages/eureka.

What the change is meant to do:
1. Bring the Stage 1-4 settings to those of one published reduction, the "baseline" (BOWIE-ALIGN WASP-15b; its
   control files are in data/published_spectra/raw/zenodo_14779026/extraction_input_files/Eureka_r1/
   Eureka_WASP-15b_control_files/), except for listed departures. The intended remaining differences are in
   records/reduction_checks/baseline_w15/resolved_settings.log (made by resolved_settings.py beside it); the
   measured steps behind each choice are in records/reduction_checks/results.md, entry "Setting steps on WASP-15b".
2. Add an automatic bad-column rule at Stage 4: Eureka!'s own column test (mad_sigma 7, mad_box_width 21), plus
   `mask_columns` = each column of the Stage 3 window that has a pixel flagged DO_NOT_USE in every integration within
   one row of the trace, and the column on each side. reduce.py computes the list from the Stage 2 calints files
   when Stage 3 ends (static_dq_columns) and saves it in the STAGE3_COMPLETE record; Stage 4 reads it.
3. Record the Stage 1-3 revision in compare.json, and keep the pass-bar reference spectra inside this repository.

Please check, independently, and report findings ranked by severity (bug / risk / nit), each with file and line:
- static_dq_columns: is the column index it returns the same coordinate that Eureka! 1.4 Stage 4 compares with
  `mask_columns` (s4_genLC.py, `spec.optmask.x.values == w`)? Consider xwindow, the Stage 2 cut-out (SLTSTRT1),
  subarrays, and whether Stage 3 changes the x coordinate (curvature correction, trimming). Is the trace estimate
  (brightest row of the summed images, running median over 21 columns) safe for a tilted trace at the window
  edges, for G395M, and for columns with little light? Are the DQ and SCI arrays of a calints file in the layout
  assumed (integration, row, column)? Does AND-ing over files behave when a file has no integrations?
- write_bins: the new empty-bin guard. Is `x` in the Stage 3 SpecData file aligned with `wave_1d`? Could a bin
  dropped for low coverage still raise? Is the comparison of bin edges with wave_1d right for bins at the edges?
- render and run_stage: the order of operations (Stage 2 files must still exist when the list is computed; the
  record must be written only when Stage 3 finished); anything that reads a STAGE3_COMPLETE record without
  "masked_columns".
- templates: does each changed key take effect in Eureka! 1.4 as intended (jump_rejection_threshold 6.0,
  expand_mask 8, bg_y1/bg_y2, slit_y_low/high None in Stage 2, window_len 20 in Stage 3, mad_sigma 7,
  mad_box_width 21, box_width 5, maxiters 10, minmu 0.1, mask_columns as a rendered Python list)? Is "None" parsed
  as None for slit_y_low? Is a rendered list with spaces parsed correctly by Eureka!'s control-file reader?
- load_settings / compare.py / build_survey.py: the pub_file path change (relative to the paper folder), and
  compare.stage3_revision.
- tests/test_driver.py: do the two new tests fail without the code they cover? Name a missing test only if a
  decision rests on it.
- RECIPE_USED.md: any row that no longer matches the templates or targets.toml.
Also say whether any setting in resolved_settings.log that is described as having no effect could in fact change
a number in Eureka! 1.4.

Answer in short plain sentences. Say what you verified by reading code and what you infer. Do not rerun the
reduction; you may run small read-only Python checks with workspace:.eureka-env/bin/python -E -s
(set no files).
