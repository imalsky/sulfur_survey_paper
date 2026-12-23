# Bugs found in our own work

- Defects of our own reductions, code, checks and records. Errors in published and public work are in
  `errors_found.md`.
- Each entry: what it is, whether it changes a result, and its status (fixed with the commit, or open). An open
  entry that waits on a run or a decision names its `todo.md` item; "not planned" means no work on it is scheduled.
- Tags: [M] measured or read in the code, [E] estimated, [I] inferred. CONFIRMED means shown by a run or an
  unambiguous code read; PLAUSIBLE means read in the code and not yet shown.

## Reductions

- **WASP-96b SOSS had no comparison** [M, CONFIRMED]: its Stage 5 refit stopped part-way and left no
  `compare.json`, and nothing flagged it; found by a data audit.
  - **Changes a result?** No: the published SOSS spectrum stood in for it, and no retrieval had run on it.
  - **Status:** fixed: Stage 5 rerun (`079f972`); order 1 median 0.30, order 2 0.35, both pass. The spec builder
    refuses a product with no passing or accepted comparison.

- **Stale channel-fit control files were tracked** [M, CONFIRMED]: 1458 files in the old flat layout
  (`ecf/<det>/s5_*_chunkNN/`, 3000 steps, old paths) for seven targets, while the live ones (`s5_*/chunkNN/`) are
  ignored; WASP-80b F444W's `uncal` link to `/scratch` was tracked; five targets' bin files were not.
  - **Changes a result?** No: `compare.py` refuses a sample-count mismatch, and the live files match `targets.toml`.
  - **Status:** fixed: the flat files are untracked (left on disk), `uncal` links are ignored, the bin files are
    tracked.
  - The same for six white-fit control folders of the other ramp tag than the fit's (HAT-P-12b SOSS, HD 189733b
    F444W, HD 209458b MIRI, WASP-39b F322W2 and MIRI): moved to `superseded_stale_ecf/` and untracked.

- **Bin membership decided at a different precision than Eureka!'s** [M, CONFIRMED on the saved grids]:
  `write_bins` placed columns in bins in float64, while Eureka!'s Stage 4 compares its float32 wavelengths with
  each edge in float32. On the WASP-107b G395H published grid four edges sit on a column wavelength to 6
  decimals, so eight bins hold one column more or less than `write_bins` predicted.
  - **Changes a result?** No: Stage 4 itself did what Eureka! does; only the empty-bin and published-mask guards
    could misjudge a one-column bin at such an edge.
  - **Status:** fixed (membership in float32, with a test that fails without it).
- **The white-light sampler in `orbit.json` was not checked** [M, CONFIRMED on the products]: WASP-80b MIRI's
  white fit ran 6000 steps after `targets.toml` moved it to 12000 (its channels ran 12000), and TOI-1130b SOSS
  recorded one flat sampler entry (order 1's) for both orders.
  - **Changes a result?** No verdict: WASP-80b MIRI's white chain was 21.8 autocorrelation times at 6000 [M].
  - **Status:** fixed: `compare.py` refuses a white fit whose walkers, steps or burn-in differ from the settings;
    both visits are refitted at Stages 4-5.
- **The spec builder took an in-house spectrum without checking its own detector was judged** [M]: it matched
  the file name in `science_files` only.
  - **Changes a result?** No: every spectrum on disk has its detector judged.
  - **Status:** fixed (the builder refuses a product whose detector has no pass-bar group; a test case added).

- **SOSS wavelength labels carry exoTEDRF 2.0.0's sign error** (`errors_found.md` 15) [M]: our WASP-39b labels are 1.82 nm
  too blue. Correlation with the stellar model is 0.287 as shipped, 0.553 with no correction and 0.741 with the sign
  reversed. To add on the others: WASP-96b +0.54, WASP-107b -1.02, TOI-1130b +0.62, HAT-P-12b -0.38, WASP-166b -0.86 nm; order 2 needs
  about three quarters of each, its own shift being half of order 1's. A scan against each host's model agrees within 0.23 nm.
  - **Changes a result?** Yes: every SOSS bin's wavelength, and on WASP-39b the 1.989-2.009 um bin by +232 ppm.
  - **Status:** fixed in the code (`4cef1c5`, order 2 in the commit after its review); the six visits are being refitted. Spectra of `stage3_revision` 1 carry it.
  - Record: `records/reduction_checks/paper_differences/wasp39b_soss/wavelength_sign/`.
- **WASP-39b SOSS order 1 mask stops short of the contaminated columns** [M]: the mask copies Carter et al.'s gap and
  covers columns 821-839, but columns 840-846 read low as well. Masking them moves the 1.989-2.009 um bin from
  20649 +- 110 to 21145 +- 162 ppm. The label error above shifts the mask by 1-2 columns and is not the main cause: the same
  columns read 891 +- 142 ppm low in Carter et al.'s own light curves, just outside their gap.
  - **Changes a result?** That bin.
  - **Status:** fixed (`4cef1c5`, the maintainer's decision): the range covers columns 822-846. The label error had also put every
    other copied range 1-2 columns off the record's; they are back on its columns. Being refitted.
  - Record: `refit.py` and `results/mask_refit.txt` in the same folder.
- **WASP-39b SOSS out-of-transit baseline ran into ingress** [M, CONFIRMED by arithmetic from its `orbit.json`
  and saved `baseline_ints`]: the catalogue epoch of WASP-39b falls 21.2 min after this visit's transit, so the
  baseline window [214, -105] ended about 5 min after first contact. It sets the background scale and the 1/f
  median frame.
  - **Changes a result?** About 10 ppm, flat in wavelength [E], inside the retrieval's per-group offset. Every
    other SOSS visit is within 4 min of its catalogue epoch [M].
  - **Status:** fixed in the settings (`t0_start_bjd` from the visit's white-light fit); Stages 1-5 rerun.

- **The static-flag rule masks good MIRI rows** [M, CONFIRMED]: the rule adds the column on each side of a flagged one.
  On MIRI, with 4 to 11 rows a bin, that removes half of the 6.75-7.00 um bin (rows 351-353, only 352 is flagged).
  - **Changes a result?** Yes, one bin of each MIRI spectrum: +274 ppm on HD 209458b, +198 on WASP-107b, +220 on
    HAT-P-12b, -26 on WASP-39b and -30 on WASP-80b. The bin is at the blue edge of the 7.3 um SO2 band.
  - **Status:** fixed in the settings: MIRI masks only the flagged row (`static_flag_neighbours` 0). The five MIRI
    spectra are being rebuilt with it (`todo.md` item 24); those in use, and their retrievals, carry the old mask.
- **The MIRI background leaves sky light under the trace** [M, CONFIRMED by an independent check]: the sky under the trace is
  about 1 % brighter than the mean of the side columns we subtract, so transit depths come out too small.
  - **Changes a result?** Yes: depths low by 40 (5-6 um) to 279 ppm (9-10 um) on WASP-39b, 27 to 164 on HAT-P-12b, 11 to 51
    on WASP-107b, 9 to 39 on WASP-80b; 9 to 26 high on HD 209458b (predictions, provisional until the spectra are rebuilt). Effect on the abundances: `notes.md` "What the corrected
    code and spectra do to the runs".
  - **Status:** the correction is approved and in the code (`30027e1`, `2db1988`); the five spectra are being rebuilt.
- **The quoted NIRCam errors left out the scatter between detector columns** [M]: a depth fitted to one column is off by about
  0.4 % of itself, from the pixels and not the planet, so an R = 100 bin lacks 3 to 27 ppm of independent error.
  - **Changes a result?** Little: alone it moves no abundance by more than 0.15 sigma on HD 189733b and widens them by up to
    24 %; nothing on GJ 3470b.
  - **Status:** fixed: the extra error is added to every NIRCam bin (`30027e1`; the six planets' `_total_err.csv` spectra). The
    runs so far lack it (`notes.md` "NIRCam depth errors of single detector columns").
- **Our first six reductions: two outlier bins**
  - **What:** HAT-P-12b at 4.160-4.180 um (-3.8 sigma against Crouzet et al. 2025) and WASP-166b at
    3.465-3.483 um (+5.8 sigma against Mayo et al. 2025), from `errors_found.md` items 5 and 6 and from bad columns that
    Mayo et al. masked by hand [M].
  - **Changes a result?** Yes. All six reductions made before the repairs are stale and are reduced again. With
    the repairs and the automatic column rule the two bins read 18,684 +- 104 ppm (published 18,811 +- 133) and
    2861 +- 49 ppm (published 2857 +- 56) [M].
  - **At Stage 1-3 revision 4** (the queue's reruns): the HAT-P-12b bin reads 18,640 +- 108 ppm, -1.3 sigma
    after the offset [M, `data/inhouse_reductions/HAT-P-12b/nrs1/Stage5_pub/`, channel 64; `notes.md` "HAT-P-12b
    (G395M, 1281/2) from raw data at Stage 3 revision 4, earlier limb darkening"], and WASP-166b has no bin
    beyond 2 sigma of 128 [M, `data/inhouse_reductions/WASP-166b/compare.json`]. Both visits pass.
  - **After the refit with the MPS-ATLAS limb darkening:** the HAT-P-12b bin reads 18,651 +- 108 ppm (-1.0
    sigma after the +16 ppm offset) and the WASP-166b bin 2854 +- 48 ppm (-0.4 sigma after the +29 ppm
    offset); neither visit has a bin beyond 2 sigma [M, each visit's `compare.json` and `Stage5_pub`, channels
    64 and 33]. Closed.
- **The visit table's predicted mid-transit is not good enough for contacts**
  - **What:** `records/planet_selection/new_mode_visits/visits.csv` propagates the archive ephemeris; for
    WASP-39b F322W2 its mid-transit is 21 min after the T0 of Carter et al. 2024 [M]. The first comparisons of
    the NIRCam pilot took their in-transit phases from it.
  - **Changes a result?** No. The table is used for coverage only; the pilot's comparisons were rerun with the
    paper's orbit, and the old column list is kept as `column_depths_record_oldT0.log`.

## Driver and spec builder: fixed

- **The builder read each host's MUSCLES file from another repository's scratch folder** [M]:
  `uv_assignment.csv` held absolute paths into vulcan-retrieval's git-ignored `scratch/`, so a clean checkout or the
  NAS could not build.
  - **Changes a result?** No: the same files (byte-identical) are in `records/planet_parameters/downloads/muscles/`.
  - **Status:** fixed: the table holds paths relative to the paper folder, and the builder refuses a missing file
    with its download URL.
- **Published SOSS and MIRI spectra stood in where our reductions pass** [M]: `planets.py` named them by hand.
  - **Changes a result?** The fit inputs of seven planets; no pass-bar verdict.
  - **Status:** fixed: every SOSS and MIRI product is our own; the specs are rebuilt (vulcan-retrieval `07591fb`,
    `649e0d2`).

- **The white-light residual screen looked only at the largest step** [M, a review's run; `tests/test_white_fit.py`]:
  once that step was cleared (`screen_cleared`), a second unlisted step above the limit passed unseen (a 17.6
  sigma step beside a cleared 31.8 sigma one). No result changed: on WASP-107b SOSS, the only visit with a cleared
  step, the next largest is 5.6 sigma (order 1) and 5.2 (order 2). Fixed: each cleared step's window is set aside
  and the screen runs on what is left; orbit.json records `largest_unlisted_sigma`.
- **White-light fits launched before every detector's start checks had passed, and a failed rerun left the old
  `orbit.json` (and `compare.png`) in place** [code read by a review]. No result changed (the queue moves both
  aside first). Fixed: all checks first, then the launches; both files are removed at the start of a run.
- **The queue log lost the per-detector numbers of a failed pass bar** [M, code read]: `queue.sh` returned on
  compare's exit 1 before copying its lines, so `queue.log` held only the step failure. No result changed. Fixed:
  the lines are copied first.
- **`manifest.csv` held HD 209458b MIRI's old mid-transit** [M, rerun of `manifest.py`]: after the mid-transit
  moved to our NIRCam fits the manifest was not remade (epoch 2406 on the catalogue zero point, centre 94 s
  early, labelled as the catalogue's). The visit stays a partial transit; no result changed. Fixed: remade; the
  columns are named `t0_bjd` and `phase_at_visit_mid`, and the evidence text names the new time.
- **No guard against an integration with a near-zero error** [M, CONFIRMED by a run]
  - **What:** a whole-frame jump in WASP-107b SOSS integration 443 left near-zero errors after exoTEDRF's Stages
    1-3. Eureka! 1.4 Stage 5 gives such a point an enormous weight, and the driver passed it on unchecked.
  - **Changes a result?** Yes, for this visit only: 13 order-1 and 8 order-2 compared bins were 400-4100 ppm too
    deep and the R100 spectra of the visit were wrong. No other visit on disk has such an integration.
  - **Fixed:** `5105675` removes any integration under 0.5 of its channel's median error, and stops a visit with
    more than 3 (`notes.md` "SOSS pass-bar trace: WASP-107b"). The visit is refitted.

- **A fixed-orbit visit had no white-light fit** [M, CONFIRMED by a run]
  - **What:** Eureka! 1.4 runs the white-light fit only when some parameter of the parameter file is
    'white_free' or 'white_fixed' (`eureka/S5_lightcurve_fitting/s5_fit.py`, the `meta.whitep` loop). The driver's
    white pass marks the orbit 'white_fixed' on a full transit, but a `fixed_orbit` visit holds t0, a/R* and i
    'fixed' and Rp/R* was 'free', so no parameter qualified; with every channel skipped, Eureka! fitted nothing,
    wrote no white-light product and exited 0. Shown on WASP-96b NRS1's Stage 4 light curve with the orbit
    held: no `S5_emcee_*_white` file. `white_fit.py` then stops at "expected one white-light result" (a stop,
    not a wrong result). The existing test wrote the white-light output by hand, so it did not see this.
  - **Changes a result?** No: the only `fixed_orbit` visit, HD 209458b MIRI, reached Stage 5 only after the fix.
  - **Fix:** Rp/R* is 'white_free' in the white pass of a fixed-orbit visit (`white_fit.white_start`,
    `rp_ptype`); it is free in that fit as before, and the channel fits keep 'free'. A test reads the rendered
    parameter file with Eureka!'s own `Parameters` and applies Eureka!'s test. With the fix, the same WASP-96b
    run (1500 steps, 500 burn-in) fits the white light with the orbit held: Rp/R* 0.1209, chain 30.4
    autocorrelation times on Rp/R* (c0 27.5), `check_white` passes. Status: fixed in this commit.
- **Stage 5 chunks could not load `reduce.py` at commit `91a095b`** [M, CONFIRMED by a run]
  - **What:** that commit moved the limb-darkening repairs to `ld_repairs.py` and imported it at the top of
    `reduce.py`. `run_s5` starts each chunk as `python -I reduce.py s5chunk ...`, and `-I` leaves the script's
    folder off `sys.path`, so the import fails (`No module named 'ld_repairs'`). No test started a chunk.
  - **Changes a result?** No: no run used that commit (the runs use frozen copies of earlier commits).
  - **Fix:** `reduce.py` imports `ld_repairs` only in the Stage 4 branch of `run_stage` and in `check_ld_rows`,
    which run with the folder on the path. `test_reduce_loads_as_the_stage5_chunks_run_it` loads `reduce.py` under
    `-I` and fails with the top-level import. Status: fixed in the commit after `91a095b`.

Each was fixed before a final result used it [I, as `notes.md` "Outside reviews" records it, the subsection
named; the commit subjects were checked, and the diffs of `7ed5379`, `bb85740` and vulcan-retrieval `cfd1509`
show the named fixes].

- **Fit inputs:** the spec builder accepted stale or failed reductions (5 planets), could overwrite a published
  reference, and read the wrong spectra files. Fixed in `7aa4ad5`, `4854991`, `bc71006` ("Retrieval spec builder
  and the cold check's guard").
- **The cold check passed NaN likelihoods.** Fixed in vulcan-retrieval `cfd1509` (same subsection).
- **White-light fit:** `t_bmjd` lacked `time_offset`; the walker guard could never fire (2000 x k is a multiple of
  50); masked points read as 0.0. Fixed in `7ed5379`.
- **Driver at the WASP-15b baseline change:** the trace filter's `nearest` edge let an edge pixel vote for
  itself; a raw rerun left old Stage 5 output; the revision check could certify fits of an older Stage 3; the
  empty-bin guard rounded edges differently from Eureka!; a Stage 3 record without `masked_columns` passed. Fixed
  in `bb85740`. Revision 2 had spanned two recipes (`52e4f29`, `bbabd0e`); overtaken by revisions 3 and 4.
- **The white-light BIC scaled the errors twice** [M, CONFIRMED]: `white_bic` multiplied the saved `lcerr` by
  `scatter_mult`, but Eureka! saves `lcerr` as `unc_fit`, already scaled (`fitters.py`, the `savetable_S5`
  call). With NIRCam's scatter_mult of 3.39 the chi-square was about 11 times too small, so the BIC choice of
  the ramp was wrong. No product used it: no `orbit.json` had a baseline choice yet. Fixed in `27667c7`.
- **The ramp fit that loses the BIC could still stop a visit** [M, CONFIRMED on WASP-39b F322W2]: the chain,
  radius and prior-edge checks ran on both white-light fits before the comparison, so a rejected ramp with a
  chain of 10 autocorrelation times stopped the visit. They now run on the kept fit only. Fixed in `27667c7`.
- **The trace-width comment in `white_fit.py` quoted old screen values** (12.1, 3.3, 6.2); now 11.6, 3.5 and
  5.7 from each visit's `orbit.json`. Fixed with this file.
- **A NaN chain statistic passed the floor:** `ratio < MIN_CHAIN_OVER_TAU` is false for NaN. Fixed:
  `reduce.py` `chain_over_tau` refuses a ratio that is not finite [M, code read].
- **`step_sigma` had no check that the point-to-point scatter is above 0**, so a flat series gave NaN or inf.
  Fixed: it refuses such a series, with a test.
- **Spec builder: the chemistry template lacked vulcan3's live-plot keys** (`use_live_plot`,
  `live_plot_frq`), so a built configuration failed vulcan3's key check; and an unknown case name was ignored,
  and a refused case still exited 0. Fixed in `666991d`, with a test against vulcan3's default configuration.
- **Spec builder: the chemistry template lacked vulcan3's `use_atom_conservation` and `atom_reservoirs`** [M,
  CONFIRMED by the existing key test and by the retrieval's `load_spec` on rebuilt specs]: every configuration the
  builder writes was refused. The configurations committed in vulcan-retrieval carry the two keys, added by hand, so
  no run used a wrong value; a rebuild would have dropped them. Changes a result? No. Fixed: the template sets vulcan3's
  default values (in the commit that adds this entry).
- **`manifest.py` stopped on the new modes** [M, CONFIRMED by a run]: its `MODES` held G395H and G395M only, so
  the NIRCam and MIRI targets raised `KeyError`, and `manifest.csv` still marked WASP-39b 1366/2 as waiting.
  Fixed in this commit: every mode with its MAST filter token, a refusal when the filters disagree, a test that
  every mode in `targets.toml` is known, and the manifest rerun (two transits added, 17 rows).
- **Spec builder: the acceptance gate trusted `pass_all`** [M, CONFIRMED by a review's in-memory edit]: with
  `pass_all` true it read no check, so a record whose flag and checks disagree admitted a failed spectrum. It now
  derives the failures from the checks and refuses a record whose flag disagrees, with a test.
- **Spec builder: errors summed with their signs** [M, code read]: the builder averaged the lower and upper errors
  as written, the retrieval reader their absolute values. No product on disk has a negative error, so no spec
  changed. It now takes absolute values, as the reader does.
- **Spec builder: MIRI was found by group name** [M, code read]: `"MIRI" in products` misses a group named with a
  visit suffix (`MIRI_v1`), which would switch the Mie cloud off and drop MIRI from the fit window. It now uses
  the group's mode.
- **`manifest.py` judged a transit against the span of all modes in one observation** [M, CONFIRMED with an
  in-memory case]: an observation holding two modes could put a transit in the gap between them. The window is
  now taken from the rows of the visit's mode only, with a test. The manifest is unchanged.
- **The white-light BIC took an error of 0** [M, CONFIRMED in memory]: a zero `lcerr` gave a NaN BIC, and the NaN
  comparison kept the linear baseline silently. It now refuses such a table, with a test.
- **`methods.md` said the MIRI 5-12 um spectrum is shown**, while the driver bins only 5-10 um. The maintainer
  chose 5-10 um; `methods.md` and `extensive_methods.md` now say Stage 3 extracts the full range and only 5-10 um
  is fitted and reported.
- **Queue markers and the compare log** (`2c0f53d`): where Stage 3 is kept, `.staged` is now written before
  `.downloaded`, so no lane can start Stage 1 without raw files; `.staged` is refused when the raw folder
  survives its delete; the queue log shows only the current compare run (the log is appended to, and the
  old grep also missed `nrcalong` and `mirimage`). The verdict was always the exit code of `compare.py`.
- **`build_register.py` looked in the wrong template path** [M, code read]: it took the template folder from the mode
  name, so only the NIRSpec modes and SOSS Stages 4-5 matched, and the other modes' rows read "no template for
  this mode yet". It does not change a reduction. Fixed in `5748cca`: the modes and their `template_set` come from
  `targets.toml`, SOSS Stages 1-3 come from `run_DMS.yaml`, and `choice_register.csv` now has rows for G395H,
  G395M, F322W2, F444W, MIRI_LRS and SOSS. PRISM, which the driver does not handle, has no generated rows.

- **Only WASP-39b's MIRI pass-bar reference was pinned to the detector-row map** [M, file read]: the HD 209458b,
  HAT-P-12b, WASP-80b and WASP-107b MIRI references kept their published wavelengths, so their pass bars would
  have compared shifted rows. No product used them: none of the four visits had reached Stage 4. The
  `*_pinned.csv` references are made on the specwcs_0006 map
  (`records/reduction_checks/baseline_miri/specwcs_0006_map.fits`, `pin_<planet>.log`), and `targets.toml` now names
  them as each visit's `pub_file`. HAT-P-12b's pin rests on an assumption: its MIRI reduction (Bouwman, in prep.)
  states no map, and 0006 is inferred from the group's other contexts; its table is cut to 4.95-12.0 um. Fixed in
  c905526, the `targets.toml` change that names the four files.

- **A tilt step after removed leading integrations got the wrong time** [M, CONFIRMED with a synthetic run]:
  Eureka!'s step model counts time from the first integration kept, and the driver counted from integration 0
  (a spot window at the start), or refused a start trim. `render_s5` now counts from the first integration kept
  after every removal and refuses an event before it; the test runs Eureka!'s own clip and step model. Fixed in
  d098b5b.

- **A detector marked `not_compared` still ran its published grid, and the spec builder accepted its file**
  [M, CONFIRMED by an outside review: Eureka!'s `wave_input` reader fails on TOI-1130b order 2's one-bin
  grid]: the queued target would have stopped at Stage 4. Such a detector now skips the published-grid Stage 4-5,
  `compare.json` names its science file under `not_compared`, and the builder refuses that file. No product used
  either: the visit had not run. Fixed in c503669.

- **The ramp choice read a BIC at the posterior medians, not at the best fit** (`white_fit.py`, `white_bic`)
  [M, code read: Eureka! 1.4 `fitters.py` sets the saved model to the marginal medians before `save_fit`]. On
  NGTS-2b the median-based value was up to 51 above the maximum-likelihood value for a ramp fit and 6.4 for a
  linear fit, and on NRS2 it flipped the choice: 7.7 for the ramp at the medians, 17.7 at the maximum likelihood,
  against the margin of 10 [M, `records/reduction_checks/ramp_rule/bic_ml.log`]. The accepted G395 visits
  predate the ramp choice, so no accepted spectrum used it. Fixed in this commit: the BIC choice is gone, and the
  ramp is listed per visit from its paper (`targets.toml` `ramp`, `ramp_source`).
- **The ramp rate's prior reached 500 per day** (`reduce.py`, `RAMP_RATE_MAX`), with no source; the public
  files bound it at 50 to 500, 100 the most common (5 of 11,
  `records/planet_selection/ramp_by_paper/ramp_by_paper.csv`).
  On NGTS-2b NRS2 the best fit sat on the 500 edge, a time scale under 3 min [M,
  `records/reduction_checks/ramp_rule/bic_ml.log`]. Fixed in this commit: 5-100 per day, the prior of Powell et
  al. 2024's WASP-39b MIRI file, and `white_fit.py` refuses a white-light r1 at either bound.
- **SOSS converter required both orders; SOSS background model fixed at 256 rows** [M, CONFIRMED by a code read]: a
  SUBSTRIP96 visit (WASP-166b 2062/4) could not run: exoTEDRF writes its order 2 as zeros, which the converter
  refused, and the 256-row background model does not fit 96 rows. Changes no result (the visit was not queued).
  Fixed: `cf32f25`.
- **A mask could drop a published bin from the pass bar unnoticed** [M, CONFIRMED by a code read]: found in review
  before any masked run; compare.py now refuses it unless `pass_bar_excluded_um` lists it with a source. Changes no
  result. Fixed: `cf32f25`.
- **The download check's checksum fallback could never pass** [M, CONFIRMED by a run and a code read]:
  `query_mast.py` `checksums_verify` (added in `1df68d8`) kept a file whose size differs from the MAST product
  list only when its FITS CHECKSUM and DATASUM keywords verify, but JWST uncal files carry none (0 of 14 files from
  7 visits, NIRSpec, NIRCam and SOSS), so it always refused. Its test wrote a checksummed file that no MAST
  product resembles. It refused WASP-80b F322W2 seg006 and seg007 on every attempt: each is one FITS block longer
  than listed, from a four-digit `integration_end` in the ASDF extension (8641 bytes against 8640 in seg005), and
  seg006 opens and reads cleanly (`notes.md` "MAST product sizes of reprocessed files") [M,
  `records/reduction_checks/mast_size_mismatch/`].
  Changes no result (the visit stopped before any reduction). Fixed: `c02a19f`, `fits_complete`: a file whose
  size differs from the listed one by at most one FITS block is kept only when its last HDU is the ASDF extension
  and ends at the end of the file.

- **The queue refused HD 209458b MIRI, a partial transit** [M, CONFIRMED by a run of its predicate]:
  `in_manifest` in `queue.sh` accepted only the event `transit`, while `manifest.py` writes `partial transit,
  orbit fixed` for this visit. Fixed: both events are accepted with `reduce = yes`.
- **Unchecked settings and guards** [M, code read by reviews]: a spot window out of order or without a source
  was accepted; the limb-darkening repair did not check the ExoTiC-LD release it was read from (3.2.1);
  `compare.py` summed signed published errors (no reference has one); a repeated SOSS integration number was
  merged silently. Fixed: each is refused, with tests for the first three.
- **Nothing tested that Stage 3 applies the repairs by mode and records its recipe** [M, a review's mutations
  passed the suite]. Fixed: a test runs `run_stage` for G395H, NIRCam and MIRI and checks the repair calls, the
  revision and the masked columns; another checks that every target lists its mode's detectors.
- **HD 209458b MIRI held a mid-transit time about 100 s early** (fixed in the settings, `bd02473`;
  refitted, passes, `d95db28`). A partial transit holds its orbit from
  `records/planet_parameters/reduction_params.csv`, whose HD 209458b ephemeris (archive composite, T0 2451659.93742,
  P 3.52474859 d) is stale at JWST epochs: our two full NIRCam transits of the planet (1274/2 and 1274/3, mid-transit
  fitted) sit +94.3 and +93.8 s after it [M, `data/inhouse_reductions/HD209458b_F3*/orbit.json`], and the MIRI
  white light prefers +110 s [M, `records/reduction_checks/miri_pass_bar_traces/hd209458b/`]. Effect: every MIRI
  depth +326 ppm, bins 7 ppm rms, white-light scatter 337 against 403 ppm. The pass bar's offset hides it; the
  absolute MIRI level does not. HD 209458b MIRI is the only visit with `fixed_orbit`. Fix: it now holds the
  weighted mean of our two NIRCam mid-transits (+94.1 +- 1.5 s), decided by the maintainer.
- **The HD 189733b F444W row of `accepted_comparisons.csv` named a commit that never held its `compare.json`**
  (`9f4b0e6`, a docs commit) [M, CONFIRMED by `git log`]: the spec builder's check of the row failed, and its
  message said the comparison was rerun. Fixed (`fa930c4`): the row names `dc15d76`, the commit of the visit's
  refit, whose `compare.json` is the one on disk [M, `git diff dc15d76 HEAD` on the file is empty].

## Driver and spec builder: open

- **Guard gaps in the driver, none with an effect on disk** [code reads by two reviews; each checked against the
  products on disk, where nothing slipped through]:
  - The CRDS context (`jwst_1535.pmap`) is pinned only in `queue.sh`: a hand run of Stages 1-3 would use the
    server's live context, and the Stage 3 record stores no context or jwst/exoTEDRF version. Every Stage 3 log
    on disk names context 1535 (Eureka!) or 1293 (exoTEDRF, its own pin).
  - The revision stamp covers Stage 3 only: a settings or template change between Stage 1 and Stage 3 would be
    stamped current. The rendered Stage 1-3 files of every target match today's settings.
  - `queue.sh` `kept_stage3` reads any Python failure as "stale" and fetches the visit again; the download loop
    waits silently when home is full, and failed targets keep their raw files; three lanes check the disk floor
    only when they start.
  - A setting no template of the mode uses (`gain_from_stage1` on NIRSpec, `spec_hw` on G395 or MIRI) is
    silently ignored.
  - A raw segment under the 100 MB floor of `query_mast.py` would be dropped with no count check (the smallest
    on disk is 343 MB).
  Open, not planned.
- **WASP-107b MIRI reference edges were approximate** [M, read of the pin log]: the pinned Dyrek et al. reference
  (`data/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv`) took the table's rounded
  centres +- 0.075 um, leaving 0.01 um gaps no real grid has (5.585 to 5.595 um). Changes a result: the pass-bar
  statistics only, not our spectrum. Fixed: `records/reduction_checks/new_mode_references/make_references.py`
  builds it on the one uniform grid the centres allow (step 0.150250 um, 0.150244-0.150256 allowed), re-pinned
  (`records/reduction_checks/baseline_miri/pin_WASP-107b.log`); in the fit band the last two bins change by one
  detector row each.

- **Stage 5 does not repeat with the same seed:** the cause is not known. An earlier diagnosis (the seed sets only
  the walkers' start, not emcee's moves) is wrong: emcee 3 draws its moves from numpy's global state, which the
  seed sets [M, code read by a review]. One Stage 5 channel of WASP-96b NRS1 fitted twice from the same Stage 4
  files with the same seed gives bit-identical samples [M, a review's run], so the difference enters upstream (the
  white-light fit, Stage 4, or the multiprocessing of Stages 1-3). A repeat of WASP-15b differs by up to 4.2 ppm
  (NRS1) and 5.6 ppm (NRS2), 0.08 of a bin error [M, `notes.md` "WASP-15b through the driver again, at Stage 1-3
  revision 4"]. Open, not planned.
- **A failed detector lookup reaches the raw-file delete; a `.done` marker skips the revision check.**
  Open, not planned. (The edge-join test that passed with the join removed is fixed.)
- **The phase guard adds 2400000.5 to an MJD in UTC and compares it with a BJD in TDB**
  (`code/reduction_pipeline/manifest.py`, `BJD_MINUS_MJD` in `main`) [M, code read]: the scales differ by up to
  about 10 min [E: the barycentric light time, up to 8.3 min, plus 69 s]. It matters only for a transit centre
  within minutes of a visit edge. Left as it is: the closest transit centre inside a visit, of the 34 in the
  manifest, is 1.37 h from an edge (WASP-96b G395H; the next is 2.06 h, HD 189733b F322W2). HD 209458b MIRI's centre
  is outside its visit (a partial transit, orbit fixed) [M, `data/inhouse_reductions/manifest.csv`].
- **An empty `pub_file` is not supported** [M]: `write_bins` and `compare.py` assume a reference, so a visit with
  no published spectrum fails late. A detector can now be marked `not_compared` (`c503669`);
  an empty path itself is still not refused.
- **A tilt event in the first 15 integrations gives an empty slice** in `white_start`. Fixed
  (`5a66731`): an event within the screen window of either end is refused.
- **White-light fits are left running after the other detector fails or times out** [PLAUSIBLE]. Fix: render
  both before starting either, and stop both in a `finally`.
- **A resumed target keeps old Stage 1 and Stage 2 folders** beside the new ones [PLAUSIBLE].
- **NIRCam and MIRI keep Eureka!'s off-by-one gain-map cut** (`errors_found.md`, the gain item): the gain repair
  is on for NIRSpec only. On MIRI WASP-39b the one-row, one-column offset changes the gain by 0.087 % (mean) and
  0.84 % (largest) inside the extraction window [M, a review's read of `jwst_miri_gain_0042`]; a gain constant in
  time mostly cancels in a transit depth [I].
- **An empty bin reports that its mask covers every column**, which misleads. Message only.
- **`query_mast.py` selects files by detector and size, not by exposure** [M, code read; PLAUSIBLE in effect]:
  a short exposure of another filter in the same observation, above 100 MB, would join the science files. The
  SOSS downloads so far held only their science exposure (WASP-96b 2734/2: three segments of exposure 04101).
  Fix: select by the visit plan's file set, or check the count against its `uncal_n`.
- **A mistyped `query_mast.py` action runs as `list` and exits 0** [M, code read]. The queue passes `download`,
  so nothing is affected. Fix: refuse any other action.
- **WASP-96b G395H (76 integrations a file) runs jwst's two-point jump method** below the default
  `minimum_sigclip_groups` of 100, and no record measures it there; the NIRCam F322W2 case is measured
  (`notes.md`). Fix: measure it, or set `minimum_sigclip_groups` with a source.
- **Test gaps** [M]: `query_mast.py` has a test of its file check only (`c02a19f`), and two
  limb-darkening tests skip silently where `data/reduction_reference_files/` is absent.
- **Spec builder: the pass-bar-reference guard in `build()` cannot fire**; `EDGE_TOL` (1e-6 um) is tighter than
  the 5-decimal widths of some published tables; the fit window is chosen by bin centre, while the model band
  needs the whole bin [M].
- **NIRCam Stage 2-4 templates differ from the pilot that passed** [M, by diff]: the pilot ran the ERS files; the
  templates take Stages 1-3 from the WASP-80b files and Stages 4-5 from NIRSpec. Each setting now has its source
  in `extensive_methods.md` "Reduction settings and their sources" (the NIRCam table); those that follow an
  established default are accepted. The WASP-39b F322W2 known-answer visit passed all four checks with these
  files [M, `data/inhouse_reductions/WASP-39b_F322W2/compare.json`]. Still open: `bg_thresh` [5,5] and
  `window_len` 13 against the pilot's [7,7] and 7, and the dropped trace terms, are unmeasured; F444W passed on
  WASP-107b. Not planned.
- **The MIRI known-answer comparison bins on our wavelength map, not the record's** [M, code read and
  `baseline_miri/pilot_w39/logs/wavelength_shift.log`: 8 of 28 bins share their rows]: `write_bins` takes the
  published bin edges but our Stage 3 wavelengths, so the pass bar compared different detector rows. Fixed:
  every MIRI reference is re-placed on the current map (`*_pinned.csv`; `5decc9f` for WASP-39b, `c905526` for the rest).
- **NIRCam's jump-step method depends on file length and is not logged**: F322W2 files of about 92 integrations
  run the two-point method (measured, 2.5 ppm rms), and so do WASP-107b F444W's (89-90); the other F444W files run
  clipping, unmeasured.
- **`query_mast.py` verifies the files it downloads, but Stage 1 reads every `*_<det>_uncal.fits` in the folder**
  [M, code read]: a leftover file of another visit would enter Stage 1. Fix: record the verified names and
  require Stage 1's set to match.
- **A lane that stops on low quota leaves its target claimed until the queue restarts** (`queue.sh`) [M, code read].
- **SOSS Stage 1 keeps a raw data-quality array where exoTEDRF's own run makes it binary** (`soss_stage123.py`,
  `write_pixelflags` on a copy, Stage 1 run with `save_results=False`) [PLAUSIBLE, low]: Stage 2's hot-pixel map
  then misses pixels carrying only another flag, and the reset-artefact rows (about y 242-246, far from the
  order-1 trace). The replica matches the record's Stage 3 flux to a median of 1.1e-7.
- **The static-flag mask finds the trace over every row**, not only the extraction window (`reduce.py`), so a
  brighter row outside the window can move it [CONFIRMED in memory by a review].
- **The half-coverage bin check counts wavelength extremes, not usable columns**, so a bin with one usable column
  can pass [CONFIRMED in memory by a review].
- **Two parallel lanes can read a half-written ExoTiC-LD throughput file on a cold cache** [PLAUSIBLE]; every file
  the queued targets need is on disk now.
- **Spec builder, smaller**: with three overlapping modes the pair winners are scored after earlier cuts; two
  visits of one detector would share a file name or offset; a bin above the retrieval's resolving-power limit can
  decide an overlap cut and then be dropped; HD 209458b MIRI and HAT-P-12b SOSS widths are rebuilt from centres
  although the releases give them (up to 32 % wider for HAT-P-12b SOSS); the BOWIE-ALIGN converter would read a
  sixth column as the upper error; the 1-bar radius is integrated on a profile with local gravity, the written
  profile with fixed gravity (22 km on HAT-P-26b); the C/O prior ends are 0.06 % high [all from one review's reads
  and in-memory checks; not yet re-checked here].

## Retrieval

- **The spectrum code lost opacity where gases overlap** [M, CONFIRMED by an independent check]: vulcan-forward mixes the gases'
  k-distributions pair by pair. After each pair it read the sorted mixture at the quadrature points instead of averaging it
  over their bins, which drops the narrow, strong part of a weaker gas. Transit depths came out too small.
  - **Size:** 3 to 8 ppm on average over a planet's bins, up to 28 ppm in one bin on WASP-96b, 32 on HAT-P-26b, 48 on
    WASP-107b and 77 on WASP-39b (older run) [M].
  - **Changes a result?** Yes, every retrieval so far: `notes.md` "What the corrected code and spectra do to the runs".
  - **Status:** fixed in vulcan-forward 0.42.0 (3d4eae8): each gas's band-mean transmission is taken along the chord and the
    gases multiplied, exact for random overlap. The released spectra equal the ones behind the shifts to 1e-11 ppm. The survey runs
    on the cluster keep the old code: a finished one is corrected or fitted again (`notes.md`, the same section).
- **The solver lost elements in layers with a fixed species** [M, CONFIRMED]: VULCAN 3 skipped its element repair in a layer
  where a species is pinned or condenses. A K2-18b case lost about 60 % of its sulfur.
  - **Changes a result?** No survey retrieval. All 15 run configurations have no condensation, fixed species, boundary flux or
    escape. In the saved columns of all 15 planets (1100 to 2900 each) C, N, O and S over H equal the composition asked for:
    median 1.0000, and 99 % of the columns within 1.1 % (sulfur, HAT-P-12b and WASP-107b) or better [M,
    `records/retrieval_method_checks/reweighting/results/element_check.txt`].
  - **Status:** the fix is being tested (VULCAN 3).
- **Our retrieval: the cold spot-check used too few rows**
  - **What:** the end-of-run check solved 200 posterior rows from a cold start. On WASP-39b one row with two
    valid chemistry states moved the S/O bound by 0.5 sigma and failed the run; without it the shift was 0.00.
    The check's own noise was 0.22 sigma against its 0.1 limit [M, vulcan-retrieval notes "Survey: wasp39b_all"].
  - **Changes a result?** No reported number. The check now solves a full batch, about 1484 rows.
  - **Not closed:** a simulation on the WASP-39b posterior with no real bias gives a worst shift of 0.13 sigma
    (median) and a pass chance of 0.22 at the 0.1 limit [E,
    `records/retrieval_method_checks/pre_final_review/spot_sim_dups.out`]. It rests on one row in 152 that fits
    much better cold. So a final run of a hard planet may stop on the check's own noise. The judged statistic is
    now the mean shift with a 0.125 sigma limit (vulcan-retrieval `constants.py`), which fails 1.0 % of bias-free
    trials on this posterior [M, `pre_final_review/mean_shift_sim.out`].
  - **Full-batch check of the saved WASP-39b posterior, two seeds:** the shift from the log-likelihood change
    passes (worst 0.077 and 0.091 sigma, lnKzz, against 0.1), but 316 and 285 of 1484 rows are lost (21.3 % and
    19.2 %, against the 15 % limit). The lost rows alone would shift lnKzz by 0.120 and 0.100 sigma [M,
    `records/retrieval_method_checks/starts/cold_check/decompose.log`]. Since: a
    row counts as lost only after a second cold solve at a higher step cap, which has run in three finished runs that
    passed (vulcan-retrieval notes "Runs"). Open: WASP-39b with it (`todo.md` item 13).

## Records

- **Six causes were recorded as shown before an independent check** [M, CONFIRMED]: a review from the raw files
  (`notes.md` "Causes recorded for six visits, checked from the raw evidence") found `errors_found.md` item 34
  wrong in saying the clip's change is the same in every bin (it scatters by 103 and 128 ppm), and the verdicts on
  HD 189733b F444W, HAT-P-12b MIRI, WASP-39b SOSS, HD 209458b F444W and the WASP-107b F444W prior width stronger than
  the tests allow. No spectrum or fit changes. Fixed: the entries are reworded; the open parts are being tested.
- **`compare_now.py` pools both detectors in its line "fig eureka - fig exo"** [M, CONFIRMED]
  (`records/reduction_checks/WASP-96b_checks/offsets_trace/scripts/`): it prints one value for NRS1 and NRS2.
  `published_reductions.py` separates them (+8.1 and +3.9 ppm), and those are the numbers in use. Open: not planned.
- **`s2_exotedrf230.py` subtracts 2,400,000.5 from times already in MJD** [CONFIRMED by the review]
  (`records/reduction_checks/WASP-96b_checks/exotedrf_clip/`): the saved time axis is wrong; the fits use the
  record's own times, so no number changes. Open: not planned.

- **The F444W slope trace removed Fu et al.'s spot correction at the wrong dimming** [M, CONFIRMED]:
  `records/reduction_checks/HD189733b_checks/f444w_slope/s5_fu.py` used 1 % dimming, the F322W2 value; Fu et al.
  2024 assign 2.7 % to F444W, the first visit (Methods). Found by the F322W2 trace.
  - **Changes a result?** No: the acceptance of HD 189733b F444W rests on ours minus Fu's corrected spectrum
    (measured, -9.5 +- 11.4 ppm/um). Only the two uncorrected [E] numbers move: Fu minus Zhang -54 to about -63,
    ours minus Fu +6.3 to about +15.7 ppm/um.
  - **Status:** notes.md corrected; the script is left as the record of what was run.

- **Two record scripts no longer run against the driver after the per-visit ramp rule** [M, read]:
  `records/reduction_checks/HD189733b_checks/white_chain.py` imports `white_fit.white_bic`, which is removed, and
  `records/reduction_checks/baseline_miri/driver_trace/reffit_driver.py` now writes r1 bounds of 5-100, not the
  1-500 its log was made with; `records/reduction_checks/HD189733b_checks/trial_fit.py` imports the removed
  `white_fit.FITS`. They run against the driver before this change (`git show cf255f7^:code/reduction_pipeline/`).
  No result changes: their logs record the rule they ran under. Left as written.
- **The spot-window scripts used two versions of the rule, and a threshold the spot inflates** [M, outside
  review]: WASP-107b seeded at 2x with a free orbit, WASP-80b at 1.5x with a fixed orbit, both with the
  in-transit scatter, and the WASP-80b overlap code could report a run seen in one curve only. Fixed: one rule
  for both scripts, out-of-transit scatter; WASP-107b's window ends 2.2 min earlier (800-836, not 800-843).
  - **`notes.md` "Outside reviews: field audits" "NIRISS SOSS and MIRI LRS audit"** says the public timing
    controls on WASP-39b and HAT-P-12b MIRI skip dark and flat. Their files run both: `skip_dark_current False`
    and `skip_flat_field False` (in `records/reduction_recipe_notes/public_control_files/TTV_JWST_paper/LC/data/`:
    `wasp-39b/2783o1-MIRI/S1_wasp-39b.ecf:21`, `S2_wasp-39b.ecf:25`; the same in `hat-p-12b/1281o1-MIRI/`) [M].
    Corrected in `notes.md`.
  - **The outside review's 87-217 ppm for WASP-80b limb darkening** is filed under the Stagger node being 357 K too
    hot (`notes.md` "Outside reviews: draft recipes of the other modes", NIRCam grism). Every grid gives the same
    size against the baseline's tables, so the number measures the record's shifted tables, not the Stagger gap [M,
    `records/reduction_checks/ld_grids/reviewer_tilt.log`]. Corrected in `notes.md`.
  - **`extensive_methods.md` "Light curves" said pipeline errors are photon noise only;** Eureka! 1.4 adds
    `VAR_RNOISE` to the optimal-extraction variance. Corrected (`extensive_methods.md`, the `VAR_RNOISE` sentence).
  - **`extensive_methods.md` claimed at most 10 ppm of error from the model bottom above 300 K;** a review found
    398-628 ppm at the coldest corner of the prior [I, the review's numbers]. Corrected in `24eec2b`, which limits
    the claim (`notes.md` "Referee pass through the methods and the open decisions").
- **`records/reduction_checks/baseline_w166/orbit_step.py` no longer runs** [M, code read]: it reads `a_rs`, `inc`
  and `t0_bmjd` at the top of `orbit.json`, which now holds them per detector. Its log, with the +18.5 ppm that
  `notes.md` "WASP-166b replicas" quotes, was made from an older survey orbit (a/R* 11.366, inc 88.105).
- **`records/reduction_checks/WASP-96b_checks/mast_default/ratio_series.py` scaled its transit term by the depth
  twice** [M, code read, found by an outside review]: the regressor already has unit amplitude, and the printed
  coefficient was multiplied by the depth again, so its logs read -0 and -2 ppm for the transit-shaped part of each
  ratio. Fixed and rerun: ours over the paper's exoTEDRF light curves -128.4 (NRS1) and -124.4 ppm (NRS2), the
  archive's default over theirs -106.0 and -114.0, ours over the archive's -21.0 and -13.3 (a negative term is a
  deeper transit in the numerator). No result changes: `notes.md` quotes the white depths and `white_ratio.log`,
  which were right.
- **Record scripts that read live products** (`baseline_w166/offset_ladder.py`, `baseline_w15/driver_offset.py`,
  `eccentricity/ecc_bias.py`, and `screens/` through `white_fit.py`): run again, they read today's products, not
  those their logs used. The earlier-limb-darkening entries in `notes.md` now name commit `fb124ad`, where their
  inputs are.
- **`notes.md` "Bad pixels in the extraction" says only the hot-pixel column moves by more than one error once the
  gain cut is right**, but `outlier_bins/repair_grid.log` compares against the shipped variant, where columns 184,
  328, 584 and 329 also move by 1.5 to 1.7 errors. The comparison with the gain cut alone is in no log [M]. Open.
- **`outlier_bins/w166_pixels.py` takes the WASP-166b row offset from the HAT-P-12b header** [M, code read]; the
  gain-map pixels it finds sit where expected, so the offset is right for this file.
- **Numbers in `notes.md` and `errors_found.md` that their logs contradict**, corrected: the steps at file
  boundaries (4 to 31 ppm, not 6 to 27; not larger than the steps elsewhere in two rows), the share of pixels
  flagged when clipping at 10 (0.0036 to 0.0042), and the published side's red excess (within about 8 ppm of
  the estimator's shift, not exactly it).
- **`paper_differences/hd189733b/fit_coded.py` freed limb darkening that SPARTA's code fixes** [M, code read, found by an
  outside review]: it varied both coefficients where the code at that commit keeps both fixed, so its depth errors came out 2.3-2.6 times
  the published ones and a wrong exclusion was drawn. The end-to-end scores also took the best-fitting ramp timescale up to 0.2 d where SPARTA
  samples it up to 0.1 d, which left +20 ppm/um unexplained on HD 189733b F322W2. Replaced by `ramp_sampling/marg_tau.py`; no
  production number changes.
- **Four readings of our own trace logs were wrong or too strong** [M, found by outside reviews; each checked here]. No
  production number changes. Fixed: `notes.md` is corrected.
  - HD 209458b F444W: the scatter ratio 0.994 against Maguire et al. scaled by the square root of the bandwidth; on
    identical edges ours is 1.13-1.14 times theirs. The rerun with every stated Xue et al. choice did not apply the cut at
    1.6 times photon noise (17 of 25 channels exceed it).
  - GJ 3470b F322W2: the reduced chi-square 0.165 was called a scatter ratio (0.41), and the hxrg test is not the
    operation the paper describes.
  - HAT-P-1b NRS2: "4.4 times their errors" with free limb darkening came from a local covariance at solutions on the
    bounds; sampled, it is 1.34.
  - WASP-39b MIRI: the brighter-fatter test measured ramp curvature, not the response to a transit, and the chance
    probability of the step held against a straight line only.
