# Bugs found in our own work

**A bug that is found and fixed is removed: its entry goes once the fix is committed and tested. What still matters (a setting, a workaround,
an effect on a quoted result) moves to `notes.md` or the methods first; git history keeps the rest.**

- Defects of our own reductions, code, checks and records that are still open, or whose fix has not reached the products. Errors in
  published and public work are in `errors_found.md`.
- Each entry: what it is, whether it changes a result, and what is left. An entry that waits on a run or a decision names its `todo.md`
  item; "not planned" means no work on it is scheduled.
- Tags: [M] measured or read in the code, [E] estimated, [I] inferred. CONFIRMED means shown by a run or an
  unambiguous code read; PLAUSIBLE means read in the code and not yet shown.

## Reductions

The code is fixed for each of these; the spectra and retrievals in use still carry them (`todo.md` items 24 and 25).

- **SOSS wavelength labels carry exoTEDRF 2.0.0's sign error** (`errors_found.md` 15) [M]: our WASP-39b labels are 1.82 nm
  too blue. Correlation with the stellar model is 0.287 as shipped, 0.553 with no correction and 0.741 with the sign
  reversed. To add on the others: WASP-96b +0.54, WASP-107b -1.02, TOI-1130b +0.62, HAT-P-12b -0.38, WASP-166b -0.86 nm; order 2 needs
  about three quarters of each, its own shift being half of order 1's. A scan against each host's model agrees within 0.23 nm.
  - **Changes a result?** Yes: every SOSS bin's wavelength, and on WASP-39b the 1.989-2.009 um bin by +232 ppm.
  - **Status:** fixed in the code (`4cef1c5`, order 2 `df8f1d2`); the six visits are being refitted. Spectra of `stage3_revision` 1 carry it.
  - Record: `records/reduction_checks/paper_differences/wasp39b_soss/wavelength_sign/`.
- **WASP-39b SOSS order 1 mask stops short of the contaminated columns** [M]: the mask copies Carter et al.'s gap and
  covers columns 821-839, but columns 840-846 read low as well. Masking them moves the 1.989-2.009 um bin from
  20649 +- 110 to 21145 +- 162 ppm. The label error above shifts the mask by 1-2 columns and is not the main cause: the same
  columns read 891 +- 142 ppm low in Carter et al.'s own light curves, just outside their gap.
  - **Changes a result?** That bin.
  - **Status:** fixed (`4cef1c5`, the maintainer's decision): the range covers columns 822-846. The label error had also put every
    other copied range 1-2 columns off the record's; they are back on its columns. Being refitted.
  - Record: `refit.py` and `results/mask_refit.txt` in the same folder.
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
  - **Status:** the spectra are fixed: the extra error is in every NIRCam bin (`30027e1`, `_total_err.csv`). The runs so far lack it
    (`notes.md` "NIRCam depth errors of single detector columns").

## Driver and spec builder

None of these is known to change a result.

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
- **Stage 5 does not repeat with the same seed:** the cause is not known. An earlier diagnosis (the seed sets only
  the walkers' start, not emcee's moves) is wrong: emcee 3 draws its moves from numpy's global state, which the
  seed sets [M, code read by a review]. One Stage 5 channel of WASP-96b NRS1 fitted twice from the same Stage 4
  files with the same seed gives bit-identical samples [M, a review's run], so the difference enters upstream (the
  white-light fit, Stage 4, or the multiprocessing of Stages 1-3). A repeat of WASP-15b differs by up to 4.2 ppm
  (NRS1) and 5.6 ppm (NRS2), 0.08 of a bin error [M, `notes.md` "WASP-15b through the driver again, at Stage 1-3
  revision 4"]. Open, not planned.
- **A failed detector lookup reaches the raw-file delete; a `.done` marker skips the revision check.**
  Open, not planned.
- **The phase guard adds 2400000.5 to an MJD in UTC and compares it with a BJD in TDB**
  (`code/reduction_pipeline/manifest.py`, `BJD_MINUS_MJD` in `main`) [M, code read]: the scales differ by up to
  about 10 min [E: the barycentric light time, up to 8.3 min, plus 69 s]. It matters only for a transit centre
  within minutes of a visit edge. Left as it is: the closest transit centre inside a visit, of the 34 in the
  manifest, is 1.37 h from an edge (WASP-96b G395H; the next is 2.06 h, HD 189733b F322W2). HD 209458b MIRI's centre
  is outside its visit (a partial transit, orbit fixed) [M, `data/inhouse_reductions/manifest.csv`].
- **An empty `pub_file` is not supported** [M]: `write_bins` and `compare.py` assume a reference, so a visit with
  no published spectrum fails late. A detector can now be marked `not_compared` (`c503669`);
  an empty path itself is still not refused.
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
- **The cold spot-check may stop a hard planet's run on lost rows**
  - **What:** it re-solves a batch of posterior rows from a cold start. On the saved WASP-39b posterior 19 to 21 % of the rows were
    lost, against the 15 % limit [M, `records/retrieval_method_checks/starts/cold_check/decompose.log`]. A row now counts as lost only
    after a second solve at a higher step cap; that has passed in three finished runs, and WASP-39b has not been through it.
  - **Changes a result?** No reported number.
  - **Status:** open until WASP-39b finishes (`todo.md` item 13).

## Records

- **`compare_now.py` pools both detectors in its line "fig eureka - fig exo"** [M, CONFIRMED]
  (`records/reduction_checks/WASP-96b_checks/offsets_trace/scripts/`): it prints one value for NRS1 and NRS2.
  `published_reductions.py` separates them (+8.1 and +3.9 ppm), and those are the numbers in use. Open: not planned.
- **`s2_exotedrf230.py` subtracts 2,400,000.5 from times already in MJD** [CONFIRMED by the review]
  (`records/reduction_checks/WASP-96b_checks/exotedrf_clip/`): the saved time axis is wrong; the fits use the
  record's own times, so no number changes. Open: not planned.
- **Two record scripts no longer run against the driver after the per-visit ramp rule** [M, read]:
  `records/reduction_checks/HD189733b_checks/white_chain.py` imports `white_fit.white_bic`, which is removed, and
  `records/reduction_checks/baseline_miri/driver_trace/reffit_driver.py` now writes r1 bounds of 5-100, not the
  1-500 its log was made with; `records/reduction_checks/HD189733b_checks/trial_fit.py` imports the removed
  `white_fit.FITS`. They run against the driver before this change (`git show cf255f7^:code/reduction_pipeline/`).
  No result changes: their logs record the rule they ran under. Left as written.
- **`records/reduction_checks/baseline_w166/orbit_step.py` no longer runs** [M, code read]: it reads `a_rs`, `inc`
  and `t0_bmjd` at the top of `orbit.json`, which now holds them per detector. Its log, with the +18.5 ppm that
  `notes.md` "WASP-166b replicas" quotes, was made from an older survey orbit (a/R* 11.366, inc 88.105).
- **Record scripts that read live products** (`baseline_w166/offset_ladder.py`, `baseline_w15/driver_offset.py`,
  `eccentricity/ecc_bias.py`, and `screens/` through `white_fit.py`): run again, they read today's products, not
  those their logs used. The earlier-limb-darkening entries in `notes.md` now name commit `fb124ad`, where their
  inputs are.
- **`notes.md` "Bad pixels in the extraction" says only the hot-pixel column moves by more than one error once the
  gain cut is right**, but `outlier_bins/repair_grid.log` compares against the shipped variant, where columns 184,
  328, 584 and 329 also move by 1.5 to 1.7 errors. The comparison with the gain cut alone is in no log [M]. Open.
- **`outlier_bins/w166_pixels.py` takes the WASP-166b row offset from the HAT-P-12b header** [M, code read]; the
  gain-map pixels it finds sit where expected, so the offset is right for this file.
