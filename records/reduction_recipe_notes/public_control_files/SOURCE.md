# Public Eureka! control files

Copied unchanged, control files only (`.ecf`, `.epf`), with each repository's README and MIT licence.

| Folder | Source | Commit | What it is |
| --- | --- | --- | --- |
| `TTV_JWST_paper/` | https://github.com/bluecloud135/TTV_JWST_paper | e628cc3978b3c237932b3e0a7b890768a285554e | Eureka! Stage 1-5 files for the white light curves of 37 systems (a transit-timing study); no spectroscopic fits |
| `ERS_NIRCam/` | https://github.com/meganmansfield/ERS_NIRCam | 5c94c42efa634a8fe07ae6cf1ba66bf60ffa7035 | The Eureka! reduction of WASP-39b NIRCam F322W2 (program 1366) of Ahrer et al. 2023, Stages 1-6 |

`compare_settings.py` prints their Stage 1 and Stage 3 settings by mode beside this survey's templates
(`compare_settings.log`).

## Control files from Zenodo records

Zenodo refuses this machine, so these were downloaded by hand and are kept, untracked, under
`data/published_spectra/raw/zenodo_<record>/`. Their licences were not read.

| Record | Paper | Kept | What it is |
| --- | --- | --- | --- |
| 14779026 | Kirk et al. 2025, WASP-15b (BOWIE-ALIGN) | all nine archives; `extraction_input_files/` unpacked | Eureka! Stage 1-6 files of two independent reductions (`Eureka_r1`, `Eureka_r2`), the Tiberius inputs, the Stage 1 images and the light curves. The summary record's WASP-15b Eureka! R100 file equals the `Eureka_r1` spectrum |
| 15097695 | Meech et al. 2025, TrES-4b (BOWIE-ALIGN) | all six archives; `extraction_input_files/` unpacked | Eureka! Stage 1-6 files, with separate white-light fit files |
| 8264964 | Bell et al. 2023, WASP-80b NIRCam F322W2 | the 14 control files | Eureka! Stage 1-6 files for the transit and the eclipse |
| 10161743 | Carter, May et al. 2024, WASP-39b (ERS data synthesis) | the archive; control files unpacked to `control_files/` | Eureka! Stage 4 files per mode and binning, the joint white-light fit (juliet), the time-series spectra and the transmission spectra |

Records named by the BOWIE-ALIGN summary paper (arXiv:2612.07154, data availability) and not in hand:
18682265 (HAT-P-30b, Claringbold et al. 2026), 15430203 (WASP-94Ab, Ahrer et al. 2025), 18864528 (NGTS-2b,
Fairman et al. 2026) and 17092001 (KELT-7b, Ahrer et al. 2025).

`bowie_align_settings.py` prints the WASP-15b and TrES-4b settings beside this survey's templates
(`bowie_align_settings.log`). What it shows:

- The published files are not one recipe. The three reductions disagree on the Stage 3 outlier thresholds
  (`p7thresh` 60, 60 and 5; `p5thresh` 10 and 5; `bg_thresh` 5, 10 and 7), the background half-width (8, 5 to 10,
  6), the Stage 4 clipping box, the limb-darkening treatment (u2 free; both free), `lsq_first`, and the chains
  (50 walkers and 1000 steps; 40 and 2500; 450 and 20000).
- The survey's Stage 3 values are all inside that range, and `p7thresh` 60 is the WASP-15b value.
- All published files agree, and the survey differs, on: `skip_wavecorr` False (survey: True, the Eureka! 1.4
  template value), `expand_mask` 8 (survey: 10, from the HAT-P-30b paper's text), the Stage 3 window end at
  column 2040 (survey: 2044), `lsq_tol` 1e-6 (survey: 1e-7) and Normal priors on rp, c0 and c1 (survey: uniform).
  `bg_y1` and `bg_y2` also differ, but Eureka! overrides both when `masktrace` is on.
- Every published fit-parameter file has `scatter_mult` free, as the survey does.

`wavecorr_size.py` measures what the Stage 2 wavelength correction does, on the published WASP-15b Stage 1
images (`wavecorr_size.log`): it moves the wavelengths by 0.012 nm at most, which is 0.02 pixel; an R = 100 bin
is 28 to 52 nm wide. So skipping it, as the survey does, changes nothing that can be measured.

The white-light set (`TTV_JWST_paper/`) covers 16 of the survey's 26 visits.

## HAT-P-30b control files (record 18682265)

In hand since 14 Dec, with records 15430203 (WASP-94Ab), 18864528 (NGTS-2b) and 17092001 (KELT-7b); only the
HAT-P-30b Eureka! files have been read so far (`extraction_input_files.zip`, Stages 1-5 per detector). Read by hand
against `code/reduction_pipeline/templates/`:

- The same as the survey: Stage 1 `expand_mask` 10, `jump_rejection_threshold` 10, group-level background with
  the trace masked; Stage 3 `spec_hw` 4, `bg_hw` 8, `bg_thresh` [5,5], `p3thresh` 5, `p5thresh` 10, `p7thresh` 60,
  `window_len` 13; Stage 4 `sigma` 5, `box_width` 25, `maxiters` 5.
- Different from the survey: `skip_wavecorr` False (survey: True); Stage 3 `median_thresh` 3 (survey: 5) and
  `xwindow` [600,2040] on NRS1 (survey: ending at 2044); Stage 4 `clip_unbinned` True (survey: False); Stage 5
  `lsq_tol` 1e-6 (survey: 1e-7), Normal priors on rp, c0 and c1 (survey: uniform).
- The Stage 5 files are the spectroscopic fits (`white_fixed` on t0, inc and a): 100 walkers, 5000 steps, 2000
  burn-in. The paper's text gives 50 walkers and 3000 steps (1000 burn-in) for the white-light fit and is silent
  on the spectroscopic fits. The survey uses 50 x 3000 for both.
