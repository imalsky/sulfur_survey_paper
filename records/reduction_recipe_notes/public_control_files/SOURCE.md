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

Four more records named by the BOWIE-ALIGN summary paper (arXiv:2612.07154, data availability) are in hand:
18682265 (HAT-P-30b, Claringbold et al. 2026), 15430203 (WASP-94Ab, Ahrer et al. 2025), 18864528 (NGTS-2b,
Fairman et al. 2026) and 17092001 (KELT-7b, Ahrer et al. 2025). Only the HAT-P-30b record holds Eureka! control
files (Stages 1-5 per detector, unpacked to `zenodo_18682265/unpacked/eureka/Eureka_extraction_files/`); the
archives of the other three hold no `.ecf` or `.epf` file [M, member lists].

`bowie_align_settings.py` prints the HAT-P-30b, WASP-15b and TrES-4b settings beside this survey's templates
(`bowie_align_settings.log`). What it shows:

- The published files are not one recipe. The four reductions disagree on the Stage 3 outlier thresholds
  (`p7thresh` 60, 60, 60 and 5; `p5thresh` 10 and 5; `bg_thresh` 5, 10 and 7), the background half-width (5 to
  10), the Stage 4 clipping (`clip_unbinned` on in four files and off in four; box 5 to 25), the limb-darkening
  treatment (fixed; u2 free; both free), `lsq_first` (off in six files, on in two) and the chains (50 to 4500
  walkers, 1000 to 20000 steps).
- The two detector files of one reduction also differ. HAT-P-30b NRS1 and NRS2: `expand_mask` 10 and 8, Stage 1
  `p3thresh` 3 and 4, `skip_saturation` False and True, `bg_hw` 8 and 10, `bg_method` median and std,
  `median_thresh` 3 and 5, `run_nwalkers` 100 and 50. The paper's text gives the `bg_hw` pair and no other.
  So a control file is the last saved state of one detector's run, not a recipe for both.
- Where the files of a reduction disagree, the survey has the NRS1 value or the Eureka! default: `expand_mask`
  10, `skip_saturation` False, `bg_method` median, `median_thresh` 5, `clip_unbinned` False.
- Chains: the HAT-P-30b files have 5000 steps with 2000 burn-in, and 100 (NRS1) or 50 (NRS2) walkers. The
  paper's text gives 50 walkers and 3000 steps with 1000 burn-in. The text outranks the file, so the survey
  keeps 50 x 3000.
- All published files agree, and the survey differs, on four things:
  1. `skip_wavecorr` False (survey: True, the Eureka! 1.4 default);
  2. the Stage 3 window ends at column 2040 (one file: 2042; survey: 2044);
  3. `lsq_tol` 1e-6 (survey: 1e-7, the Eureka! default);
  4. Normal priors in the channel fits: rp N(a rounded catalogue value, 0.01), c0 N(1, 0.05), c1 N(0, 0.01),
     `scatter_mult` N(1.1, 1) (survey: uniform). The TrES-4b files centre rp on 0.09, the WASP-15b value, for a
     planet with rp 0.105, so the published centre is not a careful choice.
- All six published Stage 1 files have `ignore_low` 600, on NRS2 too. The survey has none on NRS2, where the
  trace starts at column 0. With 600 there, Eureka! holds the trace mask at its column-600 position for the
  first 600 columns [I, from `group_level.py`; not measured].
- `exotic_ld_grid` is `3D` in every file and `stagger` in the survey: the same grid under its newer name. `bg_y1`
  and `bg_y2` also differ, but Eureka! overrides both when `masktrace` is on.
- Every published fit-parameter file has `scatter_mult` free, as the survey does.

`wavecorr_size.py` measures what the Stage 2 wavelength correction does, on the published WASP-15b Stage 1
images (`wavecorr_size.log`): it moves the wavelengths by 0.012 nm at most, which is 0.02 pixel; an R = 100 bin
is 28 to 52 nm wide. So skipping it, as the survey does, changes nothing that can be measured.

The white-light set (`TTV_JWST_paper/`) covers 16 of the survey's 26 visits.
