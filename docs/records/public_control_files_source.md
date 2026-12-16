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
| 14503925 | Mayo et al. 2025, WASP-166b (G395M and SOSS) | the archive; the readme and `2._Data_Reduction/2.2._NIRSpec/` unpacked | Eureka! Stage 2-6 files of three G395M binnings (R = 100, constant 0.018 um, 2.2 pixel) and their Stage 6 spectrum tables. No light curves and no Stage 1 file: Stage 1 is the MAST rate files. The SOSS part holds Stage 4-6 files only (Stages 1-3 were made with Ahsoka) |

Four more records named by the BOWIE-ALIGN summary paper (arXiv:2612.07154, data availability) are in hand:
18682265 (HAT-P-30b, Claringbold et al. 2026), 15430203 (WASP-94Ab, Ahrer et al. 2025), 18864528 (NGTS-2b,
Fairman et al. 2026) and 17092001 (KELT-7b, Ahrer et al. 2025). Only the HAT-P-30b record holds Eureka! control
files (Stages 1-5 per detector, unpacked to `zenodo_18682265/unpacked/eureka/Eureka_extraction_files/`); the
archives of the other three hold no `.ecf` or `.epf` file [M, member lists].

The WASP-166b record is the only complete public Eureka! recipe for G395M that covers a survey visit [M, files
read]. Its constant-width files (`S2_thru_S6_v81`) differ from the BOWIE-ALIGN recipe in these ways:

- Stage 1 is the default jwst pipeline (MAST rate files made with jwst 1.13.3), with no group-level background
  step.
- Stage 3: `window_len 1`, so the median frame is not smoothed and its outlier test never runs; `p7thresh 10`,
  `p3thresh 2.5`, `bg_thresh [10,10]`, `xwindow [668,2047]`, `ywindow [0,31]`.
- Stage 4: a hand-built column mask, `mask_columns [1084, 1085, 1094, 1095, 1096, 1097, 1098, 1239, 1586, 1587]`
  (the paper: built from "evidence of bad pixel columns in the 2D light curves"); integrations clipped at 3 sigma
  in a 5-point box.
- Stage 5: nested sampling (dynesty, 2000 live points); the orbit fixed (period 5.44354215 d, t0 60325.7213,
  inclination 88.40 deg, a/R* 11.57); both limb-darkening coefficients free in U(0, 1); a linear baseline plus
  linear terms in the trace position and width (`ypos`, `ywidth`); the first integration clipped.
- The paper used Eureka! v0.10. Its Stage 4 has no automatic column-outlier test (`mad_sigma` came later), and
  its gain-map cut is the same code as in 1.4, with the one-pixel shift [M, v0.10 and commit e8ea1d1c sources,
  `bright2flux.py`]. Commit e8ea1d1c is the version the WASP-15b and KELT-7b papers name.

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

`docs/records/zenodo_records_found.md` lists every public reduction record found for each mode, on disk or not,
with what each holds; `zenodo_search/search.py` and `describe.py` are the queries behind it.

## The other downloaded records, and the baseline of each mode

`docs/records/zenodo_inventory.md` lists 18 more records: per record, the pipelines, the Eureka! stages with
control files, the products a replica can be compared with, and the main Stage 1, 3, 4 and 5 settings as
written (`extract_keys.py` prints them). No record states its Eureka! version. The most complete published
Eureka! reduction of each mode [M, file lists; settings not yet compared with our templates]:

| Mode | Record | What it holds | What it lacks |
| --- | --- | --- | --- |
| G395H | 14779026 (WASP-15b) | Stages 1-6, Stage 1 images, light curves, fit tables | - |
| G395M | 14503925 (WASP-166b) | Stages 2-6, spectra | Stage 1 (the archive's rate files), light curves |
| PRISM | 17295045 (WASP-39b, Schleich et al. 2025) | Stages 1-6 with the products of every stage, chains and logs | the code of three local keys |
| NIRCam F322W2 | 10780449 (WASP-107b); 8264964 and 25105532 (WASP-80b, a survey planet) | Stages 1-6 and spectra | light curves |
| NIRCam F444W | 10572758 (GJ 341b) | Stages 1-6 for visit 1, Stage 3 spectra, light curves | control files of visits 2 and 3 |
| MIRI LRS | 10055845 (WASP-39b, Powell et al. 2024) | Stages 1-6, white and spectroscopic light curves, spectrum | Stage 3 spectra, chains |
| NIRISS SOSS | none complete: 20419021 (KELT-7b) has Stages 1-5 and a spectrum; 14193061 (WASP-17b) has Stages 4-6 on another pipeline's extraction | | light curves; a survey planet |

