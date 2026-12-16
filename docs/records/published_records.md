# Published reduction records

The public records of JWST transit reductions: which exist for each mode, what each downloaded one holds, and the public control files copied into this repository.

## Public reduction records, by mode

- The search for full public reductions that a survey mode can be matched against, made on 2026-12-15.
- Method: `search.py` (DataCite queries on "Eureka control files", each survey planet, each mode), the Zenodo
  ids named in the saved papers, and each record's page for its file list.
- A full recipe needs four things: (A) the visit is a survey visit, (B) the reduction uses Eureka!, (C) control
  files with the fit priors, (D) stage products for a stage-by-stage match. Each row says which it has.
- For a record not on disk, only its page was read: the contents of an archive are unknown until it is
  on disk.
- Zenodo ids come in pairs (all versions, one version). The id given is the one whose page lists the files.

### What each mode has

| Mode | Baseline record (on disk) | A | B | C | D | Gap |
|---|---|---|---|---|---|---|
| G395H | 14779026, WASP-15b | yes | yes | yes | yes | none |
| G395M | 14503925, WASP-166b | yes | yes | yes | spectra only | no light curves; Stage 1 is the archive's own |
| PRISM | 17295045, WASP-39b | yes | yes | yes | Stages 1-6, two masks | none; 7388032 holds the ERS light curves and spectra |
| NIRCam F322W2, F444W | 25105532, WASP-80b | yes | yes | yes | spectra only | light curves exist for HD 209458b (22896242, no control files) and WASP-39b (10161743) |
| MIRI LRS | 10055845, WASP-39b | yes | yes | yes | light curves and spectra of three pipelines | this is the reduction with the unexplained drop past 10 um; 25105532 has a second set of control files (WASP-80b) |
| NIRISS SOSS | 20419021, KELT-7b | no | yes | yes | spectra only | not a survey planet; 7709712 (WASP-39b) has light curves and spectra of several pipelines, with a nirHiss notebook and no Eureka! files |

### Records not on disk

| Record | Paper, planet | Mode | A | B | C | D | Size |
|---|---|---|---|---|---|---|---|
| 10002089 | May et al. 2023, GJ 1132b | G395H | no | yes | yes | Stage 3 output | 2.2 GB |
| 14735689 | Schmidt et al. 2025, K2-18b | G395H, SOSS | no | yes (G395H) | yes (G395H) | Stage 3 output; SOSS spectra | 448 MB |

Found and not opened: 24296970 (GEMS PRISM light curves and spectra, no control files in its description),
7101283 (ERS NIRCam, no control files in its description), 13146949 and 11168833 (eclipse sets), and the COMPASS
G395H records 14720056, 13136894, 18747984, 15742733, 14841601, 19957166 and 10658637.

### On disk already

- Each record is in `data/published_spectra/raw/zenodo_<record>_<name>/`, with its archives tested and unpacked
  in `unpacked/` (contents read on 2026-12-15). The first group came earlier: 8264964, 10161743, 14503925,
  14779026, 15097695, 15430203, 17065171, 17092001, 18682265, 18864528, 23244472 (`docs/records/published_records.md` says what each
  holds).

| Record | Paper, planet | Mode | What it holds |
|---|---|---|---|
| 17295045 | Schleich et al. 2025, WASP-39b | PRISM | Eureka! files for Stages 1-6 with the fit priors; products of Stages 1-6; a bad-pixel mask used in Stage 1; the list of detector columns left out in Stage 4. Only the control files, logs and Stage 6 are unpacked (the stage archives are 17 GB) |
| 7388032 | Rustamkulov et al. 2023, WASP-39b | PRISM | normalised light curves (4 files), spectra (5), no control files |
| 25105532 | Triantafillides et al. 2026, WASP-80b | F322W2, F444W, MIRI | Eureka! files for Stages 1-6 per mode with the fit priors (the F444W one with spots), limb-darkening tables, three spectra |
| 22896242 | Maguire & Ahrer 2026, HD 209458b | F322W2, F444W | Eureka! spectroscopic light curves of both filters, one spectrum file, no control files |
| 11459715 | Fu et al. 2024, HD 189733b | F322W2, F444W | spectrum, white light curve, models; no control files |
| 10055845 | Powell et al. 2024, WASP-39b | MIRI | Eureka! files for Stages 1-6 with the fit priors; white and spectroscopic light curves of Eureka!, Tiberius and SPARTA; spectra; background models |
| 20089901 | Chubb & Grant et al. 2026, HD 209458b | MIRI | ExoTiC-MIRI spectrum with light curves, and four more spectra; no Eureka! files |
| 8360121 | Grant et al. 2023, WASP-17b | MIRI | Eureka! control files (6) and fits at three binnings; ExoTiC-MIRI products |
| 10525170 | Bell et al. 2024, WASP-43b (phase curve) | MIRI | Eureka! control files (10), light curves, spectra |
| 20419021 | Schmidt et al. 2026, KELT-7b | SOSS | Eureka! files for Stages 1-5 with the fit priors; Eureka! and FIREFLy spectra |
| 7709712 | Feinstein et al. 2023, WASP-39b | SOSS | a nirHiss reduction notebook, white and spectroscopic light curves, spectra of several pipelines |
| 14193061 | Louie et al. (record of 2024), WASP-17b | SOSS | Ahsoka (Eureka! Stages 4-6 files, 16), one exoTEDRF spectrum, transitspectroscopy files |
| 10780449 | Welbanks et al. 2024, WASP-107b | F322W2, F444W, MIRI | Eureka! control files per mode, spectra |
| 10779292 | Beatty et al. 2024, GJ 3470b | F322W2, F444W | Eureka! control files |
| 12765422 | Murphy et al. 2024, WASP-107b | F322W2 | Eureka! files for Stages 1-3 |
| 10572758 | Kirk et al. 2024, GJ 341b | F444W | Eureka! and Tiberius control files, light curves of three pipelines, spectra |
| 13787956 | Schlawin et al. 2024, GJ 1214b | G395H, MIRI | Eureka! control files per detector and for MIRI, spectra |
| 13363863 | Scarsdale et al. 2024, L 98-59c | G395H | Eureka! files for Stages 1-4, two spectra (the light-curve archive was not fetched) |

- 10161743 (the ERS data synthesis for WASP-39b) has Stage 4 control files and spectroscopic light curves for
  PRISM, NIRCam F322W2, SOSS orders 1 and 2, and G395H.
- `TTV_JWST_paper/` has Stage 1 to 5 Eureka! control files for these survey visits: HAT-P-12b G395M and MIRI,
  Kepler-12b PRISM (both visits), WASP-39b NIRCam, G395H and MIRI, HD 189733b NIRCam (both), WASP-80b NIRCam
  (both), WASP-166b G395M. They were made for white-light transit times: Stage 4 makes one band, and no spectrum
  was published from them. So they are a second source for Stages 1 to 3, with no known answer.

### Not found

- No record for HAT-P-12b, TOI-1130b, Kepler-12b, HAT-P-1b, WASP-94Ab, NGTS-2b or HAT-P-30b beyond those on disk.
- No second G395M reduction with a published spectrum.
- No Eureka! SOSS reduction of a survey visit.

## Inventory of downloaded Zenodo records of JWST transit reductions

Scope: the 18 records under `data/published_spectra/raw/` that `docs/records/published_records.md` does not describe one by one.
Everything below was read from the files on disk.

### How this was read

- Archive member lists were read with `zipfile` and `tarfile`. Every `.ecf`, `.epf`, readme and
  `run_eureka.py` member of every archive already exists, under the same file name, in that record's
  `unpacked/` folder, so nothing new was unpacked.
  Same names were compared; contents of the archive and the unpacked copy were not compared byte by byte.
- Control-file keys are quoted as written (`key=value`, text before `#`). They come from
  `extract_keys.py` in this folder, not from retyping. A duplicate key is shown twice, in file order.
  "absent" means the key is not in that file. Keys that were not asked for and are not related are not printed.
- The skip switches are printed for Stage 1 only when True, plus the first-frame, last-frame and RSCD ones
  always. Stage 2 and Stage 6 files are not quoted.
- Eureka! version: no control file, readme or readable log in any of the 18 records states it [verified: grep
  for "version" in all control files and readmes; the per-stage logs of the PRISM record searched in
  memory]. A folder named `Eureka_v1` is a label, not a software version.
- A paper is named here only if a readme or a data file names it. A paper named only in a folder or file
  name is marked "folder name only".

### Verdict rule

One of four phrases, with a short qualifier.

- "full Eureka! recipe with products": control files for the stages the reduction used, plus reduced
  products of several stages, including light curves or fit tables.
- "control files only": control files, with at most a final spectrum table. No light curves.
- "spectra only": Eureka! products but no control files.
- "no Eureka!": the record holds no Eureka! output.

Light curves compared as a replica target mean the binned light curves with model and residuals (Stage 4
or 5 level). A final spectrum alone does not test a replica below Stage 6.


### 10055845: WASP-39b, MIRI LRS

Folder: `zenodo_10055845_WASP-39b_MIRI_Powell`

1. Planet, mode, paper. Planet: WASP-39b. Mode: MIRI LRS (folder name; the S4 range 5-12 um agrees). Paper: no readme names it; folder name only: Powell. The `Data_Products/README.txt` says Team1 = Tiberius, Team2 = Eureka!, Team3 = SPARTA and names no paper.

2. Pipelines. Eureka!, Tiberius and SPARTA products. Only Eureka! has control files.

3. Eureka! control files. Folder `Eureka!_ECF_files/`: S1, S2, S3, S4, S5, S6 `.ecf` and `S5_wasp39b_transit_lrs_fitpar.epf`, plus `WASP39b_KippingLD_spectra.txt` (the limb-darkening prior file). One set, one detector. Version: not found.

4. Products to compare with.

- Stage 1/2 images: one MAST-style file, `ExtendedFigure1_.../jw02783001001_04103_00001-seg002_mirimage_calints.fits` (one segment, 144 MB), plus `Eureka!_science.npy` and `Eureka!_bkd.npy` (small arrays).
- Stage 3 spectra: not found.
- Stage 4/5 light curves: `Figure1_ExtendedFigure2_.../Eureka!-white-light-curve.h5` (1770 points; datasets `time` BJD_TDB, `flux` and `flux_error` DN, `best_fit_model` DN, `residuals` and `residuals_error` ppm). `Eureka!_reduction-spectroscopic-light-curves.h5`: 28 channels, keys `f_N`, `fe_N` (DN), `model_N`, `w_N`, `we_N`, `time`.
- Stage 5 fit tables and chains: not found.
- Final spectrum: `Figure2_Spectra/spectra/Eureka!-wasp-39b-spectrum.h5`, 28 points; datasets `wavelength` (microns), `wavelength_error` (microns), `dppm` (ppm), `dppm_error` (ppm). S4 `nspecchan=28` matches.

5. Verdict: full Eureka! recipe with products. It lacks Stage 3 spectra, Stage 5 tables and chains. Stage 5 uses NUTS with starry, so a replica needs the `starry` and `pymc` stack.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[Eureka!_ECF_files/S1_wasp39b_transit_lrs.ecf] skip_ipc=True; skip_firstframe=True; skip_lastframe=False; skip_rscd=True; jump_rejection_threshold=7.0; absent: grouplevel_bg, bias_correction, remove_390hz
[Eureka!_ECF_files/S3_wasp39b_transit_lrs.ecf] ywindow=[140, 393]; xwindow=[11, 60]; dqmask=True; bg_hw=11; bg_thresh=[5,5]; bg_deg=0; p3thresh=5; spec_hw=5; fittype=meddata; window_len=7; median_thresh=5; p5thresh=10; p7thresh=10; absent: bg_method, expand
[Eureka!_ECF_files/S4_wasp39b_transit_lrs.ecf] nspecchan=28; wave_min=5.0; wave_max=12.0; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; compute_ld=False; absent: mask_columns
[Eureka!_ECF_files/S5_wasp39b_transit_lrs.ecf] rescale_err=False; fit_par=./S5_wasp39b_transit_lrs_fitpar.epf; use_generate_ld=None; ld_file=./WASP39b_KippingLD_spectra.txt; fit_method=[nuts]; run_myfuncs=[starry, expramp, polynomial, ypos, ywidth]; manual_clip=[[None,9]]; tune=10000; draws=4000; chains=2; target_accept=0.85; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
```

### 10525170: WASP-43b, MIRI LRS (phase curve)

Folder: `zenodo_10525170_WASP-43b_MIRI`

1. Planet, mode, paper. Planet: WASP-43b. Mode: MIRI LRS (S3 `xwindow`, 14 channels over 5-12 um). The fit is a phase curve (`sinusoid_pc`), so the record is not a transit-only reduction. Paper: the README in `3_Models/Retrievals` names Bell et al. 2024, Nat.

2. Pipelines. Eureka! (two reductions, `eureka_v1` and `eureka_v2`), SPARTA and TEATRO. Only `Eureka_v1` has control files.

3. Eureka! control files. `0_ECFs/Eureka_v1/`: S1, S2, S3, S4, S4_white, S5, S5_white, S6 `.ecf`, plus `S5_WASP-43b_fitpar_starry.epf` and `S5_WASP-43b_fitpar_starry_white.epf`. No files for `eureka_v2`. Version: not found (`v1` is the folder label).

4. Products to compare with.

- Stage 1-3 products: not found.
- Stage 4 light curves: `1_Light_Curves/eureka_v1.h5` (and v2, sparta, teatro): `flux` and `err` [14 channels, 9216], `flux_white`, `err_white`, `mask`, `time`, `wavelength`, `wave_low`, `wave_hi`, `wave_err`, `centroid_y`, `psf_width_y` (unit attribute only on the centroid and width: pixels).
- Stage 5 fit tables and chains: not found.
- Final spectra: `2_Planetary_Spectra/eureka_v1.h5`: `wavelength` (14), `transitDepth` (14, (Rp/Rs)^2 in ppm) with `_errorNeg`/`_errorPos`, and `fp_fs` [4 phases, 14] (Fp/Fs in ppm). S4 `nspecchan=14` matches.

5. Verdict: full Eureka! recipe with products, for v1 only. It lacks Stage 3 spectra and Stage 5 fits. The target is a phase curve (starry, NUTS).

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[Eureka_v1/S1_WASP-43b.ecf] skip_ipc=True; skip_firstframe=True; skip_lastframe=False; skip_rscd=True; jump_rejection_threshold=8.0; absent: grouplevel_bg, bias_correction, remove_390hz
[Eureka_v1/S3_WASP-43b.ecf] ywindow=[140, 393]; xwindow=[11, 61]; dqmask=True; bg_hw=11; bg_thresh=[5,5]; bg_deg=0; p3thresh=5; spec_hw=5; fittype=meddata; window_len=7; median_thresh=5; p5thresh=10; p7thresh=10; absent: bg_method, expand
[Eureka_v1/S4_WASP-43b.ecf] nspecchan=14; wave_min=5.0; wave_max=12.0; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; compute_ld=False; absent: mask_columns
[Eureka_v1/S4_WASP-43b_white.ecf] nspecchan=1; wave_min=5.0; wave_max=10.5; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; compute_ld=False; absent: mask_columns
[Eureka_v1/S5_WASP-43b.ecf] rescale_err=False; fit_method=[nuts]; run_myfuncs=[starry, sinusoid_pc, polynomial, expramp, ypos, ywidth]; fit_par=./S5_WASP-43b_fitpar_starry.epf; manual_clip=[[None,779]]; use_generate_ld=None; ld_file=None; ld_file_white=None; tune=6000; draws=6000; chains=3; target_accept=0.95; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
[Eureka_v1/S5_WASP-43b_white.ecf] rescale_err=False; fit_method=[exoplanet, nuts]; run_myfuncs=[starry, sinusoid_pc, polynomial, expramp, ypos, ywidth]; fit_par=./S5_WASP-43b_fitpar_starry_white.epf; manual_clip=[[None,779]]; use_generate_ld=None; ld_file=None; ld_file_white=None; tune=6000; draws=6000; chains=3; target_accept=0.95; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
```

### 10572758: GJ 341 b, NIRCam F444W

Folder: `zenodo_10572758_GJ341b_NIRCam`

1. Planet, mode, paper. Planet: GJ 341 b. Mode: NIRCam LW grism. The filter is not written in any file. The spectrum runs 3.91-4.99 um and the S4 range is 3.9-5.0 um, which is F444W [inferred]. Paper: the READMEs name Kirk et al. (2024).

2. Pipelines. Eureka!, Tiberius, and Tswift (a third pipeline, not in your list).

3. Eureka! control files. `extraction_control_files/Eureka/visit1/`: S1, S2, S3, S4, S5, S6 `.ecf`, `S5_fit_par_t1_spec.epf`, `S5_fit_par_t1_white.epf`. Only visit 1. No files for visits 2 and 3. The Tiberius README says Tiberius used the same setup for all three; no Eureka! file says that. Version: not found.

4. Products to compare with.

- Stage 1/2 images: not found.
- Stage 3 spectra: `stellar_spectra/Eureka/S3_gj341_t{1,2,3}_ap3_bg30_SpecData.h5` (135 MB each, not flux calibrated).
- Stage 4 light curves: no separate files. Stage 6 files `light_curves/Eureka/spectroscopic/S6_gj341_t{1,2,3}_ap3_bg30_LC.h5` hold `lcdata`, `lcerr`, `model`, `residuals` (read as in the README).
- Stage 5 white-light tables: `light_curves/Eureka/white_light/S5_gj341_t1_ap3_bg30_Table_Save_shared.txt`, `..._t2_..._ch0.txt`, `..._t3_..._ch0.txt` (columns `time`, `lcdata`, `model`, `residuals` per the README). Chains: not found.
- Final spectra: `transmission_spectra/Eureka/GJ341b_Eureka_spectrum.txt` (55 rows, 3.91-4.99 um; columns wavelength um, wavelength error um, (Rp/Rs)^2 ppm, error ppm) and `..._visit{1,2,3}.txt` (ECSV: wavelength, bin_width, rp^2_value, rp^2_errorneg, rp^2_errorpos; (Rp/Rs)^2 as a fraction). S4 `nspecchan=55` matches.

5. Verdict: full Eureka! recipe with products. It lacks control files for visits 2 and 3 and Stage 1/2 products. Stage 1 sets `skip_jump=True` and a row-by-row background (`bg_disp=True`).

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[visit1/S1_gj341_t1.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; skip_jump=True; jump_rejection_threshold=4.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=True; bg_y1=33; bg_y2=33; bg_deg=0; p3thresh=4; bg_disp=True; bg_x1=640; bg_x2=2048; masktrace=True; expand_mask=60; absent: remove_390hz
[visit1/S3_gj341_t1.ecf] ywindow=[4, 64]; xwindow=[790, 1950]; dqmask=False; expand=1; ff_outlier=True; bg_thresh=[4,4]; bg_hw=30; bg_deg=None; p3thresh=3; spec_hw=3; fittype=meddata; median_thresh=10; window_len=7; p5thresh=10; p7thresh=7; absent: bg_method
[visit1/S4_gj341_t1.ecf] nspecchan=55; wave_min=3.9; wave_max=5.0; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=3.5; box_width=50; maxiters=5; compute_ld=True; absent: mask_columns
[visit1/S5_gj341_t1.ecf] rescale_err=False; fit_par=./S5_fit_par_t1_spec.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial,expramp]; manual_clip=[[0,300]]; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=False; run_nsteps=10000; run_nwalkers=50; run_nburn=1000; run_nlive=1024; run_bound='multi'; run_sample='auto'; run_tol=0.1; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
```

### 10779292: GJ 3470 b, NIRCam

Folder: `zenodo_10779292_GJ3470b_NIRCam`

1. Planet, mode, paper. Planet: GJ 3470 b (file names). Modes: NIRCam F322W2 and F444W grism; F210M is the short-wave photometric channel (folders `F210M_with_F322W2`, `F210M_with_F444W`; S4 `nspecchan=1`). Paper: no readme; folder name does not name one.

2. Pipelines. Eureka! only.

3. Eureka! control files. `FinalECFs/F322W2/` and `F444W/`: S1-S6 `.ecf`, `S5_..._fitpar.epf`, `LDCoeffs_ATLAS_*.txt`. `F210M_with_F322W2/` and `F210M_with_F444W/`: S1-S4 only. Version: not found.

4. Products to compare with.

Reduced products: none. The record is one zip of 24 small control files (21 KB).

5. Verdict: control files only. No light curves, spectra or tables.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[F210M_with_F322W2/S1_nircam_GJ_3470_SW.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=10.0; absent: grouplevel_bg, bias_correction, remove_390hz
[F210M_with_F322W2/S3_nircam_GJ_3470_SW.ecf] ywindow=[0, 255]; xwindow=[550, 1450]; dqmask=True; flag_bg=True; bg_thresh=[7,7]; interp_method=cubic\; absent: bg_hw, spec_hw, bg_deg, bg_method, p3thresh, p7thresh, median_thresh, window_len, fittype, expand
[F210M_with_F322W2/S4_nircam_GJ_3470_SW.ecf] nspecchan=1; wave_min=None; wave_max=None; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=8; box_width=50; maxiters=5; compute_ld=False; absent: mask_columns
[F210M_with_F444W/S1_nircam_GJ_3470_SW.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=10.0; absent: grouplevel_bg, bias_correction, remove_390hz
[F210M_with_F444W/S3_nircam_GJ_3470_SW.ecf] ywindow=[20, 250]; xwindow=[1000, 2040]; dqmask=True; flag_bg=True; bg_thresh=[7,7]; interp_method=cubic; absent: bg_hw, spec_hw, bg_deg, bg_method, p3thresh, p7thresh, median_thresh, window_len, fittype, expand
[F210M_with_F444W/S4_nircam_GJ_3470_SW.ecf] nspecchan=1; wave_min=None; wave_max=None; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=8; box_width=50; maxiters=5; compute_ld=False; absent: mask_columns
[F322W2/S1_GJ3470b_transit_F322W2.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8; absent: remove_390hz
[F322W2/S3_GJ3470b_transit_F322W2.ecf] ywindow=[5, 64]; xwindow=[15, 1709]; ff_outlier=False; bg_thresh=[5,5]; bg_hw=13; bg_deg=1; p3thresh=7; spec_hw=5; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
[F322W2/S4_GJ3470b_transit_F322W2.ecf] nspecchan=100; wave_min=2.45; wave_max=3.95; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[15, 16, 17, 31, 235, 468, 674, 808, 814, 858, 862, 1101, 1235, 1241, 1552]; compute_ld=False
[F322W2/S5_GJ3470b_transit_F322W2.ecf] rescale_err=False; fit_method=[nuts]; run_myfuncs=[starry, polynomial, ypos, ywidth]; fit_par=./S5_GJ3470b_transit_F322W2_fitpar.epf; use_generate_ld=None; ld_file=./LDCoeffs_ATLAS_F322W2_nl100.txt; ld_file_white=None; manual_clip=[[0,150]]; tune=4000; draws=3000; chains=2; target_accept=0.85; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
[F444W/S1_GJ3470b_transit_F444W.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8; absent: remove_390hz
[F444W/S3_GJ3470b_transit_F444W.ecf] ywindow=[5, 64]; xwindow=[738, 2000]; ff_outlier=False; bg_thresh=[5,5]; bg_hw=13; bg_deg=1; p3thresh=7; spec_hw=5; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
[F444W/S4_GJ3470b_transit_F444W.ecf] nspecchan=72; wave_min=3.89; wave_max=4.97; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[814, 1295, 1524, 1534, 1613, 1766, 1767, 1893]; compute_ld=False
[F444W/S5_GJ3470b_transit_F444W.ecf] rescale_err=False; fit_method=[nuts]; run_myfuncs=[starry, polynomial, ypos, ywidth]; fit_par=./S5_GJ3470b_transit_F444W_fitpar.epf; use_generate_ld=None; ld_file=./LDCoeffs_ATLAS_F444W_nl72.txt; ld_file_white=None; manual_clip=[[0,150]]; tune=4000; draws=3000; chains=2; target_accept=0.85; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
```

### 10780449: WASP-107 b, NIRCam F322W2 and F444W, MIRI LRS

Folder: `zenodo_10780449_WASP-107b_NIRCam_MIRI`

1. Planet, mode, paper. Planet: WASP-107 b. Modes: NIRCam F322W2, NIRCam F444W, MIRI LRS (folder names). Paper: no readme; not named.

2. Pipelines. Eureka! for all three modes; tshirt and Pegasus spectra for NIRCam (other pipelines); the Pegasus HST WFC3 spectra; retrieval corner plots (aurora, chimera, grid).

3. Eureka! control files. `FinalResults/NIRCam_F322W2_ECFs/`, `NIRCam_F444W_ECFs/`, `MIRI_LRS_ECFs/`: S1-S6 `.ecf`, `S5_..._fitpar.epf`, `LDCoeffs_ATLAS_*.txt` each. MIRI S4 holds explicit `wave_low`/`wave_hi` bin lists. Version: not found.

4. Products to compare with.

- Stage 1-5 products, light curves, tables: not found.
- Final spectra, `FinalSpectra/`: `NIRCam_F322W2_Fiducial_Eureka_Spectrum.txt` (100 rows, 2.46-3.94 um), `NIRCam_F444W_Fiducial_Eureka_Spectrum.txt` (77 rows), `MIRI_LRS_Fiducial_Eureka_Spectrum.txt` (58 rows, 5.06-13.63 um). Columns `wavelength bin_width depth error`; depth is (Rp/Rs)^2 as a fraction (units not written in the header). Row counts equal S4 `nspecchan` (100, 77, 58).

5. Verdict: control files only (plus final spectra). Complete control files for three modes; nothing between Stage 1 and the spectrum to compare with.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[MIRI_LRS_ECFs/S1_wasp107b_transit_lrs.ecf] skip_ipc=True; skip_firstframe=False; skip_lastframe=False; skip_rscd=True; jump_rejection_threshold=7.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; remove_390hz=True; grouplevel_bg=True; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8
[MIRI_LRS_ECFs/S3_wasp107b_transit_lrs.ecf] ywindow=[10, 393]; xwindow=[11, 61]; dqmask=True; ff_outlier=False; bg_thresh=[5,5]; bg_hw=10; bg_deg=0; p3thresh=5; spec_hw=4; fittype=meddata; window_len=7; median_thresh=5; p5thresh=10; p7thresh=10; absent: bg_method, expand
[MIRI_LRS_ECFs/S4_wasp107b_transit_lrs.ecf] nspecchan=58; wave_min=5.0; wave_max=13.71; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[352,288,193]; compute_ld=False; wave_low=<list of 58 values>; wave_hi=<list of 58 values>
[MIRI_LRS_ECFs/S5_wasp107b_transit_lrs.ecf] rescale_err=False; fit_method=[nuts]; run_myfuncs=[starry, expramp, polynomial, ypos, ywidth]; fit_par=./S5_wasp107b_transit_lrs_fitpar.epf; use_generate_ld=None; ld_file=./LDCoeffs_ATLAS_LRS.txt; manual_clip=[[None,800]]; tune=4000; draws=3000; chains=2; target_accept=0.85; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
[NIRCam_F322W2_ECFs/S1_WASP107b_transit_F322W2.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8; absent: remove_390hz
[NIRCam_F322W2_ECFs/S3_WASP107b_transit_F322W2.ecf] ywindow=[5, 64]; xwindow=[15, 1709]; ff_outlier=False; bg_thresh=[5,5]; bg_hw=13; bg_deg=1; p3thresh=7; spec_hw=5; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
[NIRCam_F322W2_ECFs/S4_WASP107b_transit_F322W2.ecf] nspecchan=100; wave_min=2.45; wave_max=3.95; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[31,  500,  510,  674,  733,  808,  814,  858, 1101, 1329, 1330, 1331, 1332, 1333, 1334]; compute_ld=False
[NIRCam_F322W2_ECFs/S5_WASP107b_transit_F322W2.ecf] rescale_err=False; fit_method=[nuts]; run_myfuncs=[starry, polynomial, ypos, ywidth]; fit_par=./S5_WASP107b_transit_F322W2_fitpar.epf; use_generate_ld=None; ld_file=./LDCoeffs_ATLAS_F322W2_nl100.txt; ld_file_white=None; tune=4000; draws=3000; chains=2; target_accept=0.85; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive, manual_clip
[NIRCam_F444W_ECFs/S1_WASP107b_transit_F444W.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8; absent: remove_390hz
[NIRCam_F444W_ECFs/S3_WASP107b_transit_F444W.ecf] ywindow=[5, 64]; xwindow=[738, 2000]; ff_outlier=False; bg_thresh=[5,5]; bg_hw=13; bg_deg=1; p3thresh=7; spec_hw=5; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
[NIRCam_F444W_ECFs/S4_WASP107b_transit_F444W.ecf] nspecchan=77; wave_min=3.89; wave_max=5.045; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[1295,]; compute_ld=False
[NIRCam_F444W_ECFs/S5_WASP107b_transit_F444W.ecf] rescale_err=False; fit_method=[nuts]; run_myfuncs=[starry, polynomial, ypos, ywidth]; fit_par=./S5_WASP107b_transit_F444W_fitpar.epf; use_generate_ld=None; ld_file=./LDCoeffs_ATLAS_F444W_nl77.txt; ld_file_white=None; manual_clip=[[475,490]]; tune=4000; draws=3000; chains=2; target_accept=0.85; absent: run_nsteps, run_nwalkers, run_nburn, run_nlive
```

### 11459715: HD 189733 b, NIRCam F322W2 and F444W

Folder: `zenodo_11459715_HD189733b_NIRCam_Fu2024`

1. Planet, mode, paper. Planet: HD 189733 b. Modes: NIRCam F322W2 and F444W (white light curve file names; spectrum 2.40-4.97 um). Paper: no readme; folder name only: Fu2024.

2. Pipelines. Not stated. The word "eureka" occurs in no file of the record (grep, case-insensitive).

3. Eureka! control files. No `.ecf`, `.epf`, readme or script. Not applicable.

4. Products to compare with.

- `zenodo/Data/transit spectrum/HD189733b_NIRCam_spectrum.txt`: 139 rows, columns wavelength um, wavelength error um, (Rp/Rs)^2, error (fractions; header `# wvl(micron) wvl_err(micron) (Rp/Rs)^2 (Rp/Rs)^2 err`).
- `zenodo/Data/whitelight transit lightcurve/F322W2_WL.txt` and `F444W_WL.txt`: two-column tables `# Time(hr) Normalized Flux` with later rows that change scale and are not explained [unverified beyond the header].
- `zenodo/Model/`: retrieval model spectra (Free and Grid).

5. Verdict: spectra only. The record does not say which pipeline made the spectrum, so it is not a Eureka! baseline.

6. Settings: no control file, so not found.

### 12765422: WASP-107 b, NIRCam F322W2

Folder: `zenodo_12765422_WASP-107b_F322W2`

1. Planet, mode, paper. Planet: WASP-107 b. Mode: NIRCam F322W2. Paper: no readme; folder and zip name only: Murphy 2024.

2. Pipelines. Eureka! only.

3. Eureka! control files. `FinalECFs_Murphy2024/`: `S1_WASP107b_transit_F322W2.ecf`, `S2_...ecf`, `S3_...ecf`. No S4, S5, S6, `.epf`. Version: not found.

4. Products to compare with.

None. The zip is 2.6 KB.

5. Verdict: control files only, Stages 1-3. Compare these with the same-mode files in 10780449 (S3 `bg_hw` 14 and `spec_hw` 9 here, 13 and 5 there).

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[FinalECFs_Murphy2024/S1_WASP107b_transit_F322W2.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8; absent: remove_390hz
[FinalECFs_Murphy2024/S3_WASP107b_transit_F322W2.ecf] ywindow=[5, 64]; xwindow=[15, 1709]; ff_outlier=False; bg_thresh=[5,5]; bg_hw=14; bg_deg=1; p3thresh=7; spec_hw=9; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
```

### 13363863: L 98-59 c, NIRSpec G395H

Folder: `zenodo_13363863_L98-59c_G395H`

1. Planet, mode, paper. Planet: L 98-59 c (file names). Mode: NIRSpec G395H. The control files cover 2.86-3.71 um (42 channels), which is NRS1 [inferred]. The spectra run 2.87-5.07 um (106 rows), so NRS2 is in the spectra but its control files are not found. Paper: no readme; not named.

2. Pipelines. Eureka! only.

3. Eureka! control files. Loose files: `S1_l98_59c.ecf`, `S2_l98_59c.ecf`, `S3_l98_59c.ecf`, `S4_l98_59c.ecf`, `run_eureka.py` (runs Stages 1-4; Stages 5 and 6 are commented out). No S5, S6, `.epf`. One set; which visit it belongs to is not stated. Version: not found.

4. Products to compare with.

- Stage 1-4 products: not found.
- Final spectra: `vis1_eureka_spectrum.csv`, `vis2_eureka_spectrum.csv`; 106 rows each; header `#central_wavelength(um),rp^2/rs^2,rp^2/rs^2 err` (fraction).

5. Verdict: control files only (Stages 1-4 for one detector). Missing: Stage 5 fit settings, NRS2 files, any light curve.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[zenodo_13363863_L98-59c_G395H/S1_l98_59c.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=10.0; bias_correction=None; bias_group=1; bias_smooth_length=330; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=True; bg_y1=16; bg_y2=16; bg_deg=0; bg_method=median; p3thresh=5; bg_disp=False; bg_x1=None; bg_x2=None; masktrace=True; expand_mask=8; absent: remove_390hz
[zenodo_13363863_L98-59c_G395H/S3_l98_59c.ecf] ywindow=[0,32]; xwindow=[605,2045]; dqmask=True; expand=1; ff_outlier=False; bg_thresh=[10,10]; bg_hw=8; bg_deg=0; bg_method=median; p3thresh=10; spec_hw=5; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=60
[zenodo_13363863_L98-59c_G395H/S4_l98_59c.ecf] nspecchan=42; wave_min=2.8627040; wave_max=3.7143560; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=10; box_width=10; maxiters=5; compute_ld=True; absent: mask_columns
```

### 13787956: GJ 1214 b, NIRSpec G395H and MIRI LRS (phase curves)

Folder: `zenodo_13787956_GJ1214b_G395H_MIRI`

1. Planet, mode, paper. Planet: GJ 1214 b (file names). Modes: NIRSpec G395H (NRS1, NRS2) and MIRI LRS. The MIRI Stage 5 fits eclipse and phase terms (`batman_ecl`, `sinusoid_pc`) with a GP. The NIRSpec fits use `batman_tr` with a GP. Paper: no readme; not named.

2. Pipelines. Eureka! only.

3. Eureka! control files. `FinalEurekaResults/NRS1_ECFs/`, `NRS2_ECFs/`, `LRS_ECFs/`: S1-S6 `.ecf` and one `S5_..._fitpar.epf` each; LRS also `dl05_phoenix.txt`. Version: not found.

4. Products to compare with.

- Light curves, Stage 3-5 products: not found.
- Final spectra `FinalEurekaSpectra/`: `nrs1_averaged.csv` (29 rows, 2.77-3.67 um), `nrs1_visit1.csv`, `nrs1_visit2.csv`, `nrs2_averaged.csv` (30 rows, 3.84-5.13 um) and two visits, `miri.csv` (14 rows). Columns `wavelength,width,depth,uncertainty` (NIRSpec; width) and `wavelength,halfwidth,depth,uncertainty` (MIRI); depth is (Rp/Rs)^2 as a fraction. Row counts equal S4 `nspecchan` (29, 30, 14).

5. Verdict: control files only (plus final spectra). One control-file set per detector for two visits; the MIRI product is a phase-curve fit.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[LRS_ECFs/S1_miri.ecf] skip_ipc=True; skip_firstframe=False; skip_lastframe=False; skip_rscd=True; jump_rejection_threshold=8.0; bias_correction=None; remove_390hz=False; grouplevel_bg=False; masktrace=False
[LRS_ECFs/S3_miri.ecf] ywindow=[10, 393]; xwindow=[11, 61]; dqmask=True; ff_outlier=False; bg_thresh=[5,5]; bg_hw=11; bg_thresh=[5,5]; bg_deg=0; p3thresh=5; spec_hw=5; fittype=meddata; window_len=7; median_thresh=5; p5thresh=10; p7thresh=10; absent: bg_method, expand
[LRS_ECFs/S4_miri.ecf] nspecchan=14; wave_min=5.0; wave_max=12.0; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=3.5; box_width=25; maxiters=20; compute_ld=True; absent: mask_columns
[LRS_ECFs/S5_miri.ecf] fit_method=[dynesty]; run_myfuncs=[batman_tr, batman_ecl, sinusoid_pc, expramp, polynomial, ypos, ywidth, GP]; fit_par=./S5_miri_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; use_generate_ld=None; ld_file=./dl05_phoenix.txt; ld_file_white=None; manual_clip=[[None,700], [4220, 4330], [8540, 8650], [12860, 12970], [17180, 17290], [-100,None]]; run_nlive=256; run_bound=multi; run_sample=rwalk; run_tol=0.01; rescale_err=False; absent: run_nsteps, run_nwalkers, run_nburn
[NRS1_ECFs/S1_gj1214b_NIRSpec_nrs1.ecf] skip_superbias=False; jump_rejection_threshold=6.0; bias_correction=smooth; bias_group=1; bias_smooth_length=15; custom_bias=False; grouplevel_bg=True; bg_y1=16; bg_y2=16; bg_deg=0; bg_method=median; p3thresh=3; masktrace=True; expand_mask=8; absent: remove_390hz
[NRS1_ECFs/S3_gj1214b_NIRSpec_nrs1.ecf] ywindow=[0,32]; xwindow=[520,2047]; dqmask=True; ff_outlier=False; bg_thresh=[10,10]; bg_hw=7; bg_deg=0; p3thresh=2.5; spec_hw=5; fittype=meddata; median_thresh=5; window_len=1; p5thresh=10; p7thresh=15; absent: bg_method, expand
[NRS1_ECFs/S4_gj1214b_NIRSpec_nrs1.ecf] nspecchan=29; wave_min=2.759; wave_max=3.69; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=3.5; box_width=20; maxiters=20; compute_ld=True; wave_low=<list of 29 values>; wave_hi=<list of 29 values>; absent: mask_columns
[NRS1_ECFs/S5_gj1214b_NIRSpec_nrs1.ecf] fit_method=[dynesty]; run_myfuncs=[batman_tr, polynomial, ypos, ywidth, GP]; fit_par=./S5_gj1214b_NIRSpec_nrs1_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; manual_clip=[[None,20]]; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; run_nlive=121; run_bound=multi; run_sample=rwalk; run_tol=0.01; rescale_err=False; absent: run_nsteps, run_nwalkers, run_nburn
[NRS2_ECFs/S1_gj1214b_NIRSpec_nrs2.ecf] skip_superbias=False; jump_rejection_threshold=6.0; bias_correction=smooth; bias_group=1; bias_smooth_length=15; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=True; bg_y1=16; bg_y2=16; bg_deg=0; bg_method=median; p3thresh=3; masktrace=True; expand_mask=8; absent: remove_390hz
[NRS2_ECFs/S3_gj1214b_NIRSpec_nrs2.ecf] ywindow=[0,32]; xwindow=[5,2047]; dqmask=True; ff_outlier=False; bg_thresh=[10,10]; bg_hw=7; bg_deg=0; p3thresh=2.5; spec_hw=5; fittype=meddata; median_thresh=5; window_len=1; p5thresh=10; p7thresh=15; absent: bg_method, expand
[NRS2_ECFs/S4_gj1214b_NIRSpec_nrs2.ecf] nspecchan=30; wave_min=3.82; wave_max=5.16; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=3.5; box_width=20; maxiters=20; compute_ld=True; wave_low=<list of 30 values>; wave_hi=<list of 30 values>; absent: mask_columns
[NRS2_ECFs/S5_gj1214b_NIRSpec_nrs2.ecf] rescale_err=False; fit_method=[dynesty]; run_myfuncs=[batman_tr, polynomial, ypos, ywidth, GP]; fit_par=./S5_gj1214b_NIRSpec_nrs2_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; manual_clip=[[None,20]]; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; run_nlive=121; run_bound=multi; run_sample=rwalk; run_tol=0.01; absent: run_nsteps, run_nwalkers, run_nburn
```

### 14193061: WASP-17 b, NIRISS SOSS

Folder: `zenodo_14193061_WASP-17b_SOSS`

1. Planet, mode, paper. Planet: WASP-17 b. Mode: NIRISS SOSS, orders 1 and 2. Paper: the Ahsoka README names Louie et al. (2025).

2. Pipelines. Ahsoka (Stages 1-3, outputs fed to Eureka!), Eureka! (Stages 4-6), transitspectroscopy, exoTEDRF / supreme-SPOON (in the file header: "Pipeline: supreme-SPOON").

3. Eureka! control files. `Eureka_Control_Files/Spectroscopic_Fits/` and `WhiteLightCurve_Fits/`: S4, S5, S6 `.ecf` and `S5_fit_par_*.epf`, each for `nirissO1` and `nirissO2`. No S1, S2, S3 files, because Stages 1-3 were run in Ahsoka. Version: not found.

4. Products to compare with.

- Stage 3 spectra (Ahsoka output): `Ahsoka_Stage3_Outputs/S3_wasp17_230320_nirissO1_SpecData.h5` (35 MB) and `..O2..` (12 MB).
- Stage 4 light curves, Stage 5 tables: not found.
- Spectra: `Ahsoka_Transmission_Spectra/wasp17b_visit101_transit_SOSSorder1_LDfitPixelLevel_Ahsoka.txt` (2021 rows) and order 2 (705 rows); R=100 versions (119 and 32 rows). Columns `wavelength_microns, wave_halfWidth, rp2_ppm, rp2_averageerror_ppm` (ppm). `Data_reduction_Transitspectroscopy/*.txt` (4 columns, no header; 2037 and 700 pixel rows, 118 and 36 R=100 rows). `Data_reduction_exoTEDRF_supreme-SPOON/..._pixel.csv` (2605 rows; columns `wave, wave_err, dppm, dppm_err, order`, microns and ppm).

5. Verdict: control files only, Stages 4-6. Stages 1-3 are not Eureka!, so this is not a Eureka! baseline for the whole reduction.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[Spectroscopic_Fits/S4_wasp17_230320_nirissO1.ecf] nspecchan=None; wave_min=0.83; wave_max=2.81; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=5; box_width=10; maxiters=5; compute_ld=True; absent: mask_columns
[Spectroscopic_Fits/S4_wasp17_230320_nirissO2.ecf] nspecchan=None; wave_min=0.63; wave_max=1.26; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=5; box_width=10; maxiters=5; compute_ld=True; absent: mask_columns
[Spectroscopic_Fits/S5_wasp17_230320_nirissO1.ecf] rescale_err=False; fit_par=./S5_fit_par_wasp17_230320_nirissO1.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial]; manual_clip=None; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=True; run_nsteps=1000; run_nwalkers=200; run_nburn=500; run_nlive=1024; run_bound='multi'; run_sample='auto'; run_tol=0.1; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
[Spectroscopic_Fits/S5_wasp17_230320_nirissO2.ecf] rescale_err=False; fit_par=./S5_fit_par_wasp17_230320_nirissO2.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial]; manual_clip=None; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=True; run_nsteps=1000; run_nwalkers=200; run_nburn=500; run_nlive=1024; run_bound='multi'; run_sample='auto'; run_tol=0.1; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
[WhiteLightCurve_Fits/S4_wasp17_230320_nirissO1.ecf] nspecchan=1; wave_min=0.83; wave_max=2.81; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=5; box_width=10; maxiters=5; compute_ld=True; absent: mask_columns
[WhiteLightCurve_Fits/S4_wasp17_230320_nirissO2.ecf] nspecchan=1; wave_min=0.63; wave_max=1.26; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=5; box_width=10; maxiters=5; compute_ld=True; absent: mask_columns
[WhiteLightCurve_Fits/S5_wasp17_230320_nirissO1.ecf] rescale_err=False; fit_par=./S5_fit_par_wasp17_230320_nirissO1.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial]; manual_clip=None; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=True; run_nsteps=1000; run_nwalkers=200; run_nburn=500; run_nlive=1024; run_bound='multi'; run_sample='auto'; run_tol=0.1; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
[WhiteLightCurve_Fits/S5_wasp17_230320_nirissO2.ecf] rescale_err=False; fit_par=./S5_fit_par_wasp17_230320_nirissO2.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial]; manual_clip=None; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=True; run_nsteps=1000; run_nwalkers=200; run_nburn=500; run_nlive=1024; run_bound='multi'; run_sample='auto'; run_tol=0.1; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
```

### 17295045: WASP-39 b, NIRSpec PRISM

Folder: `zenodo_17295045_WASP-39b_PRISM_Schleich2025`

1. Planet, mode, paper. Planet: WASP-39 b. Mode: NIRSpec PRISM (file names; S4 `wave_max=5.3`). Paper: `context.txt` says "Appendix C of the paper" describes the parameter files and names no paper; folder name only: Schleich 2025. `context.txt` also describes retrieval folders (TauREx) that are not in this record's eight zips.

2. Pipelines. Eureka! only. TauREx is named for the retrieval (not in the record).

3. Eureka! control files. `control_files_Stage1..5/` and `eureka_auxiliary/eureka_parfiles/`: S1, S2, S3, S4, S5 `.ecf`, `S5_fit_par_wasp39b_nirspec_prism.epf`, S6 `.ecf` (inside `eureka-data-products_Stage6/`). The Stage 1-5 files in the zips have the same sizes as the loose copies. Also `run_eureka.py` (Stage 6 only is uncommented) and the three logs. Version: not found. The logs list CRDS reference-file numbers (for example superbias 0299) but no software version.

4. Products to compare with.

- Stage 1: `eureka-data-products_Stage1.zip` (4.8 GB): four `S1_seg00N_BiasScaleFactor.ecsv`, 8 fits files, log, Meta_Save.
- Stage 2: `..._Stage2.zip`: four `jw01366004001_04101_00001-seg00N_nrs1_calints.fits` (up to 2.4 GB each), log.
- Stage 3: `..._Stage3.zip`: `S3_..._ap6_bg9_FluxData_seg0000.h5` (6 GB) and `SpecData.h5` (190 MB), 27 figures, log.
- Stage 4: `..._Stage4.zip`: `S4_..._LCData.h5` (108 MB), `SpecData.h5`, 295 figures, log.
- Stage 5: `..._Stage5.zip` (2.8 GB): per channel (293) `S5_emcee_fitparams_chNNN.csv`, `S5_emcee_lsq_fitparams_chNNN.csv`, `S5_emcee_samples_chNNN.h5` (chains), `Table_Save_chNNN.txt` (model, residuals), plus white-light equivalents. The Stage 5 run is `run2` (2024-04-29), the Stage 3 and 4 runs are `run1` (2024-02-27).
- Final spectrum: `eureka-data-products_Stage6/.../ap6_bg9/S6_wasp39b_nirspec_prism_ap6_bg9_rp^2_Table_Save.txt`: ECSV, columns `wavelength`, `bin_width`, `rp^2_value`, `rp^2_errorneg`, `rp^2_errorpos`; (Rp/Rs)^2 as a fraction; wavelength unit not written (microns by value). 293 rows, 2.24-5.30 um, equal to the 293 Stage 5 channels.
- Auxiliary: `nirspec_SUB512_mask.dat` (extra Stage 1 pixel mask) and `wasp39b_nirspec_prism_ap6_bg9_flagged_idxs.dat` (detector columns that the Stage 4 test flagged, excluded from the white light curve and the binning).

5. Verdict: full Eureka! recipe with products, for every stage. Its caveat: the files carry keys that are not stock Eureka! (`find_instr`, `clip_white` and `sigma_whitelc` carry a comment that marks them as local additions; `whitelc_mask` is unmarked and not checked against stock). The record holds no modified source, only `run_eureka.py` that imports `eureka`. Which Eureka! build reads those keys is not found. The extra column mask and pixel mask are in the auxiliary folder.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[control_files_Stage1/S1_wasp39b_nirspec_prism.ecf] skip_ipc=True; skip_superbias=False; skip_refpix=True; skip_persistence=True; skip_gain_scale=True; jump_rejection_threshold=10.0; bias_correction=None; bias_group=1; bias_smooth_length=820; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=True; bg_y1=5; bg_y2=23; bg_deg=2; p3thresh=5; bg_disp=False; bg_x1=None; bg_x2=None; masktrace=False; expand_mask=8; absent: remove_390hz
[control_files_Stage3/S3_wasp39b_nirspec_prism.ecf] ywindow=[1,32]; xwindow=[160,512]; dqmask=True; ff_outlier=True; bg_thresh=[5,5]; bg_hw=9; bg_deg=2; p3thresh=5; spec_hw=6; fittype=meddata; median_thresh=3; window_len=3; p5thresh=10; p7thresh=60; absent: bg_method, expand
[control_files_Stage4/S4_wasp39b_nirspec_prism.ecf] nspecchan=None; wave_min=None; wave_max=5.3; correctDrift=False; clip_unbinned=True; clip_binned=False; sigma=5; box_width=100; maxiters=10; clip_white=True; sigma_whitelc=3; whitelc_mask=[194, 209, 235, 283, 286]; compute_ld=True; absent: mask_columns
[control_files_Stage5/S5_wasp39b_nirspec_prism.ecf] rescale_err=False; fit_par=./S5_fit_par_wasp39b_nirspec_prism.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial]; manual_clip=None; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=True; run_nsteps=5000; run_nwalkers=20; run_nburn=500; run_nlive=200; run_bound='single'; run_sample='auto'; run_tol=0.5; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
```

### 20089901: HD 209458 b, MIRI LRS

Folder: `zenodo_20089901_HD209458b_MIRI_ChubbGrant`

1. Planet, mode, paper. Planet: HD 209458 b. Mode: MIRI LRS. Paper: the readmes name Chubb and Grant et al. 2026 ("Magnesium Silicate Clouds ... Rule-Based Tree-Structured Data Reduction").

2. Pipelines. ExoTiC-MIRI (ExoTiC family, tree-structured reduction), ARCiS and PICASO/Virga for retrievals. No Eureka!.

3. Eureka! control files. None. Not applicable.

4. Products to compare with.

- `hd209_ExoTiC_tree_four_leaf_spectra.txt`: wavelength um, then four leaf spectra with errors, (Rp/Rs)^2 (readme).
- `transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc` (33 MB): classic NetCDF (first bytes `CDF\x02`); not opened here (my HDF5 reader refuses it); contents per the readme: spectroscopic light curves and fitted spectrum.

5. Verdict: no Eureka!.

6. Settings: no control file, so not found.

### 20419021: KELT-7 b, NIRISS SOSS (and HST UVIS)

Folder: `zenodo_20419021_KELT-7b_SOSS`

1. Planet, mode, paper. Planet: KELT-7 b. Mode: NIRISS SOSS (file names; S3 `orders [1]`). Paper: `ReadMe.md` names none (it only gives the column order). This is a different record from 17092001 (the other KELT-7 b record, already documented).

2. Pipelines. Eureka! and FIREFLy (NIRISS), FIREFLy for the HST UVIS part. There is also `Free_retrieval_posterior.pdf` (11 MB).

3. Eureka! control files. Loose files: S1, S2, S3, S4, S5 `.ecf` and `S5_fit_par_kelt7b.epf`. No S6. Version: not found. The S4 file is in its white-light state: `nspecchan 1 #95` (the `95` is in the comment). The spectrum has 238 rows, so the spectroscopic S4 and S5 settings are not stored. The S5 `.epf` fixes everything except `rp`, `c0`, `c1`, `scatter_mult`.

4. Products to compare with.

- Light curves, Stage 3-5 tables: not found.
- Spectrum: `KELT-7 b_NIRISS_Eureka.dat`: 238 rows, 0.86-2.82 um; columns (readme): wavelength center um, half-width um, (Rp/Rs)^2 (unitless), uncertainty (unitless).

5. Verdict: control files only (plus a spectrum). The spectroscopic Stage 4 and 5 settings are not in the record.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[zenodo_20419021_KELT-7b_SOSS/S1_kelt7b.ecf] skip_superbias=False; jump_rejection_threshold=4.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=16; bg_y2=16; bg_deg=0; bg_method=median; p3thresh=5; bg_row_by_row=False; bg_x1=None; bg_x2=None; masktrace=False; expand_mask=8; absent: remove_390hz
[zenodo_20419021_KELT-7b_SOSS/S3_kelt7b.ecf] ywindow=[1,96]; xwindow=[6,2043]; orders=[1]; dqmask=True; expand=1; ff_outlier=False; bg_thresh=[5,5]; bg_hw=20; bg_deg=0; bg_method=median; p3thresh=25; spec_hw=18; fittype=meddata; median_thresh=5; window_len=5; p5thresh=10; p7thresh=7
[zenodo_20419021_KELT-7b_SOSS/S4_kelt7b.ecf] nspecchan=1; wave_min=0.9; wave_max=2.8; correctDrift=False; clip_unbinned=True; clip_binned=True; sigma_unbinned=15; sigma_binned=3; box_width=15; maxiters=5; compute_ld=exotic-ld; absent: sigma, mask_columns
[zenodo_20419021_KELT-7b_SOSS/S5_kelt7b.ecf] manual_clip=None; fit_par=./S5_fit_par_kelt7b.epf; fit_method=[emcee]; run_myfuncs=[batman_tr,polynomial]; use_generate_ld=exotic-ld; ld_file=None; ld_file_white=None; lsq_first=False; run_nsteps=2000; run_nwalkers=250; run_nburn=500; run_nlive=100; run_bound='multi'; run_sample='auto'; run_tol=0.1; tune=3000; draws=1500; chains=3; target_accept=0.85; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
```

### 22896242: HD 209458 b, NIRCam

Folder: `zenodo_22896242_HD209458b_NIRCam`

1. Planet, mode, paper. Planet: HD 209458 b. Modes: NIRCam LW grism. The light-curve file names say `f332w2` and `f444w`. The F332W2 file spans 2.435-4.018 um, so it is F322W2 with a typo in the name [inferred]. Paper: no readme; not named.

2. Pipelines. Eureka! (file names `..._Eureka_spectroscopic_light_curves.h5`). The spectrum file name has `EurHarm`, which I cannot expand from the record.

3. Eureka! control files. None. Not applicable.

4. Products to compare with.

- `Zenodo_upload/light curves/HD209_f444w_Eureka_spectroscopic_light_curves.h5`: `data` [20, 7107], `err`, `nan_mask`, `time`, `wavelength`, `wave_low`, `wave_hi`, `wave_mid`. The F322W2 file has `flux`, `err`, `nan_mask` [25, 9473] and the same wavelength keys. No units written.
- `Zenodo_upload/transmission spectra/HD209_JWST_NRC_EurHarm_MornEveSpec.txt`: 45 rows, 2.435-5.026 um; columns `wl(um) wl_err(um) spec(%) spec_err(%) morn(%) morn_err(%) eve(%) eve_err(%)`.

5. Verdict: spectra only. The light curves are a comparison target; there is no recipe.

6. Settings: no control file, so not found.

### 25105532: WASP-80 b, NIRCam F322W2, F444W and MIRI LRS

Folder: `zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf`

1. Planet, mode, paper. Planet: WASP-80 b. Modes: NIRCam F322W2, NIRCam F444W (with spots), MIRI LRS. Paper: no readme; not named. A comment in the F444W S2 file records an old and a new jwst and CRDS version (jwst 1.8.3 worked, 1.10.2 crashed).

2. Pipelines. Eureka! only.

3. Eureka! control files. `final_EurekaResults/F322W2_ECFs/`, `F444W_ECFs/`, `LRS_ECFs/`: S1-S6 `.ecf` and one `S5_*_fitpar.epf` each; `F444W_ECFs/broadband/` (S4, a short-wave S5 and a `LW+SW` `.epf`) and `LRS_ECFs/broadband/` (S4, S5, `.epf`); LD tables. Stage 5 uses `fleck_tr` (spots) for F444W and LRS. Version: not found (only the jwst note above).

4. Products to compare with.

- Stage 1-5 products, light curves: not found.
- Final spectra `EurekaSpectra/`: `Bell_WASP80b_F322W2_dl015_Bell_v2.dat` (100 rows, 2.46-3.94 um), `Bell_WASP80b_F444W_dl015_Bell_v2.dat` (77 rows), `Bell_WASP80b_LRS_spot.txt` (28 rows, 5.13-11.88 um). Columns `wavelength bin_width depth error`; depth is a fraction. Row counts equal S4 `nspecchan`.

5. Verdict: control files only (plus final spectra). Differs from the survey recipe: spot model, `dynesty`, per-mode `mask_columns`.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[F322W2_ECFs/S1_WASP80b_transit_F322W2.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; absent: grouplevel_bg, bias_correction, remove_390hz
[F322W2_ECFs/S3_WASP80b_transit_F322W2.ecf] ywindow=[5, 64]; xwindow=[15, 1709]; bg_hw=14; bg_thresh=[5,5]; bg_deg=1; p3thresh=7; spec_hw=9; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
[F322W2_ECFs/S4_WASP80b_transit_F322W2.ecf] nspecchan=100; wave_min=2.45; wave_max=3.95; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[674, 684, 751, 752, 753, 759, 1101, 1328, 1490, 1491, 1523, 1524, 1525]; compute_ld=False
[F322W2_ECFs/S5_WASP80b_transit_F322W2.ecf] fit_method=[dynesty]; run_myfuncs=[batman_tr, polynomial, ypos, ywidth]; fit_par=./S5_WASP80b_transit_F322W2_Arnold_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; use_generate_ld=None; ld_file=<path>/F322W2_PolyShiftedOnlyq1_MPS2_Kipping2013_1p5.txt; ld_file_white=None; manual_clip=[[None,100]]; run_nlive=121; run_bound='multi'; run_sample='rwalk'; run_tol=0.01; absent: run_nsteps, run_nwalkers, run_nburn
[broadband/S4_WASP80b_transit_LW_F444W.ecf] nspecchan=1; wave_min=3.89; wave_max=5.045; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[738,  739,  743,  751,  752,  754,  759,  763,  773,  776,  814, 824,  895, 908,  972, 1121, 1130, 1149, 1155, 1175, 1213, 1277, 1295, 1305, 1336, 1339, 1458, 1524, 1534, 1613, 1761, 1766, 1767, 1857, 1859, 1893, 1952, 1991, 1999]; compute_ld=False
[broadband/S5_WASP80b_transit_SW_F444W.ecf] fit_par=./S5_WASP80b_transit_LW+SW_F444W_fitpar_LUpriors.epf; fit_method=[lsq,dynesty]; run_myfuncs=[fleck_tr, polynomial, xpos, ypos, xwidth, ywidth]; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; use_generate_ld=None; ld_file=None; ld_file_white=None; manual_clip=[[None, 150], [-75,None],]; run_nlive='min'; run_bound='multi'; run_sample='rwalk'; run_tol=0.01; absent: run_nsteps, run_nwalkers, run_nburn
[F444W_ECFs/S1_WASP80b_transit_LW_F444W.ecf] skip_ipc=True; skip_superbias=False; skip_persistence=True; jump_rejection_threshold=6.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; grouplevel_bg=False; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8; absent: remove_390hz
[F444W_ECFs/S3_WASP80b_transit_LW_F444W.ecf] ywindow=[5, 64]; xwindow=[738, 2000]; ff_outlier=False; bg_thresh=[5,5]; bg_hw=15; bg_deg=1; p3thresh=7; spec_hw=5; fittype=meddata; median_thresh=5; window_len=13; p5thresh=10; p7thresh=10; absent: bg_method, dqmask, expand
[F444W_ECFs/S4_WASP80b_transit_LW_F444W.ecf] nspecchan=77; wave_min=3.89; wave_max=5.045; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=4; box_width=20; maxiters=20; mask_columns=[738,  739,  743,  751,  752,  754,  759,  763,  773,  776,  814, 824,  895, 908,  972, 1121, 1130, 1149, 1155, 1175, 1213, 1277, 1295, 1305, 1336, 1339, 1458, 1524, 1534, 1613, 1761, 1766, 1767, 1857, 1859, 1893, 1952, 1991, 1999]; compute_ld=False
[F444W_ECFs/S5_WASP80b_transit_LW_F444W.ecf] fit_method=[dynesty]; run_myfuncs=[fleck_tr, polynomial, ypos, ywidth]; fit_par=./S5_WASP80b_transit_F444W_Arnold_withSpots_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; use_generate_ld=None; ld_file=<path>/F444W_PolyShiftedOnlyq1_MPS2_Kipping2013_1p5.txt; ld_file_white=None; manual_clip=[[None,75],[-75,None]]; run_nlive=121; run_bound='multi'; run_sample='rwalk'; run_tol=0.01; absent: run_nsteps, run_nwalkers, run_nburn
[broadband/S4_wasp80b_transit.ecf] nspecchan=1; wave_min=5; wave_max=12; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=6; box_width=401; maxiters=20; mask_columns=[389, 352, 193, 130, 127, 122, 120, 114, 112, 111]; compute_ld=True
[broadband/S5_wasp80b_transit.ecf] fit_method=[dynesty]; run_myfuncs=[fleck_tr, polynomial, expramp, ypos, ywidth]; fit_par=./S5_wasp80b_transit_white_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; use_generate_ld=None; ld_file_white=None; manual_clip=[[None,800]]; tune=10000; draws=1500; chains=3; target_accept=0.85; run_nlive='min'; run_bound=multi; run_sample=rwalk; run_tol=0.01; absent: run_nsteps, run_nwalkers, run_nburn
[LRS_ECFs/S1_wasp80b_transit.ecf] skip_ipc=True; skip_firstframe=False; skip_lastframe=False; skip_rscd=True; jump_rejection_threshold=7.0; bias_correction=None; bias_group=1; bias_smooth_length=201; custom_bias=False; superbias_file=/path/to/custom/superbias/fits/file; remove_390hz=True; grouplevel_bg=True; bg_y1=6; bg_y2=26; bg_deg=0; p3thresh=5; masktrace=False; expand_mask=8
[LRS_ECFs/S3_wasp80b_transit.ecf] ywindow=[10, 393]; xwindow=[11, 61]; dqmask=True; ff_outlier=False; bg_thresh=[5,5]; bg_hw=9; bg_thresh=[5,5]; bg_deg=0; p3thresh=5; spec_hw=3; fittype=meddata; window_len=7; median_thresh=5; p5thresh=10; p7thresh=10; absent: bg_method, expand
[LRS_ECFs/S4_wasp80b_transit.ecf] nspecchan=28; wave_min=5; wave_max=12; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=6; box_width=400; maxiters=20; mask_columns=[389, 352, 193, 130, 127, 122, 120, 114, 112, 111]; compute_ld=True
[LRS_ECFs/S5_wasp80b_transit.ecf] fit_method=[dynesty]; run_myfuncs=[fleck_tr, polynomial, expramp, ypos, ywidth, GP]; fit_par=./S5_wasp80b_transit_white_fitpar.epf; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'; use_generate_ld=None; ld_file=<path>/LRS_PolyShiftedOnlyq1_MPS2_Kipping2013_dl025.txt; ld_file_white=None; manual_clip=[[None,800]]; run_nlive='min'; run_bound=multi; run_sample=rwalk; run_tol=0.01; absent: run_nsteps, run_nwalkers, run_nburn
```

### 7388032: WASP-39 b, NIRSpec PRISM (ERS)

Folder: `zenodo_7388032_WASP-39b_PRISM_ERS`

1. Planet, mode, paper. Planet: WASP-39 b. Mode: NIRSpec PRISM (folder name; the Eureka! spectrum runs to 5.47 um). Paper: no readme; not named.

2. Pipelines. Eureka!, Tiberius, FIREFLy, tshirt.

3. Eureka! control files. None. Not applicable.

4. Products to compare with.

- `transit_spectra/Eureka_transit_spec.h5`: `wavelength` [116], `transit_depth` [116], `transit_depth_uncertainty` [116]; depth is a fraction by value (0.02); units are not written in the file.
- `normalized_specphot/Eureka_normalized_specphot.h5`: one dataset `specphot` [481, 21500] (axes not labelled). Same for Tiberius, firefly, tshirt.
- `best_fit_model/best_fit_model.h5`, `limb_asymmetry/limb_asymmetry_spectrum.h5`.
- Stage 1-5 products and fit tables: not found.

5. Verdict: spectra only. The Eureka! spectrum and normalized light curves are a comparison target; no settings.

6. Settings: no control file, so not found.

### 7709712: WASP-39 b, NIRISS SOSS (ERS)

Folder: `zenodo_7709712_WASP-39b_SOSS_ERS`

1. Planet, mode, paper. Planet: WASP-39 b. Mode: NIRISS SOSS (orders 1 and 2). Paper: the readmes name no paper.

2. Pipelines. nirHiss, supreme-SPOON (exoTEDRF's earlier name), transitspectroscopy, iraclis, NAMELESS, FIREFLy. No Eureka!.

3. Eureka! control files. None. Not applicable.

4. Products to compare with.

`3_LIGHT_CURVES` (white, nirHiss spectroscopic), `4_TRANSMISSION_SPECTRA` (25 `.h5` files; datasets `wavelength_order_N`, `wavelength_err_order_N`, `transit_depth_order_N` (values near 21000, so ppm by value), `transit_depth_err_order_N`, `quality_flags_order_N`; the units attribute is not found), a reduction notebook for nirHiss.

5. Verdict: no Eureka!.

6. Settings: no control file, so not found.

### 8360121: WASP-17 b, MIRI LRS

Folder: `zenodo_8360121_WASP-17b_MIRI`

1. Planet, mode, paper. Planet: WASP-17 b. Mode: MIRI LRS. Paper: the README names Grant et al. (2023).

2. Pipelines. Eureka! and ExoTiC-MIRI (two zips).

3. Eureka! control files. `Eureka!/Eureka_Control_Files/`: S1, S2, S3, S4, S5 `.ecf` and `S5_fit_par_wasp17_miri_transit.epf`. No S6. S4 gives only the 56-channel binning; the 28 and 14 channel runs have no S4 files. Version: not found.

4. Products to compare with.

- Light curves (arrays), Stage 3 spectra: not found; only figures (`.png`).
- Stage 5 tables: `Eureka_{14,28,56}channels_emcee_fits_plots/S5_emcee_fitparams_chNN.csv` (columns `Parameter, Mean, -1sigma, +1sigma, 16th, 50th, 84th`) and `Eureka_WLC_emcee_fits_plots/S5_emcee_fitparams_white.csv`. Chains: not found.
- Final spectra: `WASP-17b_miri_lrs_eureka_{0125bins_56channels,025bins_28channels,05bins_14channels}.nc` (HDF5; datasets `central_wavelength` microns, `bin_half_width` microns, `transit_depth` (rp/rs)^2, `transit_depth_error` 1-sigma).

5. Verdict: control files only (plus Stage 5 fit tables and spectra). A replica can be checked at Stage 5 and 6 but not at Stage 3 or 4.

6. Settings as written (Stages 1, 3, 4, 5; each line is one file):

```
[Eureka_Control_Files/S1_wasp17_miri_transit.ecf] skip_ipc=True; skip_firstframe=True; skip_lastframe=True; skip_rscd=True; bg_y1=21; bg_y2=53; bg_deg=1; jump_rejection_threshold=15.0; grouplevel_bg=True; bg_hw=10; bg_deg=0; p3thresh=5; absent: bias_correction, remove_390hz
[Eureka_Control_Files/S3_wasp17_miri_transit.ecf] ywindow=[140, 393]; xwindow=[13, 64]; dqmask=True; bg_hw=10; bg_thresh=[6,6]; bg_deg=1; p3thresh=3; spec_hw=4; fittype=meddata; median_thresh=5; window_len=1; p5thresh=10; p7thresh=10; absent: bg_method, expand
[Eureka_Control_Files/S4_wasp17_miri_transit.ecf] nspecchan=56; wave_min=5.; wave_max=12.; correctDrift=False; clip_unbinned=False; clip_binned=True; sigma=5; box_width=10; maxiters=5; compute_ld=False; absent: mask_columns
[Eureka_Control_Files/S5_wasp17_miri_transit.ecf] rescale_err=False; fit_par=./S5_fit_par_wasp17_miri_transit.epf; fit_method=[emcee]; run_myfuncs=[batman_tr, polynomial, expramp, ypos, ywidth]; manual_clip=[[0,65]]; use_generate_ld=None; ld_file=None; ld_file_white=None; lsq_first=False; run_nsteps=3000; run_nwalkers=200; run_nburn=1500; run_nlive=1024; run_bound='multi'; run_sample='auto'; run_tol=0.1; kernel_inputs=['time']; kernel_class=['Matern32']; GP_package='celerite'
```

### Summary table

| record | planet | mode | Eureka! stages with control files | products to compare with | verdict |
| --- | --- | --- | --- | --- | --- |
| 10055845 | WASP-39b | MIRI LRS | S1,S2,S3,S4,S5,S6 + S5 .epf (one set) | Eureka! white and spectroscopic LC (.h5), spectrum (.h5), background arrays | full Eureka! recipe with products (no Stage 3 spectra, no chains) |
| 10525170 | WASP-43b | MIRI LRS (phase curve) | S1-S6 + 2 S5 .epf (folder `Eureka_v1`), white S4/S5 extra | Eureka v1/v2 binned LC (.h5), planet spectra (.h5) | full Eureka! recipe with products (v1 only; phase curve, not a transit) |
| 10572758 | GJ 341 b | NIRCam F444W | S1-S6 + 2 S5 .epf (visit 1 only) | Stage 3 spectra (3 visits), Stage 5 white tables, Stage 6 spectroscopic LC, spectra | full Eureka! recipe with products (visit 1 control files only) |
| 10779292 | GJ 3470 b | NIRCam F322W2, F444W (+F210M SW photometry) | S1-S6 + S5 .epf (F322W2, F444W); S1-S4 (F210M) | none | control files only |
| 10780449 | WASP-107 b | NIRCam F322W2, F444W; MIRI LRS | S1-S6 + S5 .epf, per mode | final spectra (txt) per mode; no light curves | control files only (plus final spectra) |
| 11459715 | HD 189733 b | NIRCam F322W2, F444W | none | final spectrum (txt), white LC (txt), models | spectra only; pipeline not stated |
| 12765422 | WASP-107 b | NIRCam F322W2 | S1, S2, S3 only | none | control files only (Stages 1-3) |
| 13363863 | L 98-59 c | NIRSpec G395H (NRS1 only in the control files) | S1,S2,S3,S4 + run_eureka.py | spectra csv for 2 visits | control files only (Stages 1-4, NRS1) |
| 13787956 | GJ 1214 b | NIRSpec G395H (NRS1, NRS2); MIRI LRS | S1-S6 + S5 .epf per detector and for LRS | final spectra (csv) | control files only (plus final spectra) |
| 14193061 | WASP-17 b | NIRISS SOSS (orders 1, 2) | S4,S5,S6 + S5 .epf, orders 1 and 2 (Stages 1-3 are Ahsoka) | Ahsoka Stage 3 spectra (.h5), 4 Ahsoka spectra, transitspectroscopy and supreme-SPOON spectra | control files only (Stages 4-6); Stages 1-3 are not Eureka! |
| 17295045 | WASP-39 b | NIRSpec PRISM | S1,S2,S3,S4,S5,S6 + S5 .epf (one set) | Stage 1-6 outputs, logs, flagged-column list; chains | full Eureka! recipe with products |
| 20089901 | HD 209458 b | MIRI LRS | none | ExoTiC-MIRI spectrum and LC (.nc), leaf spectra (txt), ARCiS/PICASO outputs | no Eureka! |
| 20419021 | KELT-7 b | NIRISS SOSS (order 1) | S1,S2,S3,S4,S5 + S5 .epf (no S6) | Eureka and FIREFLy spectra (dat) | control files only (plus spectra; spectroscopic S4 state not saved) |
| 22896242 | HD 209458 b | NIRCam F322W2, F444W | none | Eureka spectroscopic LC (.h5), morning/evening spectrum (txt) | spectra only (Eureka! light curves, no control files) |
| 25105532 | WASP-80 b | NIRCam F322W2, F444W; MIRI LRS | S1-S6 + S5 .epf per mode (+ broadband S4/S5) | final spectra (dat, txt), LD tables | control files only (plus final spectra) |
| 7388032 | WASP-39 b | NIRSpec PRISM | none | Eureka, Tiberius, FIREFLy, tshirt spectra and normalized spectrophotometry (.h5) | spectra only |
| 7709712 | WASP-39 b | NIRISS SOSS | none | light curves, spectra of six other pipelines | no Eureka! |
| 8360121 | WASP-17 b | MIRI LRS | S1-S5 + S5 .epf (no S6) | Stage 5 fit tables (csv), final spectra (.nc, 3 binnings) | control files only (plus Stage 5 fit tables and spectra) |

## Public Eureka! control files

Copied unchanged, control files only (`.ecf`, `.epf`), with each repository's README and MIT licence.

| Folder | Source | Commit | What it is |
| --- | --- | --- | --- |
| `TTV_JWST_paper/` | https://github.com/bluecloud135/TTV_JWST_paper | e628cc3978b3c237932b3e0a7b890768a285554e | Eureka! Stage 1-5 files for the white light curves of 37 systems (a transit-timing study); no spectroscopic fits |
| `ERS_NIRCam/` | https://github.com/meganmansfield/ERS_NIRCam | 5c94c42efa634a8fe07ae6cf1ba66bf60ffa7035 | The Eureka! reduction of WASP-39b NIRCam F322W2 (program 1366) of Ahrer et al. 2023, Stages 1-6 |

`compare_settings.py` prints their Stage 1 and Stage 3 settings by mode beside this survey's templates
(`compare_settings.log`).

### Control files from Zenodo records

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

`docs/records/published_records.md` lists every public reduction record found for each mode, on disk or not,
with what each holds; `zenodo_search/search.py` and `describe.py` are the queries behind it.

### The other downloaded records, and the baseline of each mode

`docs/records/published_records.md` lists 18 more records: per record, the pipelines, the Eureka! stages with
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
