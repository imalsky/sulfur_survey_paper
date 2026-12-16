# Public reduction records, by mode

- The search for full public reductions that a survey mode can be matched against, made on 2026-12-15.
- Method: `search.py` (DataCite queries on "Eureka control files", each survey planet, each mode), the Zenodo
  ids named in the saved papers, and each record's page for its file list.
- A full recipe needs four things: (A) the visit is a survey visit, (B) the reduction uses Eureka!, (C) control
  files with the fit priors, (D) stage products for a stage-by-stage match. Each row says which it has.
- For a record not on disk, only its page was read: the contents of an archive are unknown until it is
  on disk.
- Zenodo ids come in pairs (all versions, one version). The id given is the one whose page lists the files.

## What each mode has

| Mode | Baseline record (on disk) | A | B | C | D | Gap |
|---|---|---|---|---|---|---|
| G395H | 14779026, WASP-15b | yes | yes | yes | yes | none |
| G395M | 14503925, WASP-166b | yes | yes | yes | spectra only | no light curves; Stage 1 is the archive's own |
| PRISM | 17295045, WASP-39b | yes | yes | yes | Stages 1-6, two masks | none; 7388032 holds the ERS light curves and spectra |
| NIRCam F322W2, F444W | 25105532, WASP-80b | yes | yes | yes | spectra only | light curves exist for HD 209458b (22896242, no control files) and WASP-39b (10161743) |
| MIRI LRS | 10055845, WASP-39b | yes | yes | yes | light curves and spectra of three pipelines | this is the reduction with the unexplained drop past 10 um; 25105532 has a second set of control files (WASP-80b) |
| NIRISS SOSS | 20419021, KELT-7b | no | yes | yes | spectra only | not a survey planet; 7709712 (WASP-39b) has light curves and spectra of several pipelines, with a nirHiss notebook and no Eureka! files |

## Records not on disk

| Record | Paper, planet | Mode | A | B | C | D | Size |
|---|---|---|---|---|---|---|---|
| 10002089 | May et al. 2023, GJ 1132b | G395H | no | yes | yes | Stage 3 output | 2.2 GB |
| 14735689 | Schmidt et al. 2025, K2-18b | G395H, SOSS | no | yes (G395H) | yes (G395H) | Stage 3 output; SOSS spectra | 448 MB |

Found and not opened: 24296970 (GEMS PRISM light curves and spectra, no control files in its description),
7101283 (ERS NIRCam, no control files in its description), 13146949 and 11168833 (eclipse sets), and the COMPASS
G395H records 14720056, 13136894, 18747984, 15742733, 14841601, 19957166 and 10658637.

## On disk already

- Each record is in `data/published_spectra/raw/zenodo_<record>_<name>/`, with its archives tested and unpacked
  in `unpacked/` (contents read on 2026-12-15). The first group came earlier: 8264964, 10161743, 14503925,
  14779026, 15097695, 15430203, 17065171, 17092001, 18682265, 18864528, 23244472 (`docs/records/public_control_files_source.md` says what each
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

## Not found

- No record for HAT-P-12b, TOI-1130b, Kepler-12b, HAT-P-1b, WASP-94Ab, NGTS-2b or HAT-P-30b beyond those on disk.
- No second G395M reduction with a published spectrum.
- No Eureka! SOSS reduction of a survey visit.
