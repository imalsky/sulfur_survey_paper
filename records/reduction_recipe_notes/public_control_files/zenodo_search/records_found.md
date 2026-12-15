# Public reduction records, by mode

- The search for full public reductions that a survey mode can be matched against, made on 2026-12-15.
- Method: `search.py` (DataCite queries on "Eureka control files", each survey planet, each mode), the Zenodo
  ids named in the saved papers, and each record's page for its file list.
- A full recipe needs four things: (A) the visit is a survey visit, (B) the reduction uses Eureka!, (C) control
  files with the fit priors, (D) stage products for a stage-by-stage match. Each row says which it has.
- "Files read" means the record page's file list was read. The contents of an archive are unknown until it is
  on disk.
- Zenodo ids come in pairs (all versions, one version). The id given is the one whose page lists the files.

## What each mode has

| Mode | Best record | A | B | C | D | Gap |
|---|---|---|---|---|---|---|
| G395H | 14779026, WASP-15b (on disk) | yes | yes | yes | yes | none |
| G395M | 14503925, WASP-166b (on disk) | yes | yes | yes | spectra only | no light curves; Stage 1 is the archive's own |
| PRISM | 17295045, WASP-39b | yes | yes | yes | yes (Stages 1-6) | not on disk; which parameter set gave the published spectrum is not read yet |
| NIRCam F322W2, F444W | 25105532, WASP-80b | yes | yes | yes | no | control files only; light curves exist for other visits (22896242, 10161743) |
| MIRI LRS | 10055845, WASP-39b | yes | yes | yes (paper's statement) | not known | this is the reduction with the unexplained drop past 10 um |
| NIRISS SOSS | 20419021, KELT-7b | no | yes | yes | spectra only | not a survey planet; no survey SOSS visit has a public Eureka! recipe |

## Records not on disk

| Record | Paper, planet | Mode | A | B | C | D | Files read | Size |
|---|---|---|---|---|---|---|---|---|
| 17295045 | Schleich et al. 2025, WASP-39b | PRISM | yes | yes | yes | Stages 1-6 | yes | 18.1 GB of stage files, 8.9 GB of retrievals |
| 7388032 | Rustamkulov et al. 2023, WASP-39b | PRISM | yes | not known | not known | not known | yes (one archive, contents not stated) | 285 MB |
| 25105532 | Triantafillides et al. 2026, WASP-80b | F322W2, F444W, MIRI | yes | yes | yes | no | yes | 46 kB |
| 22896242 | Maguire & Ahrer 2026, HD 209458b | F322W2, F444W | yes | yes | no | light curves, spectra | yes | 2.4 MB |
| 11459715 | Fu et al. 2024, HD 189733b | F322W2, F444W | yes | not known | not known | light curve, spectrum | yes | 5.4 MB |
| 10055845 | Powell et al. 2024, WASP-39b | MIRI | yes | yes | yes | not known | yes | 365 MB |
| 20089901 | Chubb & Grant et al. 2026, HD 209458b | MIRI | yes | no (ExoTiC-MIRI) | no | light curves, spectra | yes | 33 MB needed |
| 20419021 | Schmidt et al. 2026, KELT-7b | SOSS | no | yes | yes | spectra | yes | 11.6 MB |
| 7709712 | Feinstein et al. 2023, WASP-39b | SOSS | yes | not known | not known | not known | yes (one archive, contents not stated) | 138 MB |
| 14193061 | Louie et al. (record of 2024), WASP-17b | SOSS | no | no (exoTEDRF, Ahsoka, transitspectroscopy) | settings of three pipelines | not known | yes | 19 MB needed |
| 10780449 | Welbanks et al. 2024, WASP-107b | F322W2, F444W, MIRI | no | yes | yes | not known | yes | 8.6 MB |
| 10779292 | Beatty et al. 2024, GJ 3470b | F322W2, F444W | no | yes | yes | no | yes | 21 kB |
| 12765422 | Murphy et al. 2024, WASP-107b | F322W2 | no | yes | yes | no | yes | 2.6 kB |
| 10572758 | Kirk et al. 2024, GJ 341b | F444W | no | yes, with Tiberius | yes | light curves of three pipelines | yes | 548 MB |
| 13787956 | Schlawin et al. 2024, GJ 1214b | G395H, MIRI | no | yes | yes | no | yes | 34 kB |
| 10525170 | Bell et al. 2024, WASP-43b (phase curve) | MIRI | no | yes | not known | not known | yes | 11.5 MB |
| 8360121 | Grant et al. 2023, WASP-17b | MIRI | no | yes, with ExoTiC-MIRI | not known | not known | yes | 561 MB needed |
| 13363863 | Scarsdale et al. 2024, L 98-59c | G395H | no | yes | S1-S4 | Stage 4 light curves | yes | 577 MB |
| 10002089 | May et al. 2023, GJ 1132b | G395H | no | yes | yes | Stage 3 output | yes | 2.2 GB |
| 14735689 | Schmidt et al. 2025, K2-18b | G395H, SOSS | no | yes (G395H) | yes (G395H) | Stage 3 output; SOSS spectra | yes | 448 MB |

Found and not opened: 24296970 (GEMS PRISM light curves and spectra, no control files in its description),
7101283 (ERS NIRCam, no control files in its description), 13146949 and 11168833 (eclipse sets), and the COMPASS
G395H records 14720056, 13136894, 18747984, 15742733, 14841601, 19957166 and 10658637.

## On disk already

- Zenodo records: 8264964, 10161743, 14503925, 14779026, 15097695, 15430203, 17065171, 17092001, 18682265,
  18864528, 23244472. `SOURCE.md` says what each holds.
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
