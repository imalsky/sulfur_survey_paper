# JWST sulfur survey: methods

We measure the sulfur-to-oxygen ratio (S/O) in 20 exoplanet atmospheres from JWST transit spectra. This file
holds each rule and its reason. Open work is in `todo.md`. The folder map is in `CLAUDE.md`.

Tags: [M] measured, [E] estimated, [I] inferred. A visit is written program/observation.

## Sample

### Rules

One rule for every planet. Follow published practice where there is one. Otherwise use a stated, objective rule.

- Mass 0.05-2 MJ, measured. An upper limit does not count. No precision cut: a 15 % cut would remove NGTS-2b.
- Teq 700-2000 K, with Teq = Teff / sqrt(2 a/R*) (zero albedo, full redistribution). a/R* is the Archive
  composite value, or a / R* when that is missing.
- Host Teff at least 4000 K. M dwarfs have a different UV field and stronger spots.
- Public JWST NIRSpec or NIRCam transit data over 3.9-4.6 um, the SO2 and CO2 bands.
- Only transits of the named planet count. Eclipses and transits of other planets do not.
- No published spectrum is needed. We reduce every NIRSpec and NIRCam transit ourselves. NIRISS and MIRI enter
  the fit only as published spectra.
- The starspot rule ("Starspots").

Rank by expected sulfur information (one scale height against the bin error near 4 um), mass precision,
wavelength coverage and population coverage. Freeze the sample before any sulfur result is seen. Detections play
no role in ranking. Upper limits and unconstrained results stay in.

Two masses are in use. The search cut uses the Archive composite value. The fit fixes the mass at the most
precise published value (`records/planet_parameters/mass_most_precise.csv`): 0.452 MJ for WASP-94Ab, 0.746 for
HAT-P-30b, 0.059 for HAT-P-26b. The 15 planets with a row there pass the cut on both values (0.059-1.15 against
0.062-1.13 MJ) [M]. WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b have no row yet.

The 0.05 MJ floor has no recorded derivation. It is below HAT-P-26b (0.059 MJ, 18.6 Earth masses) and TOI-1130b
(0.062 MJ, 19.8 Earth masses), just below Neptune (0.054 MJ), and above GJ 3470b (0.044 MJ).

### Search

Exoplanet Archive composite table and MAST, queried 10 Dec 2026 [M, `records/planet_selection/`].

| Stage | Count | Record |
| --- | --- | --- |
| Transiting planets screened | 4831 | Archive composite table |
| Pass the mass, Teq and host cuts | 804 | `cuts_1to4.csv` |
| Have a public JWST transit of the planet over 3.9-4.6 um | 30 | `candidates.csv`, `build_out.txt` |
| Have public data at a phase that is neither transit nor eclipse | 4 | `candidates.csv`, `build_out.txt` |
| Candidates | 34 | 20 in the sample, 5 reserves, 6 left out, 3 not confirmed as transits |

- Of the 804, 116 have a mass from a mass-radius relation and 19 have none. None is in the sample.
- The scripts do not read the Archive mass-limit flag. The 20 planets and 5 reserves all have flag 0
  [M, Archive query of 14 Dec 2026].
- The screen counts a visit as a transit when its midpoint is within 0.1 in phase of mid-transit. The reduction
  then checks the visit's own light curve (`data/inhouse_reductions/manifest.csv`).

### The 20 planets

Chosen from the ranked table of 13 Dec. The first 13 already had specs; the last seven were added. Archive
composite values [M, `records/planet_selection/candidates.csv`].

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) |
| --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 |
| WASP-94Ab | 0.500 | 1.58 | 1502 | 6170 |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 |
| Kepler-12b | 0.432 | 1.75 | 1485 | 5947 |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 |
| WASP-69b | 0.260 | 1.00 | 971 | 4792 |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 |
| WASP-131b | 0.273 | 1.23 | 1464 | 5990 |
| WASP-63b | 0.370 | 1.41 | 1529 | 5550 |
| HATS-72b | 0.125 | 0.72 | 740 | 4656 |
| WASP-6b | 0.467 | 1.12 | 1148 | 5438 |

### Planets that could still be added

Five reserves pass every cut and rank below the 20, in this order. None is added for now. Each would add one or
two visits to reduce. The notes come from the ranked table and are not rechecked
[I, `git show 3d73562:methods/drafts/sample_ranking_codex_2026-12-13.md`].

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public transits | Note |
| --- | --- | --- | --- | --- | --- |
| WASP-127b | 0.165 | 1422 | 5620 | G395H 2437/1 | Was in the sample. About 10 % of the star's flux is in the slit, and its reduction fails the bar on NRS2. |
| HAT-P-11b | 0.079 | 805 | 4653 | G395H 4105/1, 4105/2 | Two bright visits, active star. |
| TOI-4010c | 0.064 | 905 | 4960 | PRISM 5894/1, 5894/2 | The proposal predicts saturation in the blue. The ranked table gives 5894/1 to planet b and the search table to planet c; unverified. |
| HAT-P-65b | 0.554 | 1824 | 5872 | PRISM 3969/4, 3969/6 | Near the hot edge. Mass known to 16.5 %. |
| TOI-2031 Ab | 0.800 | 1357 | 6490 | G395H 9025/4 | Mass known to 28.8 %, and the fit fixes the mass. |

Three more pass the Teq and host cuts, but no public visit is confirmed as a transit of the planet. Their light
curves would settle it. HIP 67522c also has only a mass upper limit.

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public visits | Catalogue phase |
| --- | --- | --- | --- | --- | --- |
| HIP 67522c | 0.069, upper limit | 917 | 5675 | G395H 2498/1 | -0.32 |
| TOI-849b | 0.132 | 1932 | 5257 | G395M 5967/2, 5967/3, 5967/11 | +0.35 |
| WASP-47b | 1.177 | 1264 | 5565 | G395H 3615/1, 3615/2 | -0.24, -0.19 |

### Planets left out

The first five pass every cut. Adding one would change a sample rule.

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public transits | Reason |
| --- | --- | --- | --- | --- | --- |
| WASP-107b | 0.104 | 734 | 4425 | G395H 1224/3, F444W 1185/9 | Spot rule, 5.2 sigma |
| WASP-52b | 0.460 | 1301 | 5000 | G395H 3969/3 | Spot rule, 3.8 sigma on G395H |
| HAT-P-18b | 0.175 | 847 | 4870 | G395M 5844/1 | Spot rule, 5.8 sigma on NIRISS |
| TrES-4b | 0.780 | 1784 | 6200 | G395H 3838/1 | Published masses differ by a factor of 1.85, and the fit fixes the mass. |
| WASP-17b | 0.780 | 1546 | 6550 | G395H 1353/3 | Needs H-, which the model does not have. |
| DS Tuc Ab | under 1.30 | 851 | 5428 | G395H 6670/1 | The Archive mass is an upper limit (flag 1) [M, 14 Dec 2026]. |

Near misses with public data in the band (transit status not checked) [M, `records/planet_selection/near_miss.txt`]:

- Host below 4000 K, all PRISM: TOI-3757b (3913 K), HATS-75b (3790 K), HATS-6b (3724 K), TOI-3714b (3660 K),
  TOI-5205b (3430 K). GJ 3470b also fails the mass floor.
- Planet above 2000 K: KELT-7b (2041 K, G395H), WASP-19b (2113 K, PRISM).
- Planet above 2 MJ: NGTS-10b (2.16 MJ, PRISM), HAT-P-14b.

## Data

Every JWST time-series visit of the 20 planets, and what we do with it. We reduce 26 visits. Dates and identifiers
are from MAST [M, `records/planet_selection/all_jwst_visits.csv`]. Publication status is from the literature check
of 14 Dec 2026 [I, `records/planet_selection/literature_status.md`, with the passage behind each row].

- **Reduce**: our own reduction from raw data. The next column names the published spectrum it is compared with.
- **Published**: we fit the published spectrum (NIRISS SOSS and MIRI LRS).
- **Bold rows are public data with no spectrum we can download.** Writing to the person in the last column could
  add data. "(comparison)" means we reduce the visit anyway and want their spectrum only to compare.

| Planet | Mode | Visit | Date | Use | Published spectrum | Ask |
| --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | NIRISS SOSS | 1366/1 | 2022-07-26 | Published | Feinstein et al. 2023; Carter et al. 2024 | |
| WASP-39b | NIRCam F322W2 | 1366/2 | 2022-07-22 | Reduce | Ahrer et al. 2023 | |
| WASP-39b | NIRSpec G395H | 1366/3 | 2022-07-30 | Reduce | Alderson et al. 2023; Carter et al. 2024 | |
| WASP-39b | NIRSpec PRISM | 1366/4 | 2022-07-10 | Reduce | Rustamkulov et al. 2023; Carter et al. 2024 | |
| WASP-39b | MIRI LRS | 2783/1 | 2023-02-14 | Published | Powell et al. 2024 | |
| WASP-39b | NIRSpec G140H | 8017/1 | 2025-08-02 | Not used | None | Luis Welbanks |
| WASP-39b | NIRSpec G235H | 8017/2 | 2026-06-15 | Not used | None | Luis Welbanks |
| WASP-94Ab | NIRSpec G395H | 3154/1 | 2024-06-07 | Reduce | Ahrer et al. 2025 | |
| WASP-94Ab | NIRISS SOSS | 5924/4 | 2024-10-11 | Published | Mukherjee et al. 2026 | |
| HD 209458b | NIRCam F322W2 | 1274/2 | 2022-11-10 | Reduce | Xue et al. 2024 | |
| HD 209458b | NIRCam F444W | 1274/3 | 2022-11-06 | Reduce | Xue et al. 2024 | |
| HD 209458b | MIRI LRS | 2667/51 | 2023-07-14 | Published | Chubb et al. 2026 (ingress and 19 % of the transit) | |
| **HD 209458b** | **NIRISS SOSS** | **9709/13** | 2026-10-25 | **No spectrum.** Too recent to ask. | None | David K. Sing |
| **HAT-P-26b** | **MIRI LRS** | **1177/6** | 2023-06-10 | **No spectrum.** | None (Alderson et al. in prep.) | Alderson; PI Thomas P. Greene |
| **HAT-P-26b** | **NIRISS SOSS** | **1312/1** | 2023-07-02 | **No spectrum.** | None (MacDonald et al. in prep.) | MacDonald; PI Nikole Lewis |
| HAT-P-26b | NIRSpec G395H | 1312/3 | 2023-06-15 | Reduce | Gressier et al. 2025 | |
| HD 189733b | NIRCam F322W2 | 1633/4 | 2022-08-29 | Reduce | Fu et al. 2024; Zhang et al. 2025 | |
| HD 189733b | NIRCam F444W | 1633/5 | 2022-08-25 | Reduce | Fu et al. 2024; Zhang et al. 2025 | |
| **HD 189733b** | **MIRI LRS** | **2001/1** | 2022-09-16 | **No spectrum.** | None | Michiel Min |
| HAT-P-12b | MIRI LRS | 1281/1 | 2023-06-07 | Published | Heinke et al. 2026 (MIRI reduction credited to Bouwman et al. in prep.) | |
| HAT-P-12b | NIRSpec G395M | 1281/2 | 2023-02-11 | Reduce | Crouzet et al. 2025 | |
| HAT-P-12b | NIRISS SOSS | 1281/3 | 2023-06-20 | Published | Heinke et al. 2026 | |
| HAT-P-12b | MIRI LRS slit | 6219/1 | 2025-03-26 | Not in the plan: 1281/1 covers the band. Not decided. | Figure only (Dyrek et al. 2026, arXiv:2608.04110) | Achrene Dyrek |
| WASP-15b | NIRSpec G395H | 3838/4 | 2024-01-26 | Reduce | Kirk et al. 2025 | |
| HAT-P-30b | NIRSpec G395H | 3838/5 | 2024-03-10 | Reduce | Claringbold et al. 2026 | |
| **HAT-P-30b** | **NIRISS SOSS** | **5924/6** | 2025-03-31 | **No spectrum.** | None | David K. Sing |
| WASP-166b | NIRSpec G395M | 2062/3 | 2024-01-16 | Reduce | Mayo et al. 2025 | |
| WASP-166b | NIRISS SOSS | 2062/4 | 2023-12-31 | Published | Mayo et al. 2025 | |
| WASP-96b | NIRISS SOSS | 2734/2 | 2022-06-21 | Published | Radica et al. 2023; Wang et al. 2026 | |
| WASP-96b | NIRSpec G395H | 4082/1 | 2024-08-10 | Reduce | arXiv:2604.05049 | |
| Kepler-12b | NIRSpec PRISM | 3969/1 | 2024-07-01 | Reduce | Holmberg et al. 2026 | |
| Kepler-12b | NIRSpec PRISM | 3969/5 | 2024-04-21 | Reduce | Holmberg et al. 2026 | |
| Kepler-12b | MIRI LRS | 7849/4 | 2026-06-12 | Not public until 2027-06-13 | None | |
| Kepler-12b | MIRI LRS | 7849/7 | 2026-07-26 | Not public until 2027-07-29 | None | |
| TOI-1130b | NIRSpec G395H | 3385/1 | 2025-04-04 | Not used: a transit of planet c | None | |
| TOI-1130b | NIRSpec G395H | 3385/2 | 2024-08-20 | Reduce | Barat et al. 2026 | |
| TOI-1130b | NIRISS SOSS | 3385/3 | 2024-09-07 | Not used: no transit of planet b | None | |
| TOI-1130b | NIRISS SOSS | 3385/4 | 2024-08-24 | Published | Barat et al. 2026 | |
| NGTS-2b | NIRSpec G395H | 3838/3 | 2024-07-10 | Reduce | Fairman et al. 2026 | |
| **NGTS-2b** | **NIRISS SOSS** | **5924/5** | 2025-06-27 | **No spectrum.** | None | David K. Sing |
| WASP-69b | NIRSpec G395H | 3712/1 | 2024-09-30 | Reduce | None | Patricio E. Cubillos (comparison) |
| **WASP-69b** | **MIRI LRS** | **3712/2** | 2024-10-04 | **No spectrum.** | None | Patricio E. Cubillos |
| **WASP-69b** | **NIRISS SOSS** | **5924/2** | 2025-05-04 | **Figure only.** | Wang et al. 2026, arXiv:2608.19756, submitted | Le-Chris Wang |
| **HAT-P-1b** | **NIRISS SOSS** | **1201/3** | 2023-07-20 | **No spectrum.** | None (Schmidt et al. in prep.) | Schmidt; PI David Lafreniere |
| **HAT-P-1b** | **MIRI LRS** | **2950/1** | 2024-10-27 | **No spectrum.** | None | Rens Waters |
| HAT-P-1b | NIRSpec G395H | 5924/8 | 2024-11-18 | Reduce | Figure only (Ashtari et al. 2026) | Ashtari (comparison) |
| **WASP-80b** | **MIRI LRS** | **1177/1** | 2022-09-24 | **Figure only.** | Triantafillides et al. 2026, arXiv:2604.13168; data promised at final submission | Triantafillides |
| WASP-80b | NIRCam F322W2 | 1185/2 | 2022-10-30 | Reduce | Bell et al. 2023 | |
| WASP-80b | NIRCam F444W | 1185/103 | 2023-10-06 | Reduce | Figure only (Triantafillides et al. 2026) | Triantafillides (comparison) |
| **WASP-80b** | **NIRISS SOSS** | **5924/3** | 2024-10-20 | **Only the morning and evening limb spectra are public.** | Fu et al. 2025 (limbs); full spectrum: Gascon et al. in prep. | Gascon; PI David K. Sing |
| WASP-131b | NIRSpec G395H | 9709/10 | 2026-07-03 | Reduce | None | David K. Sing (comparison) |
| **WASP-63b** | **NIRISS SOSS** | **2113/5** | 2023-09-28 | **No spectrum.** | None | Nestor Espinoza |
| WASP-63b | NIRSpec G395H | 5924/9 | 2025-01-31 | Reduce | None | David K. Sing (comparison) |
| HATS-72b | NIRSpec G395M | 2594/1 | 2023-11-15 | Not used: ends before the transit | None | |
| HATS-72b | NIRSpec PRISM | 5924/10 | 2025-06-16 | Reduce | None | David K. Sing (comparison) |
| HATS-72b | MIRI LRS | 7849/1 | 2026-06-02 | Not public until 2027-06-03 | None | |
| WASP-6b | NIRSpec PRISM | 5924/16 | 2025-10-16 | Reduce | None (Fu et al. in prep.) | David K. Sing (comparison) |

Who to write to, most useful first [I]:

1. WASP-80b MIRI 1177/1 (and F444W 1185/103): Triantafillides.
2. WASP-69b MIRI 3712/2 (and G395H 3712/1): Cubillos.
3. WASP-69b SOSS 5924/2: Wang.
4. HAT-P-26b MIRI 1177/6 and SOSS 1312/1: Alderson and MacDonald, or the PIs Greene and Lewis.
5. HAT-P-1b MIRI 2950/1: Waters. HAT-P-1b SOSS 1201/3: Schmidt or Lafreniere.
6. HD 189733b MIRI 2001/1: Min.
7. WASP-80b SOSS 5924/3: Gascon or Sing.
8. HAT-P-30b SOSS 5924/6 and NGTS-2b SOSS 5924/5: Sing.
9. WASP-63b SOSS 2113/5: Espinoza.

No published NIRISS or MIRI spectrum is in the fit plan for HAT-P-26b, HD 189733b, WASP-15b, HAT-P-30b, Kepler-12b
or NGTS-2b. For the seven added planets, the published inputs, system numbers and specs are still to be built.

### Notes on single visits

- **Which published file.** For WASP-39b SOSS and WASP-96b SOSS, two papers are listed and the manifest does not
  say which reduction the fit uses. The manifest names no program, so each match of a spectrum to a visit comes
  from the paper's text, or from the visit being the only one in that mode. The literature file marks which.
- **HD 209458b 2667/51** is the visit of Chubb et al. 2026 (arXiv:2606.00177, Zenodo 10.5281/zenodo.20089901).
  It covers the ingress and 19 % of the transit, so the visit file flags it `neither`.
- **TOI-1130b.** The system has transit timing variations and the Archive ephemeris is stale: it puts the transit
  in 3385/2 at phase 0.45. We use the mid-transit time measured from the 3385/2 light curve
  [M, `code/reduction_pipeline/targets.toml`]. Barat et al. 2026 date their transits of planet b to 20 Aug 2024
  (G395H) and 24 Aug 2024 (SOSS): 3385/2 and 3385/4, one period apart. 3385/1 is a transit of planet c
  [M, `candidates.csv`]. 3385/3 falls 3.54 periods of planet b after 3385/4 and 25.00 periods of planet c before
  3385/1, so we take it as a planet c visit [I]. Nobody has published it.
- **HATS-72b 2594/1** has catalogue phase -0.05, inside the 0.1 screen only because the period is 7.3 d. Its MAST
  time span (JD 2460263.526-2460263.795) ends 4.5 h before predicted ingress. The Archive ephemeris gives
  mid-transit at JD 2460264.048, and puts mid-transit in the middle of the PRISM visit 5924/10. The 2594/1 light
  curve was not inspected [M, MAST and Archive, 14 Dec 2026].
- **WASP-39b 8017/1 and 8017/2** (G140H, G235H) are public NIRSpec transits that we do not reduce. No other planet
  has these modes, and NIRISS SOSS covers the band. They are the one exception to "every public NIRSpec transit".
- **Date errors in papers** [I]: Triantafillides et al. give the MIRI date as 2023 in one place (MAST: 2022). Dyrek
  et al. write program 6215 once (MAST: 6219). Maguire et al. 2026 date the HD 209458b NIRCam visits of program
  1274 to 10 and 16 Nov 2022 (MAST: 10 and 6 Nov).

### Archive rows not in the table

- **Eclipses** (outside the sample): WASP-39b 5634/1 G395H; HAT-P-26b 1312/6 MIRI LRS and 1312/104 G395H;
  HD 189733b 1185/1 F444W, 1274/1 F322W2, and 2021/1, 2021/2, 2021/11 MIRI LRS; WASP-69b 1177/3 MIRI LRS,
  1185/6 F322W2, 1185/7 F444W; HAT-P-1b 1201/4 SOSS; WASP-80b 1177/2 MIRI LRS, 1185/4 F322W2, 1185/5 F444W,
  1201/7 SOSS. The phase record confirms WASP-39b 5634/1, HAT-P-26b 1312/104 and HD 189733b 1185/1 and 1274/1 as
  eclipses [M, `candidates.csv`].
- **Short-wave images taken beside a NIRCam grism exposure** (F210M, WLP4, WLP8): not downloaded.
- **MIRI IFU**, HD 189733b 1633/1, 1633/2, 1633/3 (CH12 and CH34, SHORT, MEDIUM, LONG): not LRS spectra. No
  published transmission spectrum is in hand (not searched).
- **Kepler-12b 7849/2** MIRI LRS: catalogue flag `neither`.

## Reduction

Eureka! at R = 100 with the BOWIE-ALIGN recipe (Ahrer et al. 2026), for every public NIRSpec (G395H, G395M,
PRISM) and NIRCam grism transit of all 20 planets. This includes the four BOWIE-ALIGN planets (HAT-P-30b,
NGTS-2b, WASP-15b, WASP-94Ab): their published Eureka! spectra are the known-answer references. NIRISS SOSS and
MIRI LRS keep their published spectra. Every setting with its source is in
`code/reduction_pipeline/RECIPE_USED.md`.

### Where a setting comes from

Use the first source that states it:

1. the text of the spectroscopic paper on that visit;
2. that paper's published Eureka! control file;
3. for NIRSpec, the text of the HAT-P-30b paper, the BOWIE-ALIGN recipe we copy;
4. a value on which every BOWIE-ALIGN control file agrees;
5. the official Eureka! template.

A control file is the reducer's last saved state, so the paper's text wins where they differ.

Four numbers are ours, with no paper behind them: the two tilt-screen limits, the chain floor, and the width of
the prior on a tilt step (0.1 in relative flux either way, about 35 times the one step fitted so far). The first
three only stop a visit. None shapes a spectrum.

Control files in hand [M, `records/reduction_recipe_notes/public_control_files/SOURCE.md`, with the tables
`compare_settings.log` and `bowie_align_settings.log`]:

| Control files | Status |
| --- | --- |
| WASP-39b NIRCam F322W2, Stages 1-6, Ahrer et al. 2023 | In hand |
| White light curves of 37 systems, Stages 1-5 | In hand. A transit-timing study with no spectral fits, so for information only. It covers 16 of our 26 visits. |
| BOWIE-ALIGN WASP-15b (two reductions) and TrES-4b, Stages 1-6, Zenodo 14779026 and 15097695 | In hand, with their Stage 1 images and light curves |
| BOWIE-ALIGN HAT-P-30b, WASP-94Ab, NGTS-2b, KELT-7b, Zenodo 18682265, 15430203, 18864528, 17092001 | Not in hand. Zenodo refuses this machine; they are downloaded by hand. |
| WASP-80b F322W2, Stages 1-6, Bell et al. 2023, Zenodo 8264964 | In hand |
| WASP-39b PRISM, F322W2 and G395H, Stage 4, Carter, May et al. 2024, Zenodo 10161743 | In hand |
| G395M, NIRCam F444W spectral fits, PRISM Stages 1-3 | None found |

The BOWIE-ALIGN files are not one recipe [M, `bowie_align_settings.log`]. The two WASP-15b reductions and the
TrES-4b reduction disagree on the Stage 3 outlier thresholds, the background half-width, the Stage 4 clipping box,
limb darkening and the chains. Every Stage 3 value of ours lies inside their range. All three agree with each
other and differ from us on four settings:

| Setting | Theirs | Ours | What we do |
| --- | --- | --- | --- |
| Stage 2 wavelength correction | on | off (the Eureka! 1.4 template) | Keep it off. Measured on the published WASP-15b Stage 1 images: it moves wavelengths by 0.012 nm at most (0.02 pixel), against bins 28-52 nm wide [M, `wavecorr_size.log`]. |
| Last column of the Stage 3 window | 2040 | 2044 | Keep until the HAT-P-30b control files are in hand |
| Least-squares tolerance | 1e-6 | 1e-7 | Same |
| Priors on Rp/R* and the baseline | Normal | uniform | Same |

The Stage 1 trace mask is 8 pixels in the files and 10 in the HAT-P-30b paper's text. We follow the text.

### Orbit

Fit each detector's white light curve alone for mid-transit time, a/R*, inclination, Rp/R*, baseline and error
multiplier. Fix that detector's mid-transit time, a/R* and inclination in its spectral fits. The white-light fit
is Eureka!'s own (`white_fixed`). Orbits are circular. Barat et al. 2026 fix a small eccentricity for TOI-1130b;
other papers were not checked for this.

This is the BOWIE-ALIGN practice (WASP-15b, TrES-4b, WASP-94Ab, KELT-7b, HAT-P-30b). Analyses that combine data
sets share one orbit (Carter, May et al. 2024 for WASP-39b, the GJ 1132b papers, the WASP-96b paper), and the
outside review recommended that. The HAT-P-30b paper tested a joint fit: the spectra moved by 32 ppm on NRS1 and
26 ppm on NRS2 with no change of shape, which the free offset per group absorbs
[I, `records/reduction_recipe_notes/recipe.md`, `reviews/field_audit_g395.md`].

Fit each visit alone, also for the planets with several (WASP-39b, Kepler-12b, HD 189733b, HD 209458b, WASP-80b).
The public control files do this. The Kepler-12b paper fits its two visits jointly, and Carter, May et al. 2024
fit seven light curves jointly. The HD 189733b, HD 209458b and WASP-80b papers are not checked.

### Light-curve rules

- **Baseline.** A line in time. Add an exponential ramp where the white light curve prefers it by a BIC
  difference above 10. The ramp is nested in the line, and the threshold is the same for every visit. The
  Kepler-12b and HD 189733b papers fit a ramp; the public control files use one on 24 of 84 fits. The threshold
  of 10 is ours.
- **Errors.** Fit an error multiplier for each light curve. Pipeline errors count only photon noise, and real
  light curves are about 1.3 times noisier. The retrieval adds no further inflation. Every published BOWIE-ALIGN
  fit file in hand has the same multiplier free [M].
- **Chains.** emcee, 50 walkers, 3000 steps, 1000 burn-in, for white-light and channel fits: the HAT-P-30b
  paper's values (the paper states them for the white-light fit; using them for the channels is our choice). The
  published files use 50 x 1000, 40 x 2500 and 450 x 20000, so ours is inside the range in use.
  - The kept chain is 26-31 autocorrelation times long for the white-light fits of the two visits checked, and
    at least 36 for their channels [M]. The earlier joint fit gave 16-33. emcee advises 50 for a trusted estimate.
  - At this length a white-light median carries sampling noise of about 0.05 sigma [E].
  - The driver refuses a fit under 20. The estimate saturates on a short chain: one only a single
    autocorrelation time long still scores about 11 [M, `code/reduction_pipeline/tests/test_driver.py`]. A
    white-light fit under 20 stops its visit.
- **Outlier rejection in the extraction (`p7thresh`).** The published files disagree: 60 in both WASP-15b
  reductions, 5 in TrES-4b, 10 on 45 visits of the white-light set. We keep 60: it is the value of the WASP-15b
  reduction behind the BOWIE-ALIGN summary spectra, and of the official template. A test of 5 against 60 on
  HAT-P-30b is owed.
- **Bins.** G395H: the published R = 100 edges of the HAT-P-30b files. G395M, PRISM and NIRCam: constant
  R = 100, or native bins where the resolution is below 100. Drop a bin that is less than half covered.
- **Limb darkening.** Fixed, from 3D stellar models.
- **Single-bin outliers.** A bin more than 5 sigma from the median of its six neighbours is listed, never
  dropped. No published reduction drops a bin this way.
- **PRISM.** Reduced like the other NIRSpec modes, following the published PRISM reductions. Kepler-12b, HATS-72b
  and WASP-6b have no other mode over 3.9-4.6 um. Saturation: drop the WASP-39b bins that overlap the partly
  saturated 0.63-2.06 um range of Carter, May et al. 2024, and do not recover a saturated ramp. For HATS-72b and
  WASP-6b, measure the range from the visit's own saturation flags.
- **Spot crossings.** Mask the affected times. This cleans the light curve; it is not a spot model, and no
  starspot correction is applied anywhere.
  - HD 189733b F322W2: masked as in Fu et al. 2024 and Zhang et al. 2025.
  - WASP-80b F444W: the paper (arXiv:2604.13168, Sec. 3.5) reports occulted spots just before egress. It masks
    them in its broadband fit and fits a Gaussian spot in its spectral fits. It gives no times. We mask in both,
    with the window set from the white-light residuals and stated. Masking in the spectral fits is our choice.
    Bell et al. 2023 report no crossing in the F322W2 visit.
  - A crossing is an occulted spot, so it does not trigger the drop rule in "Starspots".

### Tilt events

A mirror tilt shows as an abrupt change in the width of the spectral trace and a jump in flux. We follow the
WASP-39b G395H paper (Alderson et al. 2023): fit a constant flux offset after the event and remove the affected
integrations. Events are listed by hand in `code/reduction_pipeline/targets.toml`, each with its source. No
guide-star tool is used.

- **WASP-39b 1366/3** is the one event so far. The paper says it affects about 3 integrations and its Eureka! fit
  removes "the three integrations during the tilt event". It gives no integration number. Our white light curve
  drops at integration 270, so we remove 270-272. Integrations 271 and 272 are within the noise; the first six
  reductions removed only 270.
- **Step time.** Fixed at the first removed integration. With those integrations gone, any step time inside them
  gives the same model. The KELT-7b paper (BOWIE-ALIGN, Eureka!) fits the step time and removes nothing.
- **Two screens** stop a visit on a step that is not listed. Neither fits anything
  [M, `code/reduction_pipeline/white_fit.py`].
  - Trace width, limit 8: the WASP-39b event scores 12.1 on NRS1 but only 3.3 on NRS2. The largest score on the
    seven visits with no reported event is 6.2 (TOI-1130b NRS2). So the width alone cannot clear a visit.
  - White-light residuals, limit 10: the WASP-39b event scored 36.8 and 22.7 with the step left out of the model
    (measured with one integration removed). With the step fitted, the largest score left is 3.5 and 3.9.
  - The screens do not see the first and last 30 integrations, a step under about 800 ppm, or a listed
    integration that is a few integrations off [M, `records/reduction_recipe_notes/reviews/driver_review.md`].
    No paper uses an automatic rule. We also look at Eureka!'s white-light figure of every visit.

### Accepting a spectrum

- **Pass bar.** Compare with a published spectrum of the same visit after fitting one constant per group.
  Require a median absolute difference under 0.5 sigma, under 5 % of bins beyond 2 sigma, and an error ratio of
  0.7-1.4. HD 189733b is compared with the uncorrected spectrum of Zhang et al. 2025.
- **A failed bar stops the planet** with an explicit error. Find the cause with a test that reproduces the
  difference or shows which reduction is wrong. The maintainer then decides which spectrum the planet uses. Until
  then the planet keeps its INTERIM spec, on published data.
- **No published spectrum of the visit.** Search the literature first. Then require all three:
  - a passing known-answer test of the same recipe and mode on another planet (the four BOWIE-ALIGN planets for
    G395H, WASP-39b for PRISM, WASP-39b and HD 209458b for NIRCam);
  - recovery of a spectrum injected into that visit;
  - the visit's light-curve checks listed: residual scatter, how it falls with binning, the error multiplier,
    dropped bins.

  Mark the result "no published comparison".

### Building the fit input

- Each visit and detector is its own offset group. The fit integrates over a shift of +-600 ppm per group, with
  the bluest group as the reference.
- Where two modes overlap, keep the one with smaller errors over the overlap and cut the other there.
  Mode-to-mode offsets can depend on wavelength, so we do not keep both.
- Blue edge at 1.02 um for every fit. An edge at 1.6 um would lose the 1.15 and 1.4 um water bands and the haze
  slope.
- R = 100 for our modes; published modes keep their published resolution, as in Dubey et al. 2026. We do not
  rebin published spectra: BOWIE-ALIGN reach R = 100 from raw data, and Davey et al. 2025 find that binning loses
  information in cloudy spectra. A common grid is for plots only.
- A replaced published file moves to `superseded_published/` in its data folder. No spec points to one.
- Host parameters: Archive composite table. Planet mass and a/R*: the single most precise Archive measurement.
  That a/R* sets Teq, irradiation and stellar flux in the fit. The white-light a/R* is used only inside the
  reduction.

### Results so far

Six visits were reduced with one orbit shared by the two detectors. All six are rerun with the detectors fitted
alone before any is final.

| Planet | Mode | Pass bar [M, `data/inhouse_reductions/<Planet>/compare.json`] |
| --- | --- | --- |
| HAT-P-26b | G395H | Pass |
| WASP-39b | G395H | Pass |
| HAT-P-12b | G395M | Pass |
| WASP-166b | G395M | Pass |
| TOI-1130b | G395H | Failed against the first reference. Cause found. Uses our spectrum. |
| WASP-96b | G395H | Failed against the first reference. Cause found. Uses our spectrum. |

**The driver with separate detector fits** was checked on two visits and reviewed independently
[M, `records/reduction_recipe_notes/driver_check/result.json`, `reviews/driver_review.md`].

- HAT-P-12b (one detector): the new white-light fit returns the earlier one. Mid-transit time, a/R*, inclination
  and Rp/R* agree to 0.04 sigma. No bin moves by more than 0.08 sigma. It passes as before (0.45 sigma, error
  ratio 0.85).
- WASP-39b (two detectors, one tilt event): the detectors give mid-transit times 8 s apart, 3.0 sigma. The tilt
  step is -2954 ppm on NRS1 and -2610 ppm on NRS2. Both pass (0.27 and 0.16 sigma; error ratios 0.98 and 1.01).
  Against the shared-orbit reduction the spectrum moves by a median of 0.36 sigma on NRS1 and 0.08 on NRS2, with
  0.19 and 0.20 sigma of scatter between bins and 0.72 sigma at most. With one integration removed the scatter
  was 0.10 and 0.11 [M, the same file at commit `fa7ffcc`], so the two further integrations add about 0.15 sigma
  in quadrature [I].

**TOI-1130b** [M, `records/reduction_checks/TOI-1130b_checks/`]. Compared with the published errors times the
paper's own inflation.

- The tabulated errors of Barat et al. 2026 (arXiv:2605.02036) carry no inflation. Without our multiplier, our
  errors are 1.02 times theirs on both detectors.
- Their retrieval has reduced chi-square 1.9 on the tabulated errors and 1.01 with fitted inflation, so their
  multiplier is near sqrt(1.9) = 1.38. Ours are 1.38 (NRS1) and 1.45 (NRS2).
- With their errors times 1.38: differences 0.46 and 0.44 sigma, error ratios 1.01 and 1.08.
- Ruled out as the cause: their common-mode method (error ratios 1.04 and 1.01) and fitting at native
  resolution before binning (1.04 and 1.02). Not tested: their 4 sigma jump threshold and 8-pixel aperture.

**WASP-96b** [M, `records/reduction_checks/WASP-96b_checks/`]. Compared with the paper's own Eureka! reduction.

- The paper (arXiv:2604.05049) used exoTEDRF and Eureka!. The first reference was the exoTEDRF table (Zenodo
  17065171). The Eureka! spectrum is public only as a vector figure, which we read. The same reading reproduces
  the exoTEDRF table to 0.0 ppm.
- Against their Eureka! spectrum: differences 0.08 and 0.39 sigma, error ratios 1.03 and 1.01. The NRS2 figure is
  approximate, because the bins sit a quarter of a bin apart.
- Their own two reductions fail the bar against each other: error ratios 1.45 and 1.60, and 0.55 sigma on NRS2.
- Open: our depths are 48 (NRS1) and 124 ppm (NRS2) above the exoTEDRF table. The orbit accounts for -27 ppm and
  limb darkening for +14 ppm. The rest is unexplained. The free offset per group absorbs it.

**HAT-P-30b** [M, `records/reduction_checks/HAT-P-30b_checks/`], the earlier known-answer reduction.

- The bins agree with the published ones to 0.25 (NRS1) and 0.32 sigma (NRS2). An injection was recovered
  without bias. The error multipliers are 1.29 and 1.33.
- A common +12 ppm shift comes from the white-light orbit, at 1 sigma of its errors. The free radius absorbs it.
- Two bins shifted under a newer pipeline: one hot pixel per detector. The current reference files flag them
  (CRDS pmap 1535).

### Open

- Rerun the six visits, HAT-P-30b first. The WASP-15b and TrES-4b control files leave our Stage 1 and Stage 3
  values inside the published range, so the rerun is Stages 4-5 on the kept Stage 3 products. If HAT-P-30b's own
  control files change a Stage 1-3 value, the visits start again from raw data.
- The published WASP-15b Stage 1 images and light curves allow a stage-by-stage comparison when WASP-15b is
  reduced.
- The driver handles G395H and G395M. The PRISM and NIRCam recipes are not written.
- No published reduction was found for the PRISM visits of HATS-72b and WASP-6b
  [I, `records/reduction_recipe_notes/reviews/field_audit_prism_nircam.md`], nor for the G395H visits of WASP-69b,
  WASP-131b and WASP-63b. HAT-P-1b's is a figure only [I].
- The WASP-96b depth difference above.

## Atmospheric model and retrieval

The same model for every planet.

| Parameter | Prior or setting | Basis |
| --- | --- | --- |
| Metallicity | 0.1-300 x solar, log-uniform | Room for Neptune-mass planets |
| C/O | 0.025-0.70, uniform | Prior shape of Ahrer et al. 2026; the edges are ours |
| S/O | 0.01-100 x solar, log-uniform | The science target |
| Kzz, constant | 1e7-1e12 cm^2/s, log-uniform | |
| Guillot Tirr | 0.4-1.4 x sqrt(2) Teq | 1D limb fits run cooler than Teq. No reweighting. |
| Guillot log10 kappa_IR (cm^2/g) | -4 to 1 | The -4 floor of Line et al. 2013 |
| Guillot log10 gamma | -3 to log10 2 | Allows mild inversions |
| Guillot Tint | 200-700 K | Floor of the grid of Welbanks et al. 2024; top from Thorngren et al. 2019 |
| Radius at 1 mbar | +-20 % | Ahrer et al. 2026 |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0-6 | Every planet |
| Mie cloud | log10 mass fraction -11 to 0, log10 radius -3 to 1 (um), width 0.5 | Fits with MIRI |
| Offsets | +-600 ppm per group, integrated out | Measured JWST offsets reach 282-482 ppm |
| Mass | Fixed | |

### Chemistry, radiative transfer, temperature

- VULCAN 3 with the 2025 SNCHO network, 100 bar to 1e-8 bar, rtol 0.2, step limit 10000 (`count_max`).
- Radiative transfer on 100 layers from 10 bar to 1e-8 bar. Correlated-k opacity on ExoMolOP tables, plus a CS2
  table built from HITRAN.
- Guillot temperature profile, because Kzz is read where the chemistry freezes out. A profile outside the opacity
  tables is rejected, never clipped. 47-73 % of prior draws survive [M], and each run reports its fraction.
- Chemistry bottom at 100 bar with Tint at least 200 K. A 10 bar bottom moved the WASP-39b spectrum by up to
  583 ppm. At Tint 300 K and above, a 1000 bar bottom changes it by at most 10 ppm; at 100 K, by up to 388 ppm
  [M]. Some error is accepted in the cold corner (Tint 200 K, lowest kappa, strong mixing): the upper atmosphere
  matters more.
- The network has the H2CS (CH2S) path that makes CS2 [M, network file]. This covers sulfur chemistry on cool,
  methane-bearing planets.
- An unphysical start at high C/O is rejected and counted, never silently wrong. With the corrected start these
  are 1.7-5 % of draws [M]. A fallback restart from equilibrium rescued 2 of 11 cases and made the likelihood
  depend on the route, so it was dropped.
- One column at 83 deg at the terminator, `f_diurnal` 1.0, for every planet.
- No H-. Below about 1800 K it is far too rare to matter [E, Saha].

### Stellar UV

The host's own MUSCLES spectrum when there is one, otherwise the MUSCLES star nearest in Teff, scaled to
sigma Teff^4 with a blackbody tail. The published composites also use proxies (Tsai et al. 2023 for WASP-39;
Moses et al. 2011 for HD 189733, which is eps Eri's UV with solar/10 above), so we do not use them.

### Clouds

A power-law cloud for every planet. A fit that includes MIRI adds one Mie condensate (`powerlaw_mie`): the
material of the MIRI paper, or MgSiO3 if it names none. So far: WASP-39b MgSiO3, HAT-P-12b MgSiO3, HD 209458b
Mg2SiO4. This follows Dubey et al. 2026.

Cloud freedom moves S/O. On WASP-39b, changing only the cloud law (a deck against the power law) moved S/O from
0.17 to 2.70 x solar [M, vulcan-retrieval notes "Runs"].

### Sampler and warm starts

- nautilus with 1000 live points (its default is 2000). In 40 known-answer runs, a separate peak narrower than
  about 1 % of a prior's width was missed at 1000, 2000 and 3000 live points alike [M]. The paper states this
  limit. No repeat seeds.
- Warm starts continue from the nearest certified column, so the likelihood can depend on the order of the
  solves. Two certified steady states, 39-69 ppm apart, appeared in 4 of 41 WASP-39b exploration draws [M].
- Each run ends by solving about 200 weighted posterior rows cold. It warns above a shift of 0.1 sigma. This is
  the only per-planet evidence against bias from the starting state.
- On HD 189733b the cold check cost 2.2 % of the wall time (1187 s of 14.4 h); 197 of 200 rows certified cold
  and the worst shift was 0.009 sigma [M].
- The check warns and does not abort, because it scatters by about 0.07 sigma itself (WASP-107b rechecks). There
  is no campaign-wide launch gate.

## Starspots

No fitted spot term and no cloud fraction. The free offsets absorb the grey part of an unocculted-spot signal.
No JWST population study fits one (Dubey et al. 2026; Ahrer et al. 2026) [M].

**Rule.** Drop a planet when its own JWST analysis prefers unocculted spots at about 3 sigma or more on the data
we fit.

- Out: WASP-107b (5.2 sigma; confirmed on recheck, delta ln Z 11.62 for NIRISS alone, arXiv:2505.20588), WASP-52b
  (ln B 5.7, 3.8 sigma on G395H), HAT-P-18b (5.8 sigma on NIRISS).
- The earlier 14 planets: each paper's passage on stellar contamination was read, or two full-text searches found
  none. No preference at 3 sigma or more; none dropped
  [M, `records/retrieval_method_checks/spots/starspots/results.csv`].

| Planet | Paper's result |
| --- | --- |
| HAT-P-26b | ln B 0.28. Passed. |
| HAT-P-30b | Bayes factor 1.65. Passed. |
| WASP-94Ab | TESS bound of 6 ppm or less. Passed. |
| Kepler-12b | ln B -1.6 on the two-visit mean. Visit-varying spots have ln B 2.2-3.3 (about 2.6-3.1 sigma); varying clouds give 5.7-6.5. Passed. |
| WASP-96b | No statistic. The paper says 5 % spots at 3900 K "cannot be ruled out". |
| WASP-39b, TOI-1130b, NGTS-2b, WASP-15b, WASP-127b, HD 209458b | Not tested by the paper. |
| HAT-P-12b | Unocculted spots not tested. The paper prefers a spot crossed by the planet in the NIRISS light curve (delta ln Z 8.85). Kept. |
| WASP-166b | Discussed, not tested. |
| WASP-80b | Tested on the NIRCam visits we fit (arXiv:2604.13168): "virtually no impact", spot fraction 0.01 +-0.01. No statistic. Kept. |
| WASP-69b | No paper on the G395H visit. On NIRISS SOSS, Wang et al. 2026 favour no contamination by delta BIC 10.3 and 8.2 for the two limbs. Kept. |
| HAT-P-1b | Ashtari et al. 2026 fit no stellar term. Not tested. |
| WASP-131b, WASP-63b, HATS-72b | No JWST paper. Not tested. |
| WASP-6b | No paper on the spectrum. The host is active (log R'HK = -4.741, arXiv:2609.00263). Not tested; flagged. |

The last five rows are the seven added planets
[M, `records/retrieval_method_checks/spots/starspots/added_planets_literature.csv`].

**Residual estimate** [E, `records/retrieval_method_checks/spots/starspots/tls_residual.py`]. The spot signal left
after one free constant per group, with PHOENIX spectra and the mean spot coverage for the spectral type from
Rackham et al. 2019, and again at twice that coverage. It is an upper bound, because the free cloud slope can
absorb a smooth signal. It is still owed for the seven added planets.

- Mean coverage: chi-square at most 7.4 over 180 bins (WASP-39b), lower for every other planet but HD 189733b.
  The SO2 band shifts by under half its band error everywhere; the largest is -17 ppm against 57 ppm (HAT-P-12b).
- Twice the coverage: chi-square 30 for WASP-39b and 16 for HAT-P-12b, nearly all a slope on NIRISS.
- HD 189733b, mean coverage: chi-square 42.0 over 139 bins. The H2S band shifts by -20 ppm against a band error
  of 6 ppm, from a slope across F322W2. With the correction of Fu et al. 2024 the file gives 31.7
  [M, `tls_residual.csv`]. An earlier figure of 28 is in neither row; use the file.
- Fu et al. 2024 apply a fixed spot correction to HD 189733b (dimming of 1 % and 2.7 %, spots at 4250 K). They
  do not fit one, so the rule's wording does not cover it. HD 189733b stays, with the crossing masked and the
  -20 ppm shift stated. Its S/O is the most exposed to spots in the sample.

Proposed wording for the paper: "We fit no stellar-contamination term; a planet is excluded when its own JWST
analysis prefers unocculted spots or faculae at 3 sigma or more on the data we fit (WASP-107b, WASP-52b). For the
remaining hosts, a spot signal at the Rackham et al. (2019) coverage for the spectral type, computed with PHOENIX
spectra and one free constant per instrument group, shifts the 4.0-4.1 um SO2 band by under half its band-mean
error."

## Checks

Scripts, logs and results are in `records/retrieval_method_checks/`: `grid/` (model top and bottom, C/O bound),
`starts/`, `spots/`, `opacity/` (absorber screen, H-, Mie), `sampler/` (resolution ladders, error pass, priors,
the HD 189733b run), `model/` (host UV, S/O contrast, the GPU end-to-end check).

- **HD 189733b interim retrieval** [M, vulcan-retrieval notes "Runs"]. S/H is 35.2 [23.4, 55.4] x solar. S/O
  tracks Tirr (correlation 0.80): 5.4 x in the coolest quarter of Tirr and 13 x in the hottest. The sulfur signal
  is mainly H2S: leaving it out changes the depth by 175 ppm (5.7 sigma) at 3.78 um. SO2 gives 52 ppm
  (2.0 sigma).
- **Host UV** [M, `model/uv_sensitivity/`]. 200 weighted posterior rows of HD 189733b were solved cold with the
  Moses et al. 2011 UV file; 197 certified. Reweighting (n_eff 112) moved `s_o` by -0.01 sigma, lnZ by -0.06,
  lnKzz by +0.12, Tirr by +0.03 and the cloud parameters by -0.07. The binned depth changed by at most
  0.36 sigma. The UV rule stands, and these are the stated sensitivity.
- **S/O contrast** [M, `model/so_recovery/`]. One state per planet, three cold solves at S/O 0.1, 1 and 10 x. The
  chi-square difference depends strongly on the state: for WASP-39b, 0.1 against 1 x gave 16.4 at one state and
  2.6 at another. HAT-P-26b, Kepler-12b and WASP-127b did not certify at the prior midpoint. So this is not a
  condition for running a planet. S/O is classified after the runs.
- **Numerics.** Every likelihood entry is VULCAN-certified at the stated rtol and step cap. Every run ends with
  the cold check. The CS2 table is on daw and the NAS with matching md5 sums [M]. The RT resolution ladders pass.
- **Open:** the leave-one-out absorber screen, the RT test to 12 um, and the injection tests (three truths on
  WASP-39b).

## Reporting

- Per planet: metallicity, C/O, S/O, Kzz, S/H, the S/O-Tirr correlation, the cold-check numbers, and chi-square
  by instrument.
- Chi-square is descriptive. Offsets count as fitted freedom.
- For each MIRI fit, show `s_o` against `log10X_mie` (log of the Mie mass fraction).
- Classify S/O as measured, a limit, or unconstrained, from how much its posterior narrows against its prior
  (variance contraction), read with the posterior weight near each prior edge. The classes are defined in the
  paper, not by thresholds set before the runs.
- Population trends: reweight each posterior over its sampling prior.
- Abundances describe the gas in the photosphere. Oxygen locked in deeper clouds is not in them. Population
  claims apply to this sample.
- No spin-orbit comparison: the UV proxy confounds it among the hot hosts.

## Limitations to state in the paper

- One 1D limb column at 83 deg. On WASP-39b, dayside geometry moves the SO2 band by -122 ppm (3.8 sigma), and two
  limbs at +-150 K move it by -98 ppm (3.7 sigma) [M, fixed-parameter checks].
- Teff-matched UV proxies ignore activity. The HD 189733 proxy (HAT-P-26) has 0.15-0.26 x the published flux
  below 200 nm. The WASP-39 proxy (TOI-193) has 2.4 x at 10-121 nm and about 0.65 x at Lyman alpha and 122-200 nm
  [M].
- HSO has no line list. It reached 2.4e-4 in a withdrawn WASP-39b fit.
- The CS2 table uses 296 K HITRAN lines with air broadening: a lower bound at 800-2000 K. The report's 1e-4
  check for unmodelled species is too loose for CS2: a mixing ratio of 1e-5 adds about 420 ppm at 4.5-4.7 um
  [M, vulcan-forward].
- Room-temperature UV cross sections. Solar elemental ratios, not the host's.
- Diagonal likelihood, also for Kepler-12b.
- Mass is fixed. Raising it by 1 sigma moved CO2 by 3.9 sigma on WASP-39b.
- S/O may be only a limit for the five planets above 1500 K: HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab, WASP-63b.
- Spots: the HD 189733b H2S band can shift by -20 ppm at typical coverage [E]. Name the planets whose papers never
  tested for unocculted spots ("Starspots").
- The sampler can miss a separate posterior peak narrower than about 1 % of a prior's width.

## Decided, not reopened

- Fixed mass. No error inflation in the retrieval. No spot term or cloud fraction. The Guillot profile. The 2025
  SNCHO network. 100 RT layers from 10 bar to 1e-8 bar. `count_max` 10000, rtol 0.2. Warm starts. Diagonal errors
  for Kepler-12b. Offsets of +-600 ppm. The wide Tirr prior. The host UV and cloud rules. One 83 deg column.
- Not adopted: a per-planet S/O contrast requirement before the runs, reweighting to a narrower Tirr prior, the
  papers' composite UV spectra, Mie in place of the power law, a two-limb injection test.
- Not run: new RT ladders per planet, repeat seeds, a second HD 189733b fit on the Zhang et al. 2025 spectrum,
  Mie on/off runs, wider absorber-screen states, a cold-corner test.

Earlier drafts, the decisions log, the referee review (17 points) and the outside reviews are in git history:
`git show 3d73562:methods/drafts/<file>`. The version of this file before the short rewrite is at commit
`67deb8c`.
