# Extensive methods: the detail behind methods.md

- This is the long form of `methods.md` as it stood at commit `a686d85`: the measured numbers, the sources and
  the notes on single visits behind each rule.
- `methods.md` holds the rules. Where the two differ, `methods.md` wins.
- Since it was written the sample went from 20 planets to 15: data with no paper by its own team are not
  used. WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b moved to "Planets that could still be added". The
  text below still describes the 20.
- A new measurement or note goes here, under the heading of its rule, or in the records file that heading names.

- Numbers are tagged [M] measured, [E] estimated or [I] inferred.
- A visit is written program/observation.

## Sample

- The sample is 20 transiting planets with measured masses from 0.05 to 2 MJ and equilibrium temperatures from
  700 to 2000 K, around stars hotter than 4000 K.
- It is centred on public JWST NIRSpec and NIRCam transit spectra that cover 3.9-4.6 um, where SO2 and CO2 absorb.
- Published NIRISS SOSS and MIRI LRS spectra are included where they exist.

### Cuts

- The mass is a measurement between 0.05 and 2 MJ.
  - An upper limit does not count.
  - There is no cut on mass precision, because a 15 % cut would remove NGTS-2b.
  - The 0.05 MJ floor has no recorded derivation. It sits below HAT-P-26b (0.059 MJ, 18.6 Earth masses) and
    TOI-1130b (0.062 MJ, 19.8 Earth masses), just below Neptune (0.054 MJ), and above GJ 3470b (0.044 MJ).
- The equilibrium temperature is between 700 and 2000 K.
  - It is Teq = Teff / sqrt(2 a/R*), which assumes zero albedo and full redistribution.
  - a/R* is the Archive composite value, or a / R* when that is missing.
- The host is hotter than 4000 K, because M dwarfs have a different UV field and stronger spots.
- The planet has a public JWST NIRSpec or NIRCam transit over 3.9-4.6 um.
  - Only transits of the named planet count. Eclipses and transits of other planets in the system do not.
  - A published spectrum is not needed, because we reduce every NIRSpec and NIRCam transit ourselves.
- The planet's own paper does not find strong starspot contamination ("Starspots").

### Ranking

- The planets that pass were ranked by four things: the sulfur information expected (one scale height against
  the bin error near 4 um), mass precision, wavelength coverage, and how they cover the population.
- The sample was fixed before any sulfur result was seen. Detections played no part in the ranking.
- A planet whose S/O turns out to be an upper limit or unconstrained stays in.

### The two masses

- The search cut uses the Archive composite mass.
- The fit fixes the mass at the most precise published value (`records/planet_parameters/mass_most_precise.csv`):
  0.452 MJ for WASP-94Ab, 0.746 for HAT-P-30b and 0.059 for HAT-P-26b.
- The 15 planets with a row in that file pass the cut on both values (0.059-1.15 against 0.062-1.13 MJ) [M].
- WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b have no row yet.

### Search

- The search used the Exoplanet Archive composite table and MAST, queried on 10 Dec 2026
  [M, `records/planet_selection/`].
- It went through these stages:
  1. 4831 transiting planets were screened (Archive composite table).
  2. 804 pass the mass, Teq and host cuts (`cuts_1to4.csv`).
  3. 30 of them have a public JWST transit of the planet over 3.9-4.6 um (`candidates.csv`, `build_out.txt`).
  4. 4 more have public data at a phase that is neither transit nor eclipse (the same files).
  5. These 34 candidates are the 20 in the sample, 5 reserves, 6 left out and 3 not confirmed as transits.
- Of the 804 planets, 116 have a mass from a mass-radius relation and 19 have none. None of these is in the
  sample.
- The scripts do not read the Archive mass-limit flag, but the 20 planets and 5 reserves all have flag 0
  [M, Archive query of 14 Dec 2026].
- The search counts a visit as a transit when its midpoint is within 0.1 in phase of mid-transit.
- The reduction then checks each visit's own light curve (`data/inhouse_reductions/manifest.csv`).

### The 20 planets

- The 20 were chosen from the ranked table of 13 Dec. The first 13 already had retrieval specs, and the last
  seven were added.
- Mass, radius, Teq and host Teff are from the Archive composite table
  [M, `records/planet_selection/candidates.csv`].
- **In house** is the NIRSpec and NIRCam visits, which hold the 4 um sulfur band. We reduce these 26 visits
  ourselves. The paper in brackets has the published spectrum that ours is compared with.
- **Published data used** is the NIRISS SOSS and MIRI LRS spectra that their authors released. They go into the
  fit as published.
- **Non-public data** is the NIRISS SOSS and MIRI LRS data with no public spectrum, so they are not in the fit.
  - For the bold entries the raw data are public and only the spectrum is not. The named person could send it.
  - The other entries are still proprietary.
- Every visit, with its date and status, is in `records/planet_selection/all_jwst_visits.csv` [M, MAST]. The
  literature behind each entry is in `records/planet_selection/literature_status.md` [I, checked 14 Dec 2026].

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) | In house (compared with) | Published data used | Non-public data |
| --- | --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 | F322W2 1366/2 (Ahrer et al. 2023); G395H 1366/3 (Alderson et al. 2023; Carter et al. 2024); PRISM 1366/4 (Rustamkulov et al. 2023; Carter et al. 2024) | SOSS 1366/1 (Feinstein et al. 2023; Carter et al. 2024); MIRI 2783/1 (Powell et al. 2024) |  |
| WASP-94Ab | 0.500 | 1.58 | 1502 | 6170 | G395H 3154/1 (Ahrer et al. 2025) | SOSS 5924/4 (Mukherjee et al. 2026) |  |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 | F322W2 1274/2 and F444W 1274/3 (Xue et al. 2024) | MIRI 2667/51 (Chubb et al. 2026) | **SOSS 9709/13 (ask Sing)** |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 | G395H 1312/3 (Gressier et al. 2025) |  | **SOSS 1312/1 (ask MacDonald or Lewis)**; **MIRI 1177/6 (ask Alderson or Greene)** |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 | F322W2 1633/4 and F444W 1633/5 (Fu et al. 2024; Zhang et al. 2025) |  | **MIRI 2001/1 (ask Min)** |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 | G395M 1281/2 (Crouzet et al. 2025) | SOSS 1281/3 (Heinke et al. 2026); MIRI 1281/1 (Heinke et al. 2026) |  |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 | G395H 3838/4 (Kirk et al. 2025) |  |  |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 | G395H 3838/5 (Claringbold et al. 2026) |  | **SOSS 5924/6 (ask Sing)** |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 | G395M 2062/3 (Mayo et al. 2025) | SOSS 2062/4 (Mayo et al. 2025) |  |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 | G395H 4082/1 (arXiv:2604.05049) | SOSS 2734/2 (Radica et al. 2023; Wang et al. 2026) |  |
| Kepler-12b | 0.432 | 1.75 | 1485 | 5947 | PRISM 3969/1 and 3969/5 (Holmberg et al. 2026) |  | MIRI 7849/4, 7849/7 (proprietary until 2027) |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 | G395H 3385/2 (Barat et al. 2026) | SOSS 3385/4 (Barat et al. 2026) |  |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 | G395H 3838/3 (Fairman et al. 2026) |  | **SOSS 5924/5 (ask Sing)** |
| WASP-69b | 0.260 | 1.00 | 971 | 4792 | G395H 3712/1 (none) |  | **SOSS 5924/2, figure only (ask Wang)**; **MIRI 3712/2 (ask Cubillos)** |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 | G395H 5924/8 (a figure only, Ashtari et al. 2026) |  | **SOSS 1201/3 (ask Schmidt or Lafreniere)**; **MIRI 2950/1 (ask Waters)** |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 | F322W2 1185/2 (Bell et al. 2023); F444W 1185/103 (a figure only, Triantafillides et al. 2026) |  | **SOSS 5924/3, limb spectra only (ask Gascon or Sing)**; **MIRI 1177/1, figure only (ask Triantafillides)** |
| WASP-131b | 0.273 | 1.23 | 1464 | 5990 | G395H 9709/10 (none) |  |  |
| WASP-63b | 0.370 | 1.41 | 1529 | 5550 | G395H 5924/9 (none) |  | **SOSS 2113/5 (ask Espinoza)** |
| HATS-72b | 0.125 | 0.72 | 740 | 4656 | PRISM 5924/10 (none) |  | MIRI 7849/1 (proprietary until 2027) |
| WASP-6b | 0.467 | 1.12 | 1148 | 5438 | PRISM 5924/16 (none) |  |  |

### Planets that could still be added

- Five reserves pass every cut and rank below the 20. None is added for now. Each would add one or two visits
  to reduce.
- The notes come from the ranked table and were not rechecked
  [I, `git show 3d73562:methods/drafts/sample_ranking_codex_2026-12-13.md`].
- In rank order:
  1. **WASP-127b** (0.165 MJ, Teq 1422 K, host 5620 K; G395H 2437/1). It was in the sample. About 10 % of the
     star's flux is in the slit, and its reduction fails the bar on NRS2.
  2. **HAT-P-11b** (0.079 MJ, 805 K, host 4653 K; G395H 4105/1 and 4105/2). It has two bright visits and an
     active star.
  3. **TOI-4010c** (0.064 MJ, 905 K, host 4960 K; PRISM 5894/1 and 5894/2). The proposal predicts saturation in
     the blue. The ranked table gives 5894/1 to planet b and the search table to planet c; this is unverified.
  4. **HAT-P-65b** (0.554 MJ, 1824 K, host 5872 K; PRISM 3969/4 and 3969/6). It is near the hot edge, and its
     mass is known to 16.5 %.
  5. **TOI-2031 Ab** (0.800 MJ, 1357 K, host 6490 K; G395H 9025/4). Its mass is known to 28.8 %, and the fit
     fixes the mass.
- Three more planets pass the Teq and host cuts, but none of their public visits is confirmed as a transit of
  the planet. Their light curves would settle it.
  - HIP 67522c (0.069 MJ, an upper limit; 917 K, host 5675 K): G395H 2498/1 at catalogue phase -0.32.
  - TOI-849b (0.132 MJ, 1932 K, host 5257 K): G395M 5967/2, 5967/3 and 5967/11 at phase +0.35.
  - WASP-47b (1.177 MJ, 1264 K, host 5565 K): G395H 3615/1 and 3615/2 at phases -0.24 and -0.19.

### Planets left out

- Five planets pass every cut and are left out, so adding one of them would change a sample rule.
  - WASP-107b (0.104 MJ, 734 K, host 4425 K; G395H 1224/3, F444W 1185/9): its paper prefers spots at 5.2 sigma.
  - WASP-52b (0.460 MJ, 1301 K, host 5000 K; G395H 3969/3): its paper prefers spots at 3.8 sigma on G395H.
  - HAT-P-18b (0.175 MJ, 847 K, host 4870 K; G395M 5844/1): its paper prefers spots at 5.8 sigma on NIRISS.
  - TrES-4b (0.780 MJ, 1784 K, host 6200 K; G395H 3838/1): its published masses differ by a factor of 1.85, and
    the fit fixes the mass.
  - WASP-17b (0.780 MJ, 1546 K, host 6550 K; G395H 1353/3): it needs H-, which the model does not have.
- DS Tuc Ab (under 1.30 MJ, 851 K, host 5428 K; G395H 6670/1) fails the mass cut: its Archive mass is an upper
  limit (flag 1) [M, 14 Dec 2026].
- Some planets with public data in the band miss one cut. Their transit status was not checked
  [M, `records/planet_selection/near_miss.txt`].
  - Five PRISM targets have hosts below 4000 K: TOI-3757b (3913 K), HATS-75b (3790 K), HATS-6b (3724 K),
    TOI-3714b (3660 K) and TOI-5205b (3430 K). GJ 3470b also fails the mass floor.
  - KELT-7b (2041 K, G395H) and WASP-19b (2113 K, PRISM) are too hot.
  - NGTS-10b (2.16 MJ, PRISM) and HAT-P-14b are too massive.

## Data

- The table in "The 20 planets" gives the data of each planet, by instrument.
- Six planets have no published NIRISS or MIRI spectrum in the fit: HAT-P-26b, HD 189733b, WASP-15b, HAT-P-30b,
  Kepler-12b and NGTS-2b.
- The seven added planets do not yet have their published inputs, system numbers or specs.

### Who to write to

Public data with no spectrum we can download, most useful first [I]:

1. WASP-80b MIRI 1177/1: Triantafillides. The spectrum is a figure only (arXiv:2604.13168), with the data
   promised at final submission. The same paper has the F444W 1185/103 spectrum, which we want to compare with.
2. WASP-69b MIRI 3712/2: Cubillos. The same program has G395H 3712/1, which we want to compare with.
3. WASP-69b SOSS 5924/2: Wang. The spectrum is a figure only (Wang et al. 2026, arXiv:2608.19756, submitted).
4. HAT-P-26b MIRI 1177/6 and SOSS 1312/1: Alderson and MacDonald (both in prep.), or the PIs Thomas P. Greene
   and Nikole Lewis.
5. HAT-P-1b MIRI 2950/1: Rens Waters. HAT-P-1b SOSS 1201/3: Schmidt (in prep.) or the PI David Lafreniere.
6. HD 189733b MIRI 2001/1: Michiel Min.
7. WASP-80b SOSS 5924/3: Gascon (in prep.) or the PI David K. Sing. Only the morning and evening limb spectra
   are public (Fu et al. 2025).
8. HAT-P-30b SOSS 5924/6 and NGTS-2b SOSS 5924/5: David K. Sing.
9. WASP-63b SOSS 2113/5: Nestor Espinoza.
10. HD 209458b SOSS 9709/13: David K. Sing. It was observed on 2026-10-25, which is too recent to ask.

For comparison only, on visits we reduce ourselves:

- HAT-P-1b G395H 5924/8: Ashtari (a figure only, Ashtari et al. 2026).
- WASP-131b G395H 9709/10, WASP-63b G395H 5924/9, HATS-72b PRISM 5924/10 and WASP-6b PRISM 5924/16: David K.
  Sing. Fu et al. have a WASP-6b paper in preparation.

### Notes on single visits

- **WASP-39b SOSS and WASP-96b SOSS** each list two papers, and the manifest does not say which reduction the fit
  uses.
  - The manifest names no program either. Each match of a spectrum to a visit comes from the paper's text, or
    from the visit being the only one in that mode. The literature file marks which.
- **HD 209458b 2667/51** is the visit of Chubb et al. 2026 (arXiv:2606.00177, Zenodo 10.5281/zenodo.20089901).
  - It covers the ingress and 19 % of the transit, so the visit file flags it `neither`.
- **TOI-1130b** has transit timing variations, and the Archive ephemeris is stale.
  - The Archive puts the transit in 3385/2 at phase 0.45.
  - We use the mid-transit time measured from the 3385/2 light curve
    [M, `code/reduction_pipeline/targets.toml`].
  - Barat et al. 2026 date their transits of planet b to 20 Aug 2024 (G395H) and 24 Aug 2024 (SOSS). These are
    3385/2 and 3385/4, one period apart.
  - 3385/1 is a transit of planet c [M, `candidates.csv`].
  - 3385/3 falls 3.54 periods of planet b after 3385/4 and 25.00 periods of planet c before 3385/1, so we take
    it as a planet c visit [I]. Nobody has published it.
- **HATS-72b 2594/1** ends before the transit.
  - Its catalogue phase is -0.05, inside the 0.1 screen only because the period is 7.3 d.
  - Its MAST time span (JD 2460263.526-2460263.795) ends 4.5 h before the predicted ingress.
  - The Archive ephemeris gives mid-transit at JD 2460264.048, and it puts mid-transit in the middle of the
    PRISM visit 5924/10.
  - The 2594/1 light curve was not inspected [M, MAST and Archive, 14 Dec 2026].
- **WASP-39b 8017/1 and 8017/2** (G140H and G235H) are public NIRSpec transits that we do not reduce.
  - They have no published spectrum. The person to ask is Luis Welbanks.
  - No other planet has these modes, and NIRISS SOSS covers the band.
  - They are the one exception to reducing every public NIRSpec transit.
- **HAT-P-12b 6219/1** (MIRI LRS slit, 2025-03-26) is public and left out, because 1281/1 covers the band.
  - Its spectrum is a figure only (Dyrek et al. 2026, arXiv:2608.04110).
  - The MIRI reduction of 1281/1 in Heinke et al. 2026 is credited to Bouwman et al. in prep.
- **Three MIRI LRS visits are not public yet**: Kepler-12b 7849/4 (until 2027-06-13) and 7849/7 (until
  2027-07-29), and HATS-72b 7849/1 (until 2027-06-03).
- **Other archive rows** are not used: 16 eclipse visits, the short-wave images taken beside a NIRCam grism
  exposure, three MIRI IFU visits of HD 189733b, and Kepler-12b 7849/2 (flagged `neither`). They are listed in
  `records/planet_selection/literature_status.md` under "Archive rows not used".
- **Three papers carry date or program errors** [I].
  - Triantafillides et al. give the MIRI date as 2023 in one place (MAST: 2022).
  - Dyrek et al. write program 6215 once (MAST: 6219).
  - Maguire et al. 2026 date the HD 209458b NIRCam visits of program 1274 to 10 and 16 Nov 2022 (MAST: 10 and
    6 Nov).

- **HAT-P-26, a candidate companion star.** Piskorz et al. 2015 (arXiv:1510.08062, section 4.1.2 and Table 3)
  report a spectroscopic candidate of 4000 (+100/-350) K inside the 0.4 arcsec slit (under 54 au), just above
  their detection cut. They do not put it down to spots: the star is quiet (log R'HK -5.008).
  - It is not confirmed. Lucky imaging finds nothing outside 0.25 arcsec (Woellert & Brandner 2015,
    arXiv:1507.01938). The 1135-day radial-velocity series has no trend (Knutson et al. 2014, arXiv:1312.2954,
    Table 7). Gaia DR3 gives RUWE 1.04 and no second source within 15 arcsec
    (`records/planet_parameters/hatp26_companion/gaia_dr3_cone.csv`; Mancini et al. 2022, arXiv:2205.10549).
    None of these reaches inside 0.25 arcsec.
  - No paper with a spectrum of HAT-P-26b corrects for it or names it: Gressier et al. 2025 (JWST G395H,
    arXiv:2509.16082), Wakeford et al. 2017, MacDonald & Madhusudhan 2019.
  - The field corrects only a confirmed companion in the aperture, with a dilution factor. For a bound companion
    of HAT-P-14, Liu et al. 2025 (arXiv:2504.08903, section 4.6) bound the worst case and omit it.
  - The survey applies no correction. If the star is real and in the aperture, depths near 4 um are diluted by
    0.3 to 0.45 of their value [E, blackbody ratio]. Stated as a limitation.

## Reduction

- We reduce every public NIRSpec (G395H, G395M, PRISM) and NIRCam grism transit of the 20 planets with Eureka!,
  at R = 100, following the BOWIE-ALIGN recipe (Ahrer et al. 2026).
- This includes the four BOWIE-ALIGN planets (HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab). Their published Eureka!
  spectra are the known-answer references for the pipeline.
- NIRISS SOSS and MIRI LRS keep their published spectra.
- Every setting, with its source, is in `code/reduction_pipeline/RECIPE_USED.md`.

### Where a setting comes from

- **The baseline rule (decided by the maintainer).** The NIRSpec recipe is one fully published reduction: the
  BOWIE-ALIGN Eureka! reduction of WASP-15b (Kirk et al. 2025, Zenodo 14779026), for G395H and G395M. That record
  holds the control files of Stages 1-5, the Stage 1 images, the light curves and the spectra.
  - Our pipeline first reproduces its published spectrum from its own files
    (`records/reduction_checks/results.md` "WASP-15b baseline, first rung").
  - Each setting where ours differs is then measured as one step away from it. Ours stays only where a test shows
    that the baseline's value is defective.
  - The record's files are not always the ones behind its published products. Where they differ, the published
    product is what a test is compared with, and the difference is recorded.
  - WASP-166b (Mayo et al. 2025, Zenodo 14503925) is the G395M known answer. Its own recipe is not copied: it
    differs from the baseline in choices that do not depend on the grating.
- A setting the baseline does not state comes from the first of these that states it: the paper on that visit,
  that paper's control file, a value on which every BOWIE-ALIGN control file agrees, the Eureka! template.
- The templates in `code/reduction_pipeline/templates/` are brought to this rule in one reviewed change, after
  the baseline's rungs are measured. Until then `RECIPE_USED.md` lists the earlier source of each setting.
- **Choices that are ours.** No paper is behind these:

  1. a BIC difference of 10 to add the ramp;
  2. two screens that stop a visit with an unlisted step (trace width over 8, white-light residual over 10);
  3. a floor of 20 autocorrelation times on a chain, under which a visit stops;
  4. masking the WASP-80b crossing in the spectral fits, where the paper fits a spot;
  5. four settings where the BOWIE-ALIGN files agree and we differ: the Stage 2 wavelength correction, the Stage 3
     window, the least-squares tolerance and the prior shape.
     Under the baseline rule these four are measured again, as steps away from the WASP-15b files.
- Four numbers are ours, with no paper behind them:
  - the two tilt-screen limits;
  - the chain floor;
  - the width of the prior on a tilt step (0.1 in relative flux either way, about 35 times the one step fitted
    so far).
- The first three only stop a visit. None of the four shapes a spectrum.

### MIRI LRS past 10 um

- **The problem.** The published WASP-39b MIRI LRS spectrum (Powell et al. 2024, arXiv:2407.07965, program 2783)
  has "an abrupt decrease in the transit depth" at 10 um, which the paper calls unexplained.
- **What the paper says about the cause** (its text, read for this note):
  - The known shadowed-region systematic of MIRI LRS covers 10.6-11.8 um. The drop starts at shorter wavelengths, so
    if it is instrumental it is "a different source of detector noise or an artifact that is not currently well
    understood".
  - The background images of its three reductions (Eureka!, Tiberius, SPARTA) show no sharp change below the 10 um
    row of the detector.
  - If it is real, a cloud that turns thin past 10 um or a gas such as SiH or BeH could do it, but the abundances
    needed (about 1000 ppm) are far too high.
  - The paper's best model fits its Tiberius spectrum at chi-square 14.7 and its Eureka! spectrum at 45.4, for 28
    bins. The Eureka! one "reports much smaller measurement uncertainties". Tiberius did not extract as far red.
  - The retrieved abundances are "highly sensitive to the wavelengths considered". The paper keeps 5-12 um, because
    it finds no data-driven reason to cut the long end.
- **In our fit** (`wasp39b_all`, on the published Eureka! spectrum; numbers in vulcan-retrieval notes "Runs"):
  MIRI gives chi-square 47.1 for 28 bins, the model is above the data in all 8 bins past 10 um, and part of the
  free MIRI offset (-261 ppm) absorbs the tilt.
- **Checks before an in-house MIRI spectrum is accepted past 10 um.** They apply to every MIRI visit, not only
  WASP-39b:
  1. Compare our spectrum with each published reduction bin by bin, and report the pass bar below and above 10 um
     apart.
  2. Vary the background region and method, the extraction aperture and the number of trimmed first integrations,
     and show how much each moves the bins past 10 um.
  3. Show the detector images and the light curves past 10 um, with the shadowed region (10.6-11.8 um) marked.
  4. Run an injection-recovery test in the bins past 10 um.
  5. Look for the same drop in HD 209458b and HAT-P-12b. A drop in all three points to the instrument.
- **All three published reductions show the drop.** The weighted mean depth of 10-11 um minus that of 9-10 um is
  -1105 +- 280 ppm (Eureka!), -1032 +- 246 ppm (SPARTA) and -1117 +- 361 ppm (Tiberius) [M,
  `records/reduction_checks/miri_red_end/published_drop.log`]. So it does not come from one pipeline, and an
  in-house Eureka! reduction is expected to show it too. The chi-square difference above comes from the error
  bars and the coverage, not from the drop being absent in Tiberius.
- **Red limits in the literature** (the outside audit, `records/reduction_recipe_notes/reviews/field_audit_soss_miri.md`
  sections 6.3 and 6.4): 12 um (Powell et al. 2024; WASP-17b; HD 209458b), about 10.5 um (WASP-43b) and 10 um
  (GJ 1214b, Gao et al. 2023, arXiv:2305.05697; a WASP-39b retrieval, arXiv:2607.19579). There is no common
  limit. Both 10 um papers exist [checked on arXiv]; their sentences on the cut were not re-read here.
- **The audit's proposal.** Bins wholly inside 5.0-10.0 um for every planet in the fit, with the 5-12 um spectrum
  still extracted and reported. It keeps the SO2 bands near 7.7 and 8.5 um and gives up the silicate range.
  It lists ten tests (background, aperture, ramp, groups, EMI, odd and even rows, bin origin, shadowed region,
  injection, band contrasts) to pass on all three visits before the range is extended.
- **Rule (decided by the maintainer).** MIRI LRS bins enter a fit only if they lie wholly inside 5.0-10.0 um, for
  every planet. The 5-12 um spectrum is still extracted and reported. The range is extended only for every planet
  at once, after the audit's ten tests pass on all three visits.

### Published control files

- Published control files are in hand for WASP-39b F322W2, WASP-80b F322W2, WASP-39b Stage 4 (PRISM, F322W2,
  G395H), and the BOWIE-ALIGN reductions of WASP-15b and TrES-4b.
- None was found for G395M, for NIRCam F444W spectral fits, or for PRISM Stages 1-3.
- The BOWIE-ALIGN records of HAT-P-30b, WASP-94Ab, NGTS-2b and KELT-7b are in hand. Only the HAT-P-30b record
  holds Eureka! control files.
- The BOWIE-ALIGN files are not one recipe, and every Stage 3 value of ours lies inside their range.
- The two detector files of one reduction also differ: the HAT-P-30b NRS1 and NRS2 files disagree on seven
  settings. A control file is the last saved state of one detector's run.

Decisions on the G395H recipe (the maintainer accepted the recommendations):

1. The four settings on which every published file agrees are adopted, so none of them is a choice of ours:
   - the Stage 2 wavelength correction is on. It moves wavelengths by 0.012 nm at most, against bins 28-52 nm
     wide [M], so this changes no result; it is adopted to match the files;
   - the Stage 3 window ends at column 2040;
   - the least-squares tolerance is 1e-6;
   - the priors are Normal: Rp/R* N(catalogue value, 0.01), baseline offset N(1, 0.05), slope N(0, 0.01), error
     multiplier N(1.1, 1).
2. The centre of the Rp/R* prior is the catalogue value. The files use a rounded catalogue value, and the
   TrES-4b files carry the WASP-15b value (0.09 for a planet at 0.105). The pull of this prior on a channel
   depth is a few ppm [E: channel error on Rp/R* about 0.0005, prior width 0.01].
3. The chains stay at 50 walkers and 3000 steps with 1000 burn-in, for the white-light and channel fits. The
   HAT-P-30b paper's text gives these; its files have 5000 steps and 100 or 50 walkers. Text outranks a file.
4. Where the detector files of a reduction disagree, we keep the NRS1 value or the Eureka! default: trace mask
   10 pixels (also the paper's text), saturation step on, median background, `median_thresh` 5, no clipping of
   the unbinned light curves (the paper's text names the binned ones only), least-squares start on.
5. `ignore_low` stays unset on NRS2. All six published Stage 1 files have 600 there, which holds the trace mask
   at its column-600 position over the first 600 columns, where NRS2 has light [I, from Eureka!'s
   `group_level.py`; not measured].
6. Each adopted setting was measured on HAT-P-30b 3838/5 before the templates changed: the base run, then one
   change at a time, each compared with the base and with the published Eureka! spectrum. The four together move
   the bins by 1.6 ppm (median) and 0.13 bin errors at most, which is the size of the chain noise (1.7 ppm) [M,
   `records/reduction_checks/results.md` "The four settings adopted from the published control files"].
7. The G395M window ends at column 2040 too. No G395M control file is published; 5.17 um falls on that column and
   the bins end at 5.144 um, so no bin changes [I, from the wavelength map].
8. The six visits reduced before this are reduced again from raw data on the new templates.

### Two repairs of Eureka! 1.4

- The gain map. Eureka! 1.4 cuts the CRDS gain map one row and one column away from the science subarray. The
  driver cuts it at the plain difference of the two `SUBSTRT` keywords, as jwst's `reffile_utils` does and as
  Eureka! does after 1.4 (its issue 901).
- The median-frame outlier test. Eureka!'s `median_thresh` test changes no pixel of a NIRSpec frame, because the
  row statistics become NaN in a row that holds a masked pixel, and every row holds one. The driver makes the
  call use statistics that ignore NaN, so the test runs on every row, with the call's five passes.
  - This one has no precedent in a published Eureka! reduction. Eureka!'s issue 903 proposes it; its developers
    keep the shipped statistics as the default and plan to make the statistics a setting. The BOWIE-ALIGN papers
    mask bad columns by hand instead, and Crouzet et al. 2025 find bad pixels with a running median along rows.
  - The reason to adopt it: a hot pixel that no data-quality flag marks sat on the HAT-P-12b trace and lowered one
    published-grid bin by 3.8 sigma. The repair removes it; the gain repair alone does not.
  - The baseline visit shows the same: on WASP-15b two unflagged hot-pixel columns (subarray columns 770 and 1861
    of NRS1) have depths 2000 ppm below their neighbours as shipped, and the repair restores them. The published
    spectrum is about 70 ppm low in those two bins [M, `records/reduction_checks/baseline_w15/repair_bins_nrs1.log`].
  - **Decided by the maintainer: both repairs are on.** Against the baseline they add 8 to 14 ppm of scatter per
    bin on WASP-15b, and the two largest steps are traced to those hot pixels.
  - The reason they go together: on the misplaced gain map, the clip alone made several columns 23 to 39 % noisier.
  - What the safety rests on: `p7thresh` 60. At 10 to 20, a profile that the clip changed can make a column flip
    between two flux levels (issue 903).
- `median_thresh` stays 5. The published files have 3 and 5; with the test shipped as it is, neither value acted.
- Numbers: `records/reduction_checks/results.md` "Bad pixels in the extraction".
- Every public Eureka! NIRSpec spectrum made with release 1.4 or earlier carries the gain cut, and none ran the
  outlier test. HAT-P-30b's spectrum moves by 3 to 5 ppm per bin under the repairs, so the known-answer
  comparison with the BOWIE-ALIGN Eureka! spectra still holds.

- The full list, with each value, is in `records/reduction_recipe_notes/public_control_files/SOURCE.md`.

### Orbit

- Each detector's white light curve is fitted alone for the mid-transit time, a/R*, inclination, Rp/R*, baseline
  and error multiplier.
  - The spectral fits of that detector then hold its mid-transit time, a/R* and inclination fixed.
  - The white-light fit is Eureka!'s own (`white_fixed`).
  - This is what BOWIE-ALIGN does (WASP-15b, TrES-4b, WASP-94Ab, KELT-7b, HAT-P-30b).
  - Analyses that combine data sets share one orbit instead (Carter, May et al. 2024 for WASP-39b, the GJ 1132b
    papers, the WASP-96b paper), and the outside review recommended that.
  - The HAT-P-30b paper tested a joint fit. Its spectra moved by 32 ppm on NRS1 and 26 ppm on NRS2 with no
    change of shape, and the free offset per group absorbs such a shift
    [I, `records/reduction_recipe_notes/recipe.md`, `reviews/field_audit_g395.md`].
- Each visit is fitted alone, including those of the planets with several visits (WASP-39b, Kepler-12b,
  HD 189733b, HD 209458b, WASP-80b).
  - The public control files do this.
  - The Kepler-12b paper fits its two visits jointly, and Carter, May et al. 2024 fit seven light curves
    jointly.
  - The HD 189733b, HD 209458b and WASP-80b papers were not checked.
- All orbits are circular.
  - Barat et al. 2026 fix a small eccentricity for TOI-1130b. Other papers were not checked for this.

- **A visit without a complete transit.** HD 209458b MIRI 2667/51 holds the ingress and 19 % of the full transit
  (Chubb et al. 2026, arXiv:2606.00177, section 2). Published practice, each read in
  `records/reduction_recipe_notes/downloads/`:
  - Chubb et al. 2026, section 3.3: period, inclination 86.71 deg, a/R* 8.78 and the mid-transit time
    2460140.48408 are fixed; the paper names no source for them. Its retrieval uses the spectrum, and needs a
    "relatively large shift" against NIRCam that it links to the partial transit (section 4.3).
  - HIP 67522 b (arXiv:2409.16355, no egress): priors on a/R* and inclination from TESS.
  - TOI-125 c (arXiv:2609.35607, first 70 % of the transit): the orbit fixed from a global fit.
  - GJ 357 b (arXiv:2505.24462, no ingress): a prior on the mid-transit time from the ephemeris; with wide priors
    the orbit came out wrong by more than 3 sigma.
  - WASP-17b with STIS (arXiv:2203.02434, no egress): a/R* and inclination fixed to literature values.
  - No paper measures the bias of the spectrum from a partial transit.

### Light curves

- The baseline is a line in time, with an exponential ramp added where the white light curve prefers it by a BIC
  difference above 10.
  - The ramp is nested in the line, and the threshold is the same for every visit.
  - The Kepler-12b and HD 189733b papers fit a ramp, and the public control files use one on 24 of 84 fits.
  - The threshold of 10 is ours.
- Each light curve has a fitted error multiplier.
  - Pipeline errors count only photon noise, and real light curves are about 1.3 times noisier.
  - The retrieval adds no further inflation.
  - Every published BOWIE-ALIGN fit file in hand has the same multiplier free [M].
- The fits use emcee with 50 walkers, 3000 steps and 1000 burn-in steps, for the white-light and the channel
  fits.
  - These are the values of the HAT-P-30b paper, which states them for the white-light fit. Using them for the
    channels is our choice.
  - The published files use 50 x 1000, 40 x 2500 and 450 x 20000, so our length is inside the range in use.
  - The kept chain is 26-31 autocorrelation times long for the white-light fits of the two visits checked, and
    at least 36 for their channels [M]. The earlier joint fit gave 16-33. emcee advises 50 for a trusted
    estimate.
  - At this length a white-light median carries sampling noise of about 0.05 sigma [E].
  - The driver refuses a fit under 20 autocorrelation times. A white-light fit under 20 stops its visit.
  - The estimate saturates on a short chain: a chain only one autocorrelation time long still scores about 11
    [M, `code/reduction_pipeline/tests/test_driver.py`].
- The outlier threshold in the extraction (`p7thresh`) is 60.
  - The published files disagree: 60 in both WASP-15b reductions, 5 in TrES-4b, and 10 on 45 visits of the
    white-light set.
  - We keep 60 because it is the value of the WASP-15b reduction behind the BOWIE-ALIGN summary spectra, and of
    the official template.
  - The value 5 has not been tested against 60 yet.
- The bins are at R = 100.
  - G395H uses the published R = 100 edges of the HAT-P-30b files.
  - G395M, PRISM and NIRCam use constant R = 100, or native bins where the resolution is below 100.
  - A bin that is less than half covered is dropped.
- Limb darkening is fixed, from 3D stellar models.
- A bin more than 5 sigma from the median of its six neighbours is listed but never dropped, because no
  published reduction drops a bin this way.
- PRISM is reduced like the other NIRSpec modes, following the published PRISM reductions.
  - Kepler-12b, HATS-72b and WASP-6b have no other mode over 3.9-4.6 um.
  - A saturated ramp is not recovered.
  - For WASP-39b we drop the bins that overlap the partly saturated 0.63-2.06 um range of Carter, May et al.
    2024.
  - For HATS-72b and WASP-6b the range is measured from the visit's own saturation flags.
- Where the planet crosses a spot, the affected times are masked.
  - This cleans the light curve. It is not a spot model, and no starspot correction is applied anywhere.
  - HD 189733b F322W2 is masked as in Fu et al. 2024 and Zhang et al. 2025.
  - WASP-80b F444W is masked in the white-light and the spectral fits, with the window set from the white-light
    residuals and stated.
  - The paper (arXiv:2604.13168, Sec. 3.5) reports occulted spots just before egress. It masks them in its
    broadband fit. In its spectral fits it fits a Gaussian spot, or three spots with the fleck model in its
    Eureka! fits. It gives no times.
  - The paper says the spot's effect on the NIRCam spectrum is "a wavelength-independent offset". Our free
    offset per group absorbs such an offset, so masking loses nothing the fit uses.
  - The paper finds the spot times from the F210M short-wave photometry, which we do not download.
  - Bell et al. 2023 report no crossing in the WASP-80b F322W2 visit.
  - A crossing is an occulted spot, so it does not make a planet fail the spot rule in "Starspots".

- **Correlated noise.** The ratio beta is the scatter of the binned residuals times the square root of the bin
  size, over the unbinned scatter; the driver takes the median over bins of 2, 5, 10, 15, 20 and 30 minutes (the
  binning test of Pont et al. 2006, astro-ph/0608597). It is listed and changes no error.
  - Kirk et al. 2025 and Mayo et al. 2025 inspect the binning curve and inflate nothing. Bennett et al. 2025
    (arXiv:2508.10579) inflate each channel's error by it.
  - White-light values measured: 1.67 on WASP-166b, 1.19 and 1.12 on HAT-P-30b
    (`records/reduction_checks/red_noise/white_beta.log`).
  - The maintainer chose to list it, with no inflation and no stop.

- **Clip of binned light curves: 5 sigma for every visit (decided by the maintainer).** The published WASP-15b
  light curves mask the points of a 3 sigma clip (box of 5), which neither the paper nor the record's files state.
  That visit's published Stage 1 flagged no cosmic rays in the baseline after the transit, and the clip moves the
  mean depth by 21 to 27 ppm there. The published HAT-P-30b light curves mask 1 point of 56,425, as 5 sigma does
  [M, `records/reduction_checks/baseline_w15/mask_rule.log`, `published_mask_counts.log`].
- **Bad detector columns: one automatic rule (decided by the maintainer).** Eureka!'s column test at its default
  (7 sigma on the scatter of each column, box of 21), plus each column that holds a pixel flagged DO_NOT_USE in
  every integration within one row of the trace, and the column on each side of it. No column is masked by hand.
  - The baseline's Eureka! version has no column test, and the baseline's value fails: on WASP-166b the bin at
    3.465-3.483 um reads 3346 +- 40 ppm without a column mask, against the published 2857 +- 56 ppm.
  - With the rule it reads 2861 +- 49 ppm, and with the 10 columns Mayo et al. 2025 masked by hand 2874 +- 52 ppm.
    HAT-P-30b still passes with the rule [M, `records/reduction_checks/outlier_bins/column_rule.log`].

### Tilt events

- A mirror tilt shows as an abrupt change in the width of the spectral trace and a jump in flux.
- We treat it as the WASP-39b G395H paper does (Alderson et al. 2023): the model has a constant flux offset
  after the event, and the affected integrations are removed.
- Events are listed by hand in `code/reduction_pipeline/targets.toml`, each with its source. No guide-star tool
  is used.
- WASP-39b 1366/3 has the one event so far. We remove three integrations, 270-272.
  - The paper says the event affects about 3 integrations. Two of its fits, one of them with Eureka!, remove
    "the three integrations during the tilt event". Another of its Eureka! fits removes only the first.
  - The paper gives no integration number. Our white light curve drops at integration 270.
  - Integrations 271 and 272 are within the noise. The first six reductions removed only 270.
- The step time is fixed at the first removed integration.
  - With those integrations gone, any step time inside them gives the same model.
  - The KELT-7b paper (BOWIE-ALIGN, Eureka!) fits the step time and removes nothing.
- Two screens stop a visit that has a step nobody listed. Neither fits anything
  [M, `code/reduction_pipeline/white_fit.py`].
  - The trace-width screen has a limit of 8. The WASP-39b event scores 12.1 on NRS1 but only 3.3 on NRS2. The
    largest score on the seven visits with no reported event is 6.2 (TOI-1130b NRS2). The width alone therefore
    cannot clear a visit.
  - The white-light residual screen has a limit of 10. The WASP-39b event scored 36.8 and 22.7 with the step
    left out of the model (measured with one integration removed). With the step fitted, the largest score left
    is 3.5 and 3.9.
  - The screens do not see the first and last 30 integrations, a step under about 800 ppm, or a listed
    integration that is a few integrations off
    [M, `records/reduction_recipe_notes/reviews/driver_review.md`].
  - No paper uses an automatic rule. We also look at Eureka!'s white-light figure of every visit.

### Accepting a spectrum

- Each of our spectra is compared with a published spectrum of the same visit, after one constant per group is
  fitted.
- It passes when all three of these hold:
  1. the median absolute difference is under 0.5 sigma;
  2. under 5 % of bins lie beyond 2 sigma;
  3. the error ratio is between 0.7 and 1.4.
- HD 189733b is compared with the uncorrected spectrum of Zhang et al. 2025.
- A failed comparison stops the planet with an explicit error.
  - The cause is found with a test that reproduces the difference or shows which reduction is wrong.
  - The maintainer then decides which spectrum the planet uses.
  - Until then the planet keeps an interim spec, which is a retrieval set-up on published data.
- A visit with no published spectrum is accepted when all three of these hold, after a literature search. Its
  result is marked "no published comparison".
  1. The same recipe and mode passes a known-answer test on another planet: the four BOWIE-ALIGN planets for
     G395H, WASP-39b for PRISM, WASP-39b and HD 209458b for NIRCam.
  2. A spectrum injected into that visit is recovered.
  3. The visit's light-curve checks are listed: the residual scatter, how it falls with binning, the error
     multiplier and the dropped bins.

### Building the fit input

- Each visit and detector is its own offset group. The fit integrates over a shift of +-600 ppm per group, with
  the bluest group as the reference.
- Where two modes overlap, the one with smaller errors over the overlap is kept and the other is cut there. We
  do not keep both, because mode-to-mode offsets can depend on wavelength.
- The blue edge is 1.02 um for every fit. An edge at 1.6 um would lose the 1.15 and 1.4 um water bands and the
  haze slope.
- Our modes are at R = 100, and published modes keep their published resolution, as in Dubey et al. 2026.
  - Published spectra are not rebinned: BOWIE-ALIGN reach R = 100 from raw data, and Davey et al. 2025 find that
    binning loses information in cloudy spectra.
  - A common grid is used for plots only.
- A published file that one of our spectra replaces moves to `superseded_published/` in its data folder. No spec
  points to one.
- Host parameters are from the Archive composite table.
- The planet mass and a/R* are the single most precise Archive measurement.
  - That a/R* sets Teq, the irradiation and the stellar flux in the fit.
  - The white-light a/R* is used only inside the reduction.

### Results so far

- Six visits were reduced with one orbit shared by the two detectors. All six are rerun with the detectors
  fitted alone before any is final.
- Four pass the comparison: HAT-P-26b and WASP-39b (G395H), HAT-P-12b and WASP-166b (G395M).
- TOI-1130b failed against the published errors, which carry no inflation. With the paper's own inflation of
  1.38 it passes (0.46 and 0.44 sigma). It uses our spectrum.
- WASP-96b failed against the paper's exoTEDRF table and passes against the paper's own Eureka! reduction (0.08
  and 0.39 sigma). It uses our spectrum.
  - One difference is unexplained: our depths are 48 ppm (NRS1) and 124 ppm (NRS2) above the exoTEDRF table. The
    free offset per group absorbs it.
- HAT-P-30b, the earlier known-answer reduction, agrees with the published bins to 0.25 and 0.32 sigma.
- The driver with separate detector fits was checked on HAT-P-12b and WASP-39b, and both pass.
  - On WASP-39b the two detectors give mid-transit times 8 s apart, which is 3.0 sigma.
- The driver handles G395H and G395M so far.
- No published reduction was found for the PRISM visits of HATS-72b and WASP-6b, or for the G395H visits of
  WASP-69b, WASP-131b and WASP-63b. HAT-P-1b's exists only as a figure [I].
- The numbers behind each line are in `records/reduction_checks/results.md`.

## Atmospheric model and retrieval

Every planet is fitted with the same model. Its parameters and priors are:

1. **Metallicity:** 0.1-300 x solar, log-uniform. This leaves room for Neptune-mass planets.
2. **C/O:** 0.025-0.70, uniform. The prior shape is from Ahrer et al. 2026, and the edges are ours.
3. **S/O:** 0.01-100 x solar, log-uniform. It is the science target.
4. **Kzz:** constant with height, 1e7-1e12 cm^2/s, log-uniform.
5. **Guillot Tirr:** 0.4-1.4 x sqrt(2) Teq, because 1D limb fits run cooler than Teq. There is no reweighting.
6. **Guillot log10 kappa_IR (cm^2/g):** -4 to 1. The -4 floor is from Line et al. 2013.
7. **Guillot log10 gamma:** -3 to log10 2, which allows mild inversions.
8. **Guillot Tint:** 100-700 K. The top is from Thorngren et al. 2019. The interim runs used a 200 K floor, the
   grid floor of Welbanks et al. 2024. The reasons for 100 K are under "The Tint floor" below.
9. **Radius at 1 mbar:** +-20 %, as in Ahrer et al. 2026.
10. **Power-law cloud** (every planet): log10 kappa from -7 to 1 at 3.5 um, slope 0-6.
11. **Mie cloud** (fits with MIRI): log10 mass fraction -11 to 0, log10 radius -3 to 1 (um), width 0.5.
12. **Offsets:** +-600 ppm per group, integrated out. Measured JWST offsets reach 282-482 ppm.
13. **Mass:** fixed.

### Chemistry, radiative transfer, temperature

- The chemistry is VULCAN 3 with the 2025 SNCHO network, from 100 bar to 1e-8 bar, with rtol 0.2 and a step
  limit of 10000 (`count_max`).
- The radiative transfer has 100 layers from 10 bar to 1e-8 bar. It uses correlated-k opacity on ExoMolOP
  tables, plus a CS2 table built from HITRAN.
- The model has one column at 83 deg at the terminator, with `f_diurnal` 1.0, for every planet.
- The model has no H-, which is far too rare to matter below about 1800 K [E, Saha].
- The temperature profile is the Guillot form, because Kzz is read where the chemistry freezes out.
  - A profile that leaves the opacity tables is rejected, never clipped.
  - Between 47 % and 73 % of prior draws survive [M], and each run reports its fraction.
- The chemistry bottom is 100 bar and Tint is at least 100 K.
  - A 10 bar bottom moved the WASP-39b spectrum by up to 583 ppm.
  - At Tint of 300 K and above, a 1000 bar bottom changes it by at most 10 ppm.
  - Some error is accepted for a cold deep column with strong mixing, because the upper atmosphere matters more
    here.
- **The Tint floor.** It is 100 K, decided on two tests.
  - *What the 100 bar bottom costs* [M, `records/retrieval_method_checks/grid/tint_floor/summary.txt`]: 100
    against 1000 bar on WASP-39b and HAT-P-12b, for a cold deep column (log10 kappa -2, log10 gamma -0.5), at R = 100,
    with a free offset per band removed. Values are for WASP-39b, then HAT-P-12b.
    - Kzz 1e12, NIRSpec band (2.8-5.2 um): 74 and 91 ppm at Tint 100 K, 110 and 61 at 150 K, 83 and 146 at 200 K,
      under 6 at 300 K. The 200 K floor did not protect this band.
    - Kzz 1e12, SOSS band (1.0-2.8 um): 138 and 111 ppm at 100 K, 29 and 36 at 150 K, 37 and 10 at 200 K.
    - Kzz 1e12, the SO2 band (3.9-4.2 um): 29 ppm or less at every Tint.
    - Kzz 1e9, HAT-P-12b: 26 ppm or less at 100 K, 11 or less above.
    - Kzz 1e9, WASP-39b: the pairs differ by 16-50 ppm at 150-300 K. At 300 K the deep abundances are equal, so that
      difference (up to 38 ppm) is two certified states of one column, not the bottom. It is the noise floor of
      this comparison. The 100 K pair did not certify at 100 bar.
    - The hot deep column the WASP-39b fit prefers (log10 kappa -0.38, log10 gamma -2.16), at Tint 100 K: under
      0.5 ppm.
    - The coldest corner of the prior (log10 kappa -4) is not this column. It was 398-628 ppm wrong at Tint 300 K
      with Kzz 1e12, and is unmeasured at 100 K.
  - *What a lower floor does to the WASP-39b fit* [M, `records/retrieval_method_checks/starts/cold_rows/summary.txt`]:
    the 200 posterior rows of the run's failed cold check, solved cold again in one batch, and the same rows with
    Tint moved to 175, 150, 125 and 100 K.
    - At the run's own Tint (below 250 K for 184 of the 200 rows), 152 certify cold. The run's own check had 154.
      All 48 lost rows end at the step cap, and all have Kzz below 7e9 cm^2/s. 43 of them have T(100 bar) at or
      above 3700 K: the lost rows are hot deep columns with weak mixing.
    - At 175, 150, 125 and 100 K, 193, 191, 190 and 188 certify. 43 or 44 of the 48 lost rows are among them.
    - For most rows the likelihood hardly changes: the median change is -0.06, -0.08, -0.14 and -0.17. A tail of
      rows loses much more (5th percentile about -12 to -17), because only Tint was moved and nothing was refitted.
    - The run's own profile agrees: the best log likelihood is within 0.4 of the maximum in every Tint bin from 200
      to 250 K, and falls by 2 at 250-275 K and by 6 at 300-350 K. The best cold log likelihood of the 200 rows is
      1379.19 at the run's Tint and 1379.27, 1379.36, 1379.35 and 1379.44 at the four lower values. So the fit is
      flat down to 100 K, and the 200 K floor cut it.
    - Of the 152 rows that certify cold, 110 reproduce the run's log likelihood within 0.1, 17 are more than 1
      below it, and one is 2.63 above it. These are the two steady states of one column that the retrieval notes
      already record for about 11 % of the posterior.
    - The check's worst shift, the 16th percentile of S/O, is -0.54 in units of the 200 rows' spread. It rests on
      the one row that fits better cold: after the weighting that row carries 9 % of the weight. Without it the
      shift is 0.00. The loss of the 48 rows alone moves it by -0.02.
    - A bootstrap over the rows gives this shift a sampling error of 0.22. That is above the check's limit of 0.1,
      so at 200 rows the check can fail on one row [M, `shift_noise.py`].
    - The same weighting at the four lower values gives -0.21, -0.14, -0.02 and -0.02. This mixes the Tint change
      with the warm-cold difference, so it is a hint and not a prediction for a run with a 100 K floor.
    - The 100 K floor does not change this. What the check should do about it is the maintainer's decision, before
      the final runs.
  - An earlier WASP-39b fit with a 100 K floor had Tint 180 [127, 243] K.
- The network has the H2CS (CH2S) path that makes CS2 [M, network file]. This covers sulfur chemistry on cool
  planets with methane.
- An unphysical start at high C/O is rejected and counted, so it is never silently wrong.
  - With the corrected start these are 1.7-5 % of draws [M].
  - A fallback restart from equilibrium rescued 2 of 11 cases and made the likelihood depend on the route, so
    it was dropped.

### Stellar UV

- A host with its own MUSCLES spectrum uses it.
- Any other host uses the MUSCLES star nearest in Teff, scaled to sigma Teff^4 with a blackbody tail.
- The published composites are not used, because they are proxies too: Tsai et al. 2023 for WASP-39, and Moses
  et al. 2011 for HD 189733 (eps Eri's UV with solar/10 above).
- All 15 hosts obey the rule, and the 13 UV files in use are identical to the rule's output
  [M, `records/planet_parameters/uv_check.log`].
- The proxies are within 220 K of the host. The largest gaps are HAT-P-30 (220 K) and WASP-15 (216 K), which use
  HD 149026.

### Clouds

- Every planet has a power-law cloud.
- A fit that includes MIRI adds one Mie condensate (`powerlaw_mie`): the material named by the MIRI paper, or
  MgSiO3 if it names none.
  - So far these are MgSiO3 for WASP-39b and HAT-P-12b, and Mg2SiO4 for HD 209458b.
  - This follows Dubey et al. 2026.
- Cloud freedom moves S/O. On WASP-39b, changing only the cloud law from a deck to the power law moved S/O from
  0.17 to 2.70 x solar [M, vulcan-retrieval notes "Runs"].

### Sampler and warm starts

- The final runs stop at 3000 effective samples (the maintainer decided). It is the lowest value inside the
  range of published retrievals: 142 published MultiNest posteriors hold 2671-17157 equal-weight samples,
  median 3526 for equilibrium chemistry and 7364 for free chemistry [M, vulcan-retrieval notes "Sampler"]. The
  sampling error on a 1 sigma bound is then about 0.03 sigma and on a 2 sigma bound about 0.05 sigma [E]. The
  interim specs, built on published spectra, state 5000.
- The sampler is nautilus with 1000 live points (its default is 2000). There are no repeat seeds.
  - In 40 known-answer runs, a separate peak narrower than about 1 % of a prior's width was missed at 1000,
    2000 and 3000 live points alike [M]. The paper states this limit.
- A chemistry solve starts warm, from the nearest certified column, so the likelihood can depend on the order
  of the solves.
  - Two certified steady states, 39-69 ppm apart, appeared in 4 of 41 WASP-39b exploration draws [M].
- Each run ends with a cold check: one full batch of weighted posterior rows (about 1484 on a production run,
  never fewer than 200) is solved again from a cold start. The run ends with an error, after its files are
  written, when a parameter shifts by more than 0.1 sigma.
  - This is the only per-planet evidence against bias from the starting state.
  - On HD 189733b the cold check cost 2.2 % of the wall time (1187 s of 14.4 h), 197 of 200 rows certified
    cold, and the worst shift was 0.009 sigma [M].
  - With 200 rows the check scattered by 0.07 to 0.22 sigma itself (WASP-107b rechecks; WASP-39b), which is why
    it now fills a batch. No run has been through the larger check yet.
  - There is no launch gate for the whole campaign.

## Starspots

- The main fit has no spot term and no cloud fraction.
  - The free offsets absorb the grey part of an unocculted-spot signal.
  - No JWST population study fits one either (Dubey et al. 2026; Ahrer et al. 2026) [M].
- Every planet gets a spot sensitivity test beside its main fit (the maintainer decided, on an outside review:
  `records/retrieval_method_checks/spots/starspot_term_review.md`).
  - The review advised against one spot parameter in every main fit: the G395-only planets cannot constrain
    it, the 1.02 um blue cut removes most of the leverage, and the prior would set the answer.
  - The form the review proposes, not yet adopted or built: one covering fraction per visit; the photosphere
    fixed at Teff; the spot temperature 0.418 Teff + 1620 K (Rackham et al. 2019, equation 1); a half-normal
    prior of scale 0.03 cut at 0.20, repeated at twice the scale.
  - Owed before it runs: the choice between a second run and a reweighting of the main posterior, an
    injection test with a pass criterion, and the residual estimate for HAT-P-1b and WASP-80b.
  - The drop rule below is unchanged: a planet whose own paper prefers spots does not return on this test.
- A planet is dropped when its own JWST analysis prefers unocculted spots at about 3 sigma or more on the data
  we fit.
- Three planets are out by this rule:
  - WASP-107b (5.2 sigma; confirmed on recheck, with a log-evidence difference of 11.62 for NIRISS alone,
    arXiv:2505.20588);
  - WASP-52b (ln B 5.7, 3.8 sigma on G395H);
  - HAT-P-18b (5.8 sigma on NIRISS).
- For the earlier 14 planets, each paper's passage on stellar contamination was read, or two full-text searches
  found none. None shows a preference at 3 sigma or more, and none was dropped
  [M, `records/retrieval_method_checks/spots/starspots/results.csv`].
- What each paper found:

  - HAT-P-26b: ln B 0.28. Passed.
  - HAT-P-30b: Bayes factor 1.65. Passed.
  - WASP-94Ab: a TESS bound of 6 ppm or less. Passed.
  - Kepler-12b: ln B -1.6 on the two-visit mean. Spots that vary between visits have ln B 2.2-3.3 (about
    2.6-3.1 sigma), and varying clouds give 5.7-6.5. Passed.
  - WASP-96b: no statistic. The paper says 5 % spots at 3900 K "cannot be ruled out".
  - WASP-39b, TOI-1130b, NGTS-2b, WASP-15b, WASP-127b and HD 209458b: the paper did not test for spots.
  - HAT-P-12b: unocculted spots were not tested. The paper prefers a spot crossed by the planet in the NIRISS
    light curve (log-evidence difference 8.85). Kept.
  - WASP-166b: discussed, not tested.
- What the papers on the seven added planets found
  [M, `records/retrieval_method_checks/spots/starspots/added_planets_literature.csv`]:
  - WASP-80b: tested on the NIRCam visits we fit (arXiv:2604.13168), with "virtually no impact" and a spot
    fraction of 0.01 +-0.01. No statistic. Kept.
  - WASP-69b: no paper on the G395H visit. On NIRISS SOSS, Wang et al. 2026 favour no contamination by delta
    BIC 10.3 and 8.2 for the two limbs. Kept.
  - HAT-P-1b: Ashtari et al. 2026 fit no stellar term. Not tested.
  - WASP-131b, WASP-63b and HATS-72b: no JWST paper. Not tested.
  - WASP-6b: no paper on the spectrum. The host is active (log R'HK = -4.741, arXiv:2609.00263). Not tested;
    flagged.

### Residual estimate

- We estimated the spot signal left after one free constant per group
  [E, `records/retrieval_method_checks/spots/starspots/tls_residual.py`].
  - It uses PHOENIX spectra and the mean spot coverage for the spectral type from Rackham et al. 2019, and it is
    repeated at twice that coverage.
  - It is an upper bound, because the free cloud slope can absorb a smooth signal.
  - It has not been made for the seven added planets.
- At mean coverage the chi-square is at most 7.4 over 180 bins (WASP-39b), and lower for every other planet but
  HD 189733b.
  - The SO2 band shifts by under half its band error everywhere. The largest shift is -17 ppm against 57 ppm
    (HAT-P-12b).
- At twice the coverage the chi-square is 30 for WASP-39b and 16 for HAT-P-12b, nearly all of it a slope on
  NIRISS.
- HD 189733b is the exposed case.
  - At mean coverage its chi-square is 42.0 over 139 bins, and its H2S band shifts by -20 ppm against a band
    error of 6 ppm, from a slope across F322W2.
  - With the correction of Fu et al. 2024 the file gives 31.7 [M, `tls_residual.csv`]. An earlier figure of 28
    is in neither row, so the file's values hold.
  - Fu et al. 2024 apply a fixed spot correction (dimming of 1 % and 2.7 %, spots at 4250 K). They do not fit
    one, so the rule's wording does not cover it.
  - HD 189733b stays in, with the crossing masked and the -20 ppm shift stated. Its S/O is the most exposed to
    spots in the sample.
- Proposed wording for the paper: "We fit no stellar-contamination term; a planet is excluded when its own JWST
  analysis prefers unocculted spots or faculae at 3 sigma or more on the data we fit (WASP-107b, WASP-52b). For
  the remaining hosts, a spot signal at the Rackham et al. (2019) coverage for the spectral type, computed with
  PHOENIX spectra and one free constant per instrument group, shifts the 4.0-4.1 um SO2 band by under half its
  band-mean error."

## Checks

- The scripts, logs and results are in `records/retrieval_method_checks/`: `grid/` (model top and bottom, C/O
  bound), `starts/`, `spots/`, `opacity/` (absorber screen, H-, Mie), `sampler/` (resolution ladders, error pass,
  priors, the HD 189733b run) and `model/` (host UV, S/O contrast, the GPU end-to-end check).
- **HD 189733b interim retrieval** [M, vulcan-retrieval notes "Runs"].
  - S/H is 35.2 [23.4, 55.4] x solar.
  - S/O follows Tirr (correlation 0.80): it is 5.4 x in the coolest quarter of Tirr and 13 x in the hottest.
  - The sulfur signal is mainly H2S. Leaving H2S out changes the depth by 175 ppm (5.7 sigma) at 3.78 um, and
    leaving SO2 out changes it by 52 ppm (2.0 sigma).
- **Host UV** [M, `model/uv_sensitivity/`].
  - 200 weighted posterior rows of HD 189733b were solved cold with the UV file of Moses et al. 2011, and 197
    certified.
  - Reweighting (n_eff 112) moved `s_o` by -0.01 sigma, the log metallicity (`lnZ`) by -0.06, lnKzz by +0.12,
    Tirr by +0.03 and the cloud parameters by -0.07.
  - The binned depth changed by at most 0.36 sigma.
  - The UV rule stands, and these numbers are the stated sensitivity.
- **S/O contrast** [M, `model/so_recovery/`].
  - One state per planet was solved cold three times, at S/O of 0.1, 1 and 10 x.
  - The chi-square difference depends strongly on the state: for WASP-39b, 0.1 against 1 x gave 16.4 at one
    state and 2.6 at another.
  - HAT-P-26b, Kepler-12b and WASP-127b did not certify at the prior midpoint.
  - This test is therefore not a condition for running a planet. S/O is classified after the runs.
- **Numerics.**
  - Every likelihood entry comes from a chemistry solve that VULCAN certifies as converged at the stated rtol
    and step cap.
  - Every run ends with the cold check.
  - The CS2 table is on daw and the NAS with matching md5 sums [M].
  - The RT resolution ladders pass.
  - The leave-one-out absorber screen, the RT test to 12 um and the injection tests (three truths on WASP-39b)
    have not been run.

## Reporting

- Each planet's report gives the metallicity, C/O, S/O, Kzz, S/H, the correlation of S/O with Tirr, the
  cold-check numbers, and chi-square by instrument.
- Chi-square is descriptive, and offsets count as fitted freedom.
- Each MIRI fit also shows `s_o` against `log10X_mie`, the log of the Mie mass fraction.
- S/O is classed as measured, a limit, or unconstrained.
  - The class comes from how much the posterior narrows against the prior (variance contraction), read together
    with the posterior weight near each prior edge.
  - The classes are defined in the paper, not by thresholds set before the runs.
- Population trends reweight each posterior over its sampling prior.
- Abundances describe the gas in the photosphere, so oxygen locked in deeper clouds is not in them.
- Population claims apply to this sample.
- There is no spin-orbit comparison, because the UV proxy confounds it among the hot hosts.

## Limitations to state in the paper

- The model is one 1D limb column at 83 deg. On WASP-39b, dayside geometry moves the SO2 band by -122 ppm
  (3.8 sigma), and two limbs at +-150 K move it by -98 ppm (3.7 sigma) [M, fixed-parameter checks].
- The UV proxies are matched in Teff and ignore activity.
  - The HD 189733 proxy (HAT-P-26) has 0.15-0.26 x the published flux below 200 nm.
  - The WASP-39 proxy (TOI-193) has 2.4 x at 10-121 nm and about 0.65 x at Lyman alpha and 122-200 nm [M].
- HSO has no line list. It reached 2.4e-4 in a withdrawn WASP-39b fit.
- The CS2 table uses 296 K HITRAN lines with air broadening, so it is a lower bound at 800-2000 K.
  - The run report's 1e-4 check for unmodelled species is too loose for CS2: a mixing ratio of 1e-5 adds about
    420 ppm at 4.5-4.7 um [M, vulcan-forward].
- The UV cross sections are for room temperature.
- The elemental ratios are solar, not the host's.
- The likelihood is diagonal, also for Kepler-12b.
- The mass is fixed. Raising it by 1 sigma moved CO2 by 3.9 sigma on WASP-39b.
- S/O may be only a limit for the five planets above 1500 K: HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab, WASP-63b.
- The HD 189733b H2S band can shift by -20 ppm at typical spot coverage [E]. The paper names the planets whose
  papers never tested for unocculted spots ("Starspots").
- Only the NIRSpec and NIRCam spectra are reduced uniformly. The NIRISS and MIRI spectra are published ones, so
  they keep their authors' extraction, systematics treatment, errors and binning. A free offset per group
  absorbs a constant difference only.
- The sampler can miss a separate posterior peak narrower than about 1 % of a prior's width.

## Decided, not reopened

- These choices are settled:
  - the fixed mass;
  - no error inflation in the retrieval;
  - no spot term or cloud fraction;
  - the Guillot profile;
  - the 2025 SNCHO network;
  - 100 RT layers from 10 bar to 1e-8 bar;
  - `count_max` 10000 and rtol 0.2;
  - warm starts;
  - diagonal errors for Kepler-12b;
  - offsets of +-600 ppm;
  - the wide Tirr prior;
  - the host UV and cloud rules;
  - one 83 deg column.
- The proposals that were not adopted and the runs that were decided against are listed in
  `records/retrieval_method_checks/not_adopted.md`.
- The earlier drafts, the decisions log, the referee review (17 points) and the outside reviews are in git
  history (`git show 3d73562:methods/drafts/<file>`). The long version of this file is at commit `67deb8c`.
