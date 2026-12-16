# JWST sulfur survey: methods

- This file holds the rules. The numbers, sources and single-visit notes are in `records/methods_detail.md`.
- [M] is measured, [E] estimated. A visit is written program/observation.

## Sample

- The sample is 15 transiting planets with measured masses from 0.05 to 2 MJ and equilibrium temperatures from
  700 to 2000 K, around stars hotter than 4000 K.
- It is centred on public JWST NIRSpec and NIRCam transit spectra that cover 3.9-4.6 um, where SO2 and CO2 absorb.
- Published NIRISS SOSS and MIRI LRS spectra are included where they exist.

### Cuts

- No planet has strong starspot contamination. One is left out when its own JWST paper prefers unocculted spots
  at about 3 sigma or more (WASP-107b, WASP-52b, HAT-P-18b).
- No planet needs H- opacity, which the model does not have. WASP-17b is left out because its paper detects H-,
  and the 2000 K ceiling removes the planets where thermal dissociation matters.
- The mass is a measurement, so an upper limit does not count. There is no cut on mass precision.
- The 0.05 MJ floor has no recorded derivation. It sits just below HAT-P-26b (0.059 MJ) and Neptune (0.054 MJ).
- Teq is Teff / sqrt(2 a/R*), for zero albedo and full redistribution.
- Stars below 4000 K are left out, because M dwarfs have a different UV field and stronger spots.
- Only transits of the named planet count.
- The planet's 4 um transit has a paper by its own team. Data that nobody has published are not used.
- The planets that pass were ranked by expected sulfur information, mass precision and wavelength coverage.
- The sample was fixed before any sulfur result was seen. A planet with only an S/O limit stays in.

### The 15 planets

- **Wavelengths** is the range of the spectra now in the fit [M, the bin centres of the fit inputs]. HAT-P-1b
  and WASP-80b have no fit inputs yet, so theirs are the nominal ranges of their modes [E]. G395H has a gap
  between its detectors near 3.7-3.8 um.
- **In house** is the NIRSpec and NIRCam visits that we reduce ourselves, 21 in all.
- **Published data used** is the NIRISS SOSS and MIRI LRS spectra, nine visits. They go into the fit as
  published until our own reduction of that mode passes ("Data").
- **Non-public data** is not used. Bold means more data are possible by email: the raw data are public, and the
  named person has not published the spectrum.

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) | Wavelengths (um) | In house | Published data used | Non-public data (bold: possible by email) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 | 1.02-11.88 | F322W2 1366/2; G395H 1366/3; PRISM 1366/4 | SOSS 1366/1 (Feinstein et al. 2023; Carter et al. 2024); MIRI 2783/1 (Powell et al. 2024) |  |
| WASP-94Ab | 0.500 | 1.58 | 1502 | 6170 | 1.03-5.18 | G395H 3154/1 | SOSS 5924/4 (Mukherjee et al. 2026) |  |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 | 2.38-11.87 | F322W2 1274/2 and F444W 1274/3 | MIRI 2667/51 (Chubb et al. 2026) | **SOSS 9709/13 (email Sing)** |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 | 2.78-5.15 | G395H 1312/3 |  | **SOSS 1312/1 (email MacDonald or Lewis)**; **MIRI 1177/6 (email Alderson or Greene)** |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 | 2.40-4.97 | F322W2 1633/4 and F444W 1633/5 |  | **MIRI 2001/1 (email Min)** |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 | 1.02-11.90 | G395M 1281/2 | SOSS 1281/3 (Heinke et al. 2026); MIRI 1281/1 (Heinke et al. 2026) |  |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 | 2.78-5.18 | G395H 3838/4 |  |  |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 | 2.78-5.18 | G395H 3838/5 |  | **SOSS 5924/6 (email Sing)** |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 | 1.04-5.16 | G395M 2062/3 | SOSS 2062/4 (Mayo et al. 2025) |  |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 | 1.02-5.17 | G395H 4082/1 | SOSS 2734/2 (Radica et al. 2023; Wang et al. 2026) |  |
| Kepler-12b | 0.432 | 1.75 | 1485 | 5947 | 1.03-5.24 | PRISM 3969/1 and 3969/5 |  | MIRI 7849/4, 7849/7 (proprietary until 2027) |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 | 1.05-5.13 | G395H 3385/2 | SOSS 3385/4 (Barat et al. 2026) |  |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 | 2.78-5.18 | G395H 3838/3 |  | **SOSS 5924/5 (email Sing)** |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 | about 2.8-5.2 | G395H 5924/8 |  | **SOSS 1201/3 (email Schmidt or Lafreniere)**; **MIRI 2950/1 (email Waters)** |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 | about 2.4-5.0 | F322W2 1185/2; F444W 1185/103 |  | **SOSS 5924/3, limb spectra only (email Gascon or Sing)**; **MIRI 1177/1, figure only (email Triantafillides)** |

### Planets that could still be added

Five planets pass every cut, but their 4 um visit has no paper yet. They join the sample when it is published,
or sooner if the PI is emailed and agrees.

1. WASP-69b (0.260 MJ, 971 K): G395H 3712/1, PI Cubillos. SOSS 5924/2 and MIRI 3712/2 are also unpublished.
2. WASP-131b (0.273 MJ, 1464 K): G395H 9709/10, PI Sing.
3. WASP-63b (0.370 MJ, 1529 K): G395H 5924/9, PI Sing. SOSS 2113/5 is also unpublished.
4. HATS-72b (0.125 MJ, 740 K): PRISM 5924/10, PI Sing.
5. WASP-6b (0.467 MJ, 1148 K): PRISM 5924/16, PI Sing. Fu et al. have a paper in preparation.

Five reserves pass every cut and rank below the sample. None is added for now.

1. WASP-127b (G395H): about 10 % of the star's flux is in the slit.
2. HAT-P-11b (G395H): the star is active.
3. TOI-4010c (PRISM): saturation is predicted in the blue.
4. HAT-P-65b (PRISM): it is near the hot edge.
5. TOI-2031 Ab (G395H): its mass is known to only 28.8 %.

### Public data that are not used

Data with no paper by their own team are not used, and no author is emailed. They are all public on MAST and can
be added later:

1. the 4 um visits of the five planets above;
2. the ten NIRISS SOSS and MIRI LRS data sets in bold in the table;
3. WASP-39b G140H 8017/1 and G235H 8017/2.

### Planets left out

- WASP-107b, WASP-52b and HAT-P-18b fail the spot rule (5.2, 3.8 and 5.8 sigma).
- TrES-4b's published masses differ by a factor of 1.85, and the fit fixes the mass.
- WASP-17b needs H-, which the model does not have.
- DS Tuc Ab has only a mass upper limit.

## Data

- We reduce every published JWST transit of the 15 planets ourselves, with Eureka!, at R = 100: NIRSpec, NIRCam,
  NIRISS SOSS and MIRI LRS, 30 visits in all. The NIRSpec recipe is BOWIE-ALIGN's (Ahrer et al. 2026).
- The modes are done in this order: G395H and G395M, NIRCam, PRISM, MIRI LRS, NIRISS SOSS. A mode's spectra enter
  a fit only after its known-answer visit passes. Until then the fit uses the published SOSS and MIRI spectra.
- Every choice of every mode is one row of `records/reduction_recipe_notes/register/choice_register.csv`, with
  its source and the test that closes it. A mode is not run while one of its Stage 1 to 3 rows is open.
- A wavelength range that cannot be reduced reliably is cut for every planet, by one stated criterion, never
  for one planet.
- NIRISS SOSS is reduced with Eureka! if its pilot on WASP-39b and WASP-96b passes the bar against the published
  spectra. If not, exoTEDRF does Stages 1 to 3 for every SOSS visit, with the same light-curve fits.
- **MIRI LRS enters the fit from 5.0 to 10.0 um only, for every planet.** The published WASP-39b spectrum drops
  abruptly at 10 um in all three of its reductions. Powell et al. 2024 call the drop unexplained, and no model
  fits it, ours included.
  - The 5-12 um spectrum is still extracted and shown.
  - The range is extended only for every planet at once, after the checks in `records/methods_detail.md`
    "MIRI LRS past 10 um".
- **The NIRSpec recipe is one published reduction: the BOWIE-ALIGN Eureka! reduction of WASP-15b** (Kirk et al.
  2025), for G395H and G395M. Our pipeline first reproduces its published spectrum from its own files. A setting
  then differs from it only where a test shows that its value is defective, or where the paper on a visit
  identifies an event in that visit. WASP-166b (Mayo et al. 2025) is the G395M known answer. The settings are
  listed in `code/reduction_pipeline/RECIPE_USED.md`.
- Three public visits of these planets are left out: WASP-39b 8017/1 and 8017/2 (unpublished, and modes no
  other planet has) and HAT-P-12b 6219/1 (a band already covered).

### Light curves

- Each detector and each visit is fitted alone, as BOWIE-ALIGN does. Its white-light fit gives the mid-transit
  time, a/R* and inclination, which are fixed in its spectral fits.
- A visit without a complete transit is kept, with its orbit fixed from outside the visit and not fitted, as
  every published case does (HD 209458b MIRI: Chubb et al. 2026). It is stated as a limitation.
- All orbits are circular.
- The baseline is a line in time, with an exponential ramp where the white light curve prefers it.
- Each light curve has a fitted error multiplier. The retrieval adds no further inflation.
- The correlated noise of each light curve is listed, as the ratio of its binned scatter to the white-noise
  value. No error is inflated for it and no visit stops on it, as in Kirk et al. 2025 and Mayo et al. 2025.
- The fits use emcee with 50 walkers and 3000 steps, as in the HAT-P-30b paper.
- Bins are at R = 100, or native where the resolution is lower. A bin less than half covered is dropped.
- Limb darkening is fixed, from 3D stellar models.
- The outlier threshold in the extraction (`p7thresh`) is 60, as in the HAT-P-30b control files.
- Binned light curves are clipped at 5 sigma, for every visit.
- Bad detector columns are masked before binning by one automatic rule, never by hand: Eureka!'s column test
  (7 sigma, box of 21), plus each column that holds a permanently flagged pixel within one row of the trace, and
  the column on each side of it.
- The driver repairs two defects of Eureka! 1.4 in the extraction: the gain map is cut where the jwst pipeline
  cuts it, and the outlier test on the median frame runs on every row.
  - The first is Eureka!'s own later fix. The second is not Eureka!'s default; without it an unflagged hot pixel
    biases its bin.
- An outlier bin is listed but never dropped.
- A saturated PRISM range is dropped, not recovered.
- A spot crossing is masked in time: HD 189733b F322W2 and WASP-80b F444W.
- A mirror tilt gets a constant flux offset, and the affected integrations are removed, as in Alderson et al.
  2023. WASP-39b 1366/3 has the only one so far (integrations 270-272).

### Choices that are ours

No paper is behind these:

1. a BIC difference of 10 to add the ramp;
2. two screens that stop a visit with an unlisted step (trace width over 8, white-light residual over 10);
3. a floor of 20 autocorrelation times on a chain, under which a visit stops;
4. masking the WASP-80b crossing in the spectral fits, where the paper fits a spot;
5. four settings where the BOWIE-ALIGN files agree and we differ: the Stage 2 wavelength correction, the Stage 3
   window, the least-squares tolerance and the prior shape.

### Accepting a spectrum

- Each spectrum is compared with a published one of the same visit, after one constant per group is fitted. It
  passes when all three hold:
  1. the median absolute difference is under 0.5 sigma;
  2. under 5 % of bins lie beyond 2 sigma;
  3. the error ratio is between 0.7 and 1.4.
- A failed comparison stops the planet. The cause is found with a test, and the maintainer decides.
- A visit with no published spectrum needs a known-answer test of the same mode on another planet, a recovered
  injection, and its light-curve checks listed.

### Building the fit input

- Each visit and detector is its own offset group, with a free shift of +-600 ppm.
- Where two modes overlap, the one with smaller errors is kept.
- The blue edge is 1.02 um. Published spectra are not rebinned.
- The planet mass and a/R* are the most precise Archive measurement.

### Results so far

- Four of six visits pass: HAT-P-26b, WASP-39b, HAT-P-12b and WASP-166b.
- TOI-1130b failed because the published errors carry no inflation. With the paper's own factor of 1.38 it
  passes.
- WASP-96b failed against the paper's exoTEDRF table and passes against the paper's own Eureka! reduction.
- Both use our spectrum. All six are rerun with each detector fitted alone.
- The numbers are in `records/reduction_checks/results.md`.

## Atmospheric model and retrieval

- Every planet is fitted with the same model and priors.

| Parameter | Prior | Basis |
| --- | --- | --- |
| Metallicity | 0.1-300 x solar, log-uniform | Room for Neptune-mass planets |
| C/O | 0.025-0.70, uniform | Prior shape of Ahrer et al. 2026; the edges are ours |
| S/O | 0.01-100 x solar, log-uniform | The science target |
| Kzz, constant with height | 1e7-1e12 cm^2/s, log-uniform | |
| Guillot Tirr | 0.4-1.4 x sqrt(2) Teq | 1D limb fits run cooler than Teq |
| Guillot log10 kappa_IR (cm^2/g) | -4 to 1 | The -4 floor of Line et al. 2013 |
| Guillot log10 gamma | -3 to log10 2 | Allows mild inversions |
| Guillot Tint | 100-700 K | The WASP-39b fit is flat below 250 K; top from Thorngren et al. 2019 |
| Radius at 1 mbar | +-20 % | Ahrer et al. 2026 |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0-6 | Every planet |
| Mie cloud | log10 mass fraction -11 to 0, log10 radius -3 to 1 (um), width 0.5 | Fits with MIRI |
| Offsets | +-600 ppm per group, integrated out | Measured JWST offsets reach 282-482 ppm |
| Mass | Fixed | |

- The chemistry is VULCAN 3 with the 2025 SNCHO network, from 100 bar to 1e-8 bar.
- The radiative transfer has 100 layers from 10 bar to 1e-8 bar, with correlated-k opacity.
- The model is one column at 83 deg at the terminator. It has no H-.
- A temperature profile that leaves the opacity tables is rejected, never clipped.
- The Mie material is the one named by the MIRI paper, or MgSiO3.
- The sampler is nautilus with 1000 live points.
- Chemistry solves start warm. Each run ends with a cold check: about 200 posterior rows are solved again from
  a cold start, and the run warns above a shift of 0.1 sigma.

### Stellar UV

- Every planet's UV comes from a measured MUSCLES spectrum. There is one rule for all hosts:
  1. a host with its own MUSCLES spectrum uses it (HAT-P-26 and HAT-P-12);
  2. any other host uses the MUSCLES star nearest in Teff;
  3. the spectrum is scaled so its total flux is sigma Teff^4 of the host, with a blackbody tail.
- The composites in the planets' own papers are not used, because they are proxies too.
- All 15 hosts obey the rule, and the 13 UV files in use are identical to the rule's output
  [M, `records/planet_parameters/uv_check.log`].
- The proxies are within 220 K of the host. The largest gaps are HAT-P-30 (220 K) and WASP-15 (216 K), which use
  HD 149026.

## Starspots

- The model has no spot term. The free offsets absorb the grey part of a spot signal.
- A planet is dropped when its own JWST analysis prefers unocculted spots at about 3 sigma or more.
- No paper on the 15 planets shows such a preference, but 8 of them never tested for it.
- HD 189733b is the most exposed: at typical spot coverage its H2S band shifts by -20 ppm, against a band error
  of 6 ppm [E].

## Reporting

- Each planet's report gives its abundances, the cold-check numbers and chi-square by instrument.
- S/O is classed as measured, a limit or unconstrained, from how much the posterior narrows against the prior.

## Limitations to state in the paper

- The model is one 1D limb column. On WASP-39b, dayside geometry moves the SO2 band by -122 ppm [M].
- The UV proxies are matched in Teff and ignore activity.
- HSO has no line list. The CS2 table is a lower bound at 800-2000 K.
- The elemental ratios are solar, not the host's.
- The mass is fixed. Raising it by 1 sigma moved CO2 by 3.9 sigma on WASP-39b.
- S/O may be only a limit for the four planets above 1500 K.
- Cloud freedom moves S/O: on WASP-39b the cloud law alone moved it from 0.17 to 2.70 x solar [M].
- Until the SOSS and MIRI reductions pass, only the NIRSpec and NIRCam spectra are reduced uniformly.
- The sampler can miss a peak narrower than about 1 % of a prior's width.
- HAT-P-26 has an unconfirmed candidate companion star (Piskorz et al. 2015). No correction is applied, as in
  every paper on the planet. If it is real, the depths near 4 um are diluted.
- HD 209458b's MIRI visit holds a partial transit, fitted with a fixed orbit.
- Tint is a deep-temperature parameter, not a measurement of interior heat. For a cold deep column with strong
  mixing the 100 bar chemistry bottom is wrong: by 60-150 ppm for the column tested, and by more in the coldest
  corner of the prior. Each result is reported with its posterior weight at T(100 bar) below 1450 K.
