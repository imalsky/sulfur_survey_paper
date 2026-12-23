# JWST sulfur survey: methods

- This file holds the main rules. The smaller rules, the numbers, the sources and the single-visit notes are in
  `extensive_methods.md`, under the same headings.
- [M] is measured, [E] estimated. A visit is written program/observation.

## Sample

- The sample is 15 transiting planets: 13 that pass every cut below, with measured masses from 0.05 to 2 MJ and
  equilibrium temperatures from 700 to 2000 K around stars hotter than 4000 K, and 2 added by the sulfur rule.
- Sulfur rule: a planet with a published JWST detection of SO2 is in the sample, whatever cut it breaks, and
  each broken cut is stated as a limitation. It adds WASP-107b (fails the spot rule at 5.2 sigma) and GJ 3470b
  (host 3600 K, 0.044 MJ, 681 K, Archive composite). The four clear SO2 detections (Crossfield et al. 2025: WASP-39b,
  WASP-107b,
  HAT-P-26b, GJ 3470b) and TOI-1130b (3.6 sigma) are then all in. A claim of H2S alone does not count
  (TOI-5205b, Kepler-12b). Every result is given with and without these two planets.
- It is centred on public JWST NIRSpec (G395H, G395M) and NIRCam transit spectra that cover 3.9-4.6 um, where
  SO2 and CO2 absorb.
- NIRISS SOSS and MIRI LRS spectra are included where they exist. Every mode is reduced in house; published
  spectra are used only as comparisons ("Data").

### Cuts

- No planet has strong starspot contamination. One is left out when its own JWST paper prefers unocculted spots
  at about 3 sigma or more (WASP-107b, WASP-52b, HAT-P-18b).
- No planet needs H- opacity, which the model does not have. WASP-17b is left out because its paper detects H-,
  and the 2000 K ceiling removes the planets where thermal dissociation matters.
- No planet has a strong measured difference between its two limbs, because the model is one column. One is
  left out when a JWST paper on its own data measures a morning-evening temperature difference above 300 K:
  WASP-94Ab (449 +- 83 K) and Kepler-12b (650 +130/-140 K). WASP-39b (177 +65/-57 K) and HD 209458b (about
  40 K) stay. The other eleven planets have no such measurement and pass by default.
- The mass is a measurement, so an upper limit does not count. There is no cut on mass precision.
- Stars below 4000 K are left out, because M dwarfs have a different UV field and stronger spots.
- The planet's 4 um transit has a paper by its own team. Data that nobody has published are not used.
- The 13 were fixed before any of our fits. A planet with only an S/O limit stays in. The two planets with limb
  asymmetry were removed later, by a rule that uses no sulfur result. The sulfur rule was added after interim
  fits of WASP-39b and HD 189733b on published spectra, and before any final fit; it picks planets by published
  detections only, never by our results.

### The 13 planets that pass the cuts

- **Wavelengths** is the range of the spectra in the fit [M, the bin centres of the built fit inputs]. G395H has a gap
  between its detectors near 3.7-3.8 um. MIRI ends at 10.0 um, where every MIRI spectrum is cut ("Data").
- **Mass** is the Archive composite value, which the sample cut uses. The fit's prior is centred on the most
  precise published mass, which differs for seven planets (`extensive_methods.md` "The two masses").
- **In house** is every visit in the fit, 26 in all: NIRSpec, NIRCam, NIRISS SOSS and MIRI LRS.
- **Published data used** is empty: no published spectrum enters a fit. Published spectra are the comparisons
  of the pass bar ("Data").
- **Non-public data** is not used. Bold means more data are possible by email: the raw data are public, and the
  named person has not published the spectrum.

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) | Wavelengths (um) | In house | Published data used | Non-public data (bold: possible by email) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 | 1.02-9.88 | F322W2 1366/2; G395H 1366/3; SOSS 1366/1; MIRI 2783/1 |  |  |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 | 2.46-9.88 | F322W2 1274/2 and F444W 1274/3; MIRI 2667/51 |  | **SOSS 9709/13 (email Sing)** |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 | 2.78-5.13 | G395H 1312/3 |  | **SOSS 1312/1 (email MacDonald or Lewis)**; **MIRI 1177/6 (email Alderson or Greene)** |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 | 2.46-4.97 | F322W2 1633/4 and F444W 1633/5 |  | **MIRI 2001/1 (email Min)** |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 | 1.02-9.88 | G395M 1281/2; SOSS 1281/3; MIRI 1281/1 |  |  |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 | 2.78-5.13 | G395H 3838/4 |  |  |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 | 2.78-5.13 | G395H 3838/5 |  | **SOSS 5924/6 (email Sing)** |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 | 1.02-5.12 | G395M 2062/3; SOSS 2062/4 |  |  |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 | 1.02-5.13 | G395H 4082/1; SOSS 2734/2 |  |  |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 | 1.02-5.13 | G395H 3385/2; SOSS 3385/4 |  |  |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 | 2.78-5.13 | G395H 3838/3 |  | **SOSS 5924/5 (email Sing)** |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 | 2.78-5.13 | G395H 5924/8 |  | **SOSS 1201/3 (email Schmidt or Lafreniere)**; **MIRI 2950/1 (email Waters)** |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 | 2.46-9.88 | F322W2 1185/2; F444W 1185/103; MIRI 1177/1 |  | **SOSS 5924/3, limb spectra only (email Gascon or Sing)** |

### Added by the sulfur rule

- WASP-107b (0.104 MJ, 734 K, host 4425 K; 1.02-9.88 um). Its transits: NIRSpec G395H 1224/3, NIRCam F322W2 1185/8 and
  F444W 1185/9, MIRI LRS 1280/1 (Dyrek et al. 2024) and NIRISS SOSS 1201/8. Its G395H fit uses NRS1 only. G395M
  1201/502 is an eclipse and is not used [M, `records/planet_selection/visit_plan/visits.csv`].
- GJ 3470b (0.044 MJ, 681 K, host 3600 K, Archive composite; Beatty et al. 2024; 2.46-4.97 um). Its transits: NIRCam
  F322W2 1185/16 and F444W 1185/17. G395H 1201/10 is an eclipse; **G395H 4536/1 has no paper (email Greene)** and is
  not used.

### Planets that could still be added

Five planets pass every cut, but their 4 um visit has no paper yet. They join the sample when it is published,
or sooner if the PI is emailed and agrees. HATS-72b and WASP-6b have only PRISM, so they would also need that
mode back ("Data").

1. WASP-69b (0.260 MJ, 971 K): G395H 3712/1, PI Cubillos. SOSS 5924/2 and MIRI 3712/2 are also unpublished.
2. WASP-131b (0.273 MJ, 1464 K): G395H 9709/10, PI Sing.
3. WASP-63b (0.370 MJ, 1529 K): G395H 5924/9, PI Sing. SOSS 2113/5 is also unpublished.
4. HATS-72b (0.125 MJ, 740 K): PRISM 5924/10, PI Sing.
5. WASP-6b (0.467 MJ, 1148 K): PRISM 5924/16, PI Sing. Fu et al. have a paper in preparation.

Five reserves pass every cut and rank below the sample. None is added for now. The two PRISM reserves would
need that mode back.

1. WASP-127b (G395H): about 10 % of the star's flux is in the slit.
2. HAT-P-11b (G395H): the star is active.
3. TOI-4010c (PRISM): saturation is predicted in the blue.
4. HAT-P-65b (PRISM): it is near the hot edge.
5. TOI-2031 Ab (G395H): its mass is known to only 28.8 %.

### Data possible by email

Public data with no paper by their own team are not used, and no author has been emailed (the maintainer's
decision). All are public on MAST. Each could be added if its team agrees, most useful for S/O first (PI from MAST):

1. **GJ 3470b G395H 4536/1 (email Greene)**: a second 4 um transit, from a program aimed at SO2.
2. **HAT-P-26b MIRI 1177/6 (email Greene; Alderson has worked on it)**: the 7.3 um SO2 band.
3. **HAT-P-1b MIRI 2950/1 (email Waters)**: a program aimed at SO2.
4. **HD 189733b MIRI 2001/1 (email Min)**.
5. **NIRISS SOSS** (no sulfur band, but the blue end of the fit): HD 209458b 9709/13, HAT-P-30b 5924/6 and
   NGTS-2b 5924/5 (email Sing); HAT-P-26b 1312/1 (email Lewis); HAT-P-1b 1201/3 (email Lafreniere). WASP-80b
   5924/3 is published as limb spectra only (Fu et al. 2025), not as a transit spectrum.
6. **WASP-39b G140H 8017/1 and G235H 8017/2 (email Welbanks)**.
7. The 4 um visits of the five planets above that could still be added (their PIs are named there).

HAT-P-12b MIRI slit 6219/1 is also left out: its spectrum is published as a figure only.

### Planets left out

- WASP-52b and HAT-P-18b fail the spot rule (3.8 and 5.8 sigma). WASP-107b fails it too (5.2 sigma) but is
  in by the sulfur rule.
- TrES-4b's published masses differ by a factor of 1.85.
- WASP-17b needs H-, which the model does not have.
- DS Tuc Ab has only a mass upper limit.
- WASP-94Ab and Kepler-12b have a strong limb asymmetry in their own JWST papers (449 +- 83 K and 650 K
  between the limbs). They were in the earlier sample and were removed on an outside reviewer's advice,
  before any final fit. WASP-94Ab's G395H visit is still reduced, as a known-answer check of the pipeline.
  Kepler-12b's two PRISM visits are not reduced.

## Data

- We reduce every published JWST transit of the sample planets ourselves, with Eureka!, at R = 100: NIRSpec G395H and
  G395M, NIRCam, NIRISS SOSS and MIRI LRS: 26 visits of the 13, and those of the two sulfur-rule planets.
- **NIRSpec PRISM is not used.** Its one visit in the sample is WASP-39b 1366/4. SOSS, F322W2 and G395H cover
  its band at higher resolution, and its saturated columns need their own rule.
- A mode's spectra enter a fit only after its known-answer visit passes. Each mode's visits have passed or are
  accepted for a stated reason (`accepted_comparisons.csv`), except HAT-P-12b MIRI, which waits for a decision. Every fit uses our own spectra.
- Every choice of every mode is one row of `records/reduction_recipe_notes/register/choice_register.csv`, with
  its source and the test that closes it. A mode is not run while one of its Stage 1 to 3 rows is open.
- A wavelength range that cannot be reduced reliably is cut for every planet, by one stated criterion.
- NIRISS SOSS: exoTEDRF does Stages 1 to 3, with the same light-curve fits. Eureka! alone did not pass the bar on
  the pilot. Every visit uses the SOSS baseline record's version (exoTEDRF 2.0.0 with jwst 1.12.5), with the sign of
  its wavelength correction repaired.
  - SOSS only: a column range that a visit's paper or record leaves out for light from another star is masked (see
    "Light curves" on hand-made masks), listed per detector with its source (`masked_wavelengths_um`). The columns are
    masked in every grid and the white light curve, a partly masked bin keeps its other columns, and a bin with no other
    column is dropped. The pass bar refuses a published bin the mask removed unless the visit lists it with a source
    (`pass_bar_excluded_um`); WASP-96b's two such bins are listed.
- **MIRI LRS enters the fit from 5.0 to 10.0 um only, for every planet.** The published WASP-39b spectrum drops
  at 10 um in all three of its reductions, unexplained (Powell et al. 2024), and no model fits it.
  - The range is extended only for every planet at once, after the checks in `extensive_methods.md`
    "MIRI LRS past 10 um".
- **MIRI LRS start of visit.** MIRI settles for up to about an hour after the exposure starts, by a different
  amount on each visit. The mode trims 144 s. Where the reduction a visit is compared with trimmed more, that
  visit takes its trim (the record's Stage 5 file over the paper's text), listed in `targets.toml` with its
  source; it is never chosen from our data. The next full rerun replaces this with one rule (decided): 30 min cut and an
  exponential ramp on every MIRI visit.
- **The NIRSpec recipe is one published reduction: the BOWIE-ALIGN Eureka! reduction of WASP-15b** (Kirk et al.
  2025), for G395H and G395M. Our pipeline first reproduces its published spectrum from its own files. A setting
  then differs from it only where a test shows that its value is defective, or where the paper on a visit
  identifies an event in that visit. WASP-166b (Mayo et al. 2025) is the G395M known answer. The settings are
  listed in `extensive_methods.md` "Reduction settings and their sources".
- **Every other mode is built the same way, from one published reduction of that mode.**
  - The baseline supplies what the instrument forces: the detector steps, the windows, the background, the
    correction of 1/f noise, the saturation handling and the integrations trimmed at the start.
  - A rule set here for every planet wins over a paper's choice. The paper's
    choice is run once and listed as a measured difference.
  - Integrations trimmed at the start: one elapsed time per mode, from the mode's baseline. The ramp is left to the
    baseline rule under "Light curves".
  - A published hand-made mask of bad pixels or columns is never copied. It is used as a test: the automatic rule
    must catch what it holds, or the difference is measured. Columns a paper or its record masks for light from
    another star are copied, with their source (SOSS masks under "Data"). One is widened: WASP-39b SOSS near 2 um,
    by six columns that read low in both light curves.

### Light curves

- Each visit's white-light fit gives the mid-transit time, a/R* and inclination, which are fixed in its spectral
  fits. The two NIRSpec detectors of a visit share them; otherwise each detector is fitted alone. The spectra in
  use were made with each NIRSpec detector alone; the shared orbit starts at the next full rerun.
- All orbits are circular. TOI-1130b, WASP-107b, GJ 3470b, HAT-P-26b and HAT-P-30b have published eccentricities
  (0.02 to 0.12); a circular fit moves a depth by under 0.3 ppm at worst [M]
  (`records/reduction_checks/eccentricity/`).
- The baseline is a line in time. An exponential ramp is added only on a visit whose paper fits one, listed per
  visit with that paper, as tilt events are; it is never chosen from our data. HAT-P-12b MIRI, whose paper leaves
  the fit to another, takes the ramp of Wu et al.'s uniform reanalysis of that visit. Where it is fitted, its
  amplitude and time scale are free in the white-light fit and in every spectral bin. The next full rerun fits one on every MIRI visit ("Data").
- Each light curve has a fitted error multiplier. The retrieval adds no further inflation.
- Bins are at R = 100. Where the instrument's resolution is lower (MIRI LRS), the bins
  are those of the mode's baseline paper. A bin less than half covered is dropped.
- Limb darkening is fixed, both quadratic coefficients, from the MPS-ATLAS set 1 stellar models, interpolated
  to each host's Teff, log g and [M/H] by ExoTiC-LD. Each bin's own band is integrated whole, each model row
  held over its own interval: the driver repairs Eureka!'s band, which runs to the next bin's lower edge, and
  ExoTiC-LD's integration, which stops at the band's first and last throughput sample and model row. A bin with
  no model row within 0.025 um of its centre is refused.
- The choice of stellar grid is a quoted systematic, not fitted: each finished posterior is reweighted with its
  visits' Stagger-or-Kurucz-minus-ours depths (decided by the maintainer).
- Binned light curves are clipped at 5 sigma, for every visit.
- Bad detector columns are masked before binning by one automatic rule, never by hand: Eureka!'s column test
  (7 sigma, box of 21), plus each column with a permanently flagged pixel within one row of the trace and,
  except on MIRI, the column on each side (SOSS: the column test only).
- On NIRSpec the driver repairs two defects of Eureka! 1.4 in the extraction: the gain map is cut where the jwst
  pipeline cuts it, and the outlier test on the median frame runs on every row. NIRCam and MIRI use Eureka! as
  released, where neither repair helps.
- An outlier bin is listed but never dropped, in the reduction and in the fit.
- A spot crossing is masked in time, never modelled: HD 189733b F322W2, HAT-P-12b SOSS, WASP-107b G395H,
  WASP-80b F444W and WASP-80b MIRI. The window comes from the paper on that visit and is listed with its source.
  Where the paper names a crossing but gives no window, it is set from the paper's published white-light record
  (WASP-107b G395H; WASP-80b F444W from its simultaneous F210M photometry; WASP-80b MIRI) by one rule: the
  residual smoothed over 190 s above 1.5 times its out-of-transit scatter, one refit with those runs masked,
  free orbit, every run inside the transit kept.
- A mirror tilt gets a constant flux offset, and the affected integrations are removed, only where a paper
  identified the event. As in the papers, each visit's white-light residuals and trace width are looked at; a
  screen of the residuals stops a visit for inspection above 7 (white_fit.py), and no step is fitted that a paper
  does not name. A stopped step that is no tilt event is kept as the compared reduction kept it, listed with its
  source (`screen_cleared` in `targets.toml`).
- A fit stops when its Rp/R* chain, or in white light its Rp/R* or orbit chain, is under 20 autocorrelation
  times; the ramp and baseline chains are recorded, not held to that floor (extensive_methods.md "Light curves").

### Accepting a spectrum

- Each spectrum is compared with a published one of the same visit, after one constant per group is fitted. It
  passes when all four hold:
  1. the median absolute difference is under 0.5 sigma;
  2. under 5 % of bins lie beyond 2 sigma;
  3. the error ratio is between 0.7 and 1.4;
  4. the slope of the difference against wavelength is within 3 of its error. That error is taken from the
     scatter of the difference about the line, because the two reductions share their photons.
- A failed comparison stops the planet until the maintainer accepts it (`accepted_comparisons.csv`). If a test shows
  that it passes with the cause taken out, its status is "differs, known explanation" (decided); else the cause is
  open, as for HAT-P-1b NRS2.
- Every choice made for one visit either follows that visit's paper, has a traced cause, or fixes a clear error
  in the published record that is the source of a disagreement (decided).
- MIRI LRS is compared inside 5.0 to 10.0 um only, the range that enters a fit, with the same four checks as
  every mode. Its known answer is the WASP-39b record of Powell et al. 2024, the reduction with the drop past
  10 um.
- A visit with no published spectrum needs a known-answer test of the same mode on another planet, a recovered
  injection, and its light-curve checks listed.

### Changes and data left out

Detail: `extensive_methods.md`.

- **WASP-107b G395H NRS2:** its slope fails against Sing et al. 2024, unexplained (open).
- **Noise shared between bins:** the runs so far treat bins as independent, which makes slopes look too certain on NIRCam and SOSS.
  The next fits use the published error matrix on every planet (decided): two bins' errors times the correlation of their
  light-curve residuals, smoothed. It moves the finished fits by up to 0.45 sigma.
- **Row-by-row 1/f noise on NIRCam:** the next full rerun removes it (decided; automatic). That
  cuts the slope error 9-17 % on two visits.
- **Wider MIRI errors:** slow row drifts make them 1.1 to 1.8 times too small. The next full rerun fits the published WASP-80b
  Gaussian process, and linear terms in the trace position and width, on all five visits (decided).
- **Neighbouring stars on SOSS:** the next full rerun subtracts a star's light, fitted in the frames, wherever it could move
  a fitted value by over 0.25 sigma (decided): WASP-39b and WASP-96b.
- **SOSS background:** the next full rerun scales it separately on each side of its step, as most papers do (decided). WASP-166b's
  smaller subarray allows one scale only.
- **Correcting, by reweighting:** gas overlap in the spectrum code (all), MIRI sky light, SOSS wavelengths (`notes.md`).
- **Free limb darkening:** no uniform rule passed its test. Fixed values may move C/O and O/H by 0.2-0.45 sigma on cool
  hosts [E].
- **Per-planet tuning** (start-of-visit drifts, spots): not done.

### Building the fit input

- Each visit and detector is its own offset group, with a free shift of +-600 ppm. The bluest group of each
  planet is the reference and is not shifted.
- Where two modes overlap, the one with the smaller error per unit wavelength is kept. Every bin of the other
  mode that overlaps it is cut, also a bin that overlaps only in part.
- The NIRISS bin at 1.0806-1.0914 um is left out of every fit: it holds the 1.0833 um line of escaping helium, which
  the model lacks.

## Atmospheric model and retrieval

- Every planet is fitted with the same model and priors.

| Parameter | Prior | Basis |
| --- | --- | --- |
| Metallicity | 0.1-300 x solar, log-uniform, scaling O and N together (N/O fixed) | Room for Neptune-mass planets; NH3 and HCN barely constrain N |
| C/O | 0.025-1.20, uniform | Prior shape of Ahrer et al. 2026; the edges are ours. Above 1 it is the gas-phase ratio, with no graphite |
| S/O | 0.01-100 x solar, log-uniform | The science target |
| Kzz, constant with height | 1e7-1e12 cm^2/s, log-uniform | Kzz is poorly known; a profile adds parameters the data cannot constrain |
| Guillot Tirr | 0.4-1.4 x sqrt(2) Teq | 1D limb fits run cooler than Teq |
| Guillot log10 kappa_IR (cm^2/g) | -4 to 1 | The -4 floor of Line et al. 2013 |
| Guillot log10 gamma | -3 to log10 2 | Allows mild inversions |
| Guillot Tint | 100-700 K | The WASP-39b fit is flat below 250 K; top from Thorngren et al. 2019 |
| Radius at 1 mbar | +-20 % | Ahrer et al. 2026 |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0-12 | Every planet. Runs before the full rerun had 0-6, which WASP-96b presses |
| Mie cloud | log10 mass fraction -11 to 0, log10 radius -3 to 1 (um), width 0.5 | Fits with MIRI |
| Offsets | +-600 ppm per group, integrated out | Measured JWST offsets reach 282-482 ppm |
| Mass | Normal in the mass, the most precise published value and its error, cut at zero | Sets the gravity of the chemistry and of the spectrum |

- The sampled temperature profile is the four Guillot numbers, each with a uniform prior.
- The chemistry is VULCAN 3 with the 2025 SNCHO network, from 100 bar to 1e-8 bar.
- The UV cross sections are the room-temperature ones for every gas and layer (decided by the maintainer): the simplest rule, with the
  better data for SO2, the gas that matters most here. The published VULCAN models of WASP-39b do the same (Tsai et al. 2023; Powell et al. 2024).
- The radiative transfer has 100 layers from 10 bar to 1e-8 bar, with correlated-k opacity.
- The model is one column at the terminator, with the star at 83 deg from the zenith and no day-night factor
  (`f_diurnal` 1), for every planet (decided by the maintainer), the terminator convention of
  Tsai et al. 2023 for WASP-39b.
- The sampler is nautilus with 1000 live points. A final run stops at 3000 effective samples.
- Chemistry solves start warm. Each run ends with a cold check: a full batch of posterior rows is solved again
  from a cold start, and the run fails when the mean of the metallicity, C/O, Kzz or S/O shifts by more than
  0.125 sigma. It also fails when more than 15 % of the rows do not solve cold. A row counts as lost only after
  a second cold solve at a higher step cap.

### Stellar UV

- Every planet's UV comes from a MUSCLES file, by one rule:
  1. a host with its own MUSCLES spectrum uses it (HAT-P-26 and HAT-P-12);
  2. any other host uses the MUSCLES star nearest in Teff;
  3. the spectrum is scaled to the host's sigma Teff^4, with a blackbody tail.
- The papers' own composites are not used: they are proxies too.
- Below about 175-250 nm, where SO2 is broken up, most files hold a proxy star (`extensive_methods.md` "Stellar UV").
- Another star's UV moves S/O by at most 0.2 sigma on eleven planets and 0.3 on WASP-39b.

## Starspots

- No fit has a spot term (decided); the free offsets absorb the grey part.
- Typical spots move S/O by at most 0.1 sigma on nine planets and 0.16 on GJ 3470b (`extensive_methods.md`
  "Starspots"). HD 189733b's C/O moves by -0.4 to +0.7 sigma.
- No paper on the 13 planets that pass the spot rule ("Cuts") prefers spots, but 8 never tested for them.
- Caveat: WASP-107b, in by the sulfur rule, may need a spot term. Its NIRISS paper finds spots at 5.2 sigma, and
  about 40 times too much water without them (Krishnamurthy et al. 2026).

## Reporting

- Each planet's report gives its abundances, the cold-check numbers and chi-square by instrument.
- Each planet's Kzz and S/O are reported beside the share of the prior its chemistry rejected, by fifth of the
  Kzz, S/O, metallicity and C/O priors (the certificate's `prior_batch` block, from the run's first batch).
  A deficit of posterior weight at low Kzz, where that share is largest, is not read as a measurement.
- A fit with MIRI also gives S/O from the part of its own posterior where the Mie cloud is negligible, if any. No
  second fit without the Mie cloud is run.
- Each planet runs as its own NAS job on one GPU, one planet at a time, and its result is read before the next
  starts. There are no injection runs, no S/O classes and no separate pilots (decided by the maintainer).
- Two checks are planned (approved, not run): a fit again without SO2 or H2S, to test that the sulfur gas is detected, and a
  second, simpler retrieval of two or three planets (`notes.md` "Retrieval: planned checks").

## Limitations to state in the paper

- The model is one 1D limb column. On WASP-39b, dayside geometry moves the SO2 band by -122 ppm [M]. Only
  the planets with a strong measured limb difference are left out ("Cuts"). Only four planets have that
  measurement, and a one-column bias does not follow it: on HD 209458b (about 40 K) Maguire et al. 2026 get
  C/O 0.12 from one column and 0.39 from two limbs.
- Kzz is one constant, for every height and every species. Circulation models give a Kzz that rises with
  height (as P^-0.5 for HD 209458b; Parmentier et al. 2013) and with temperature, and that differs by species
  (Komacek et al. 2019). A profile is not tested.
- The 700 K floor is above the cool edge of SO2, which models put near 600 K (Crossfield et al. 2025). The
  sample does not test where SO2 disappears with temperature. On the warm side the predicted edge is a
  metallicity limit, about 7 x solar at 800-1000 K and about 21 x at 1650 K [E, read from their figure].
- The UV cross sections do not follow the temperature of each layer. Hot tables exist for eight gases. The one for SO2 is poor (12 points at
  800 K, 1988) and the temperature of the NH3 one is doubtful, but those for CO2, H2O, SH, H2S, COS and CS2 are better than the room ones for
  hot layers. All eight together move O/H, C/O, S/O and Kzz by at most about 0.6 sigma on 12 planets. On WASP-39b they move the
  spectrum by about 125 ppm at the most affected wavelength, nearly all of it from the six better tables (SO2 alone: 16 ppm), and its
  shifts, like those of WASP-107b and HAT-P-1b, are not known without a new fit (tables: `extensive_methods.md`, same heading) [M].
- The UV proxies are matched in Teff and ignore activity. WASP-107 is active. GJ 3470b's is GJ 15A, whose
  file has a likely artefact (S/O 0.2 sigma).
- WASP-107b fails the spot rule and may need a spot term, so its O/H may be too high. GJ 3470b breaks the host, mass
  and temperature cuts. Every result is given with and without both.
- TOI-1130b's three exposures are the baseline before, the transit and the baseline after. An offset between
  them of up to about 30 ppm (60 ppm on NRS1) cannot be told from depth; no step is fitted (decided).
- The chemistry is gas-phase and holds no graphite. At a bulk C/O of 1.2, equilibrium with graphite keeps the gas
  at C/O 1.00-1.08 at 1 mbar and 1000-1400 K (Tsai et al. 2017; Moses et al. 2013). So the C/O above 1 is a
  gas-phase ratio, and a posterior above 1 is reported only as carbon-rich, never as a value (decided by the
  maintainer).
- Near C/O 1.2 about a quarter of the prior draws that solve at solar C/O do not converge within the step cap
  and are rejected, mostly at low Kzz, so the prior is thinner there than its stated uniform shape [M, 52 of 70
  draws on four planets].
- C6H6 and C2H6 reach mixing ratios of 1e-3 and 3e-4 at C/O above 0.9 in some draws and have no opacity table.
  C2H4, CN and C2 were added for the wider prior (at most 268, 334, 115 ppm); CH3 and CH (27, 15) stay out [M].
- HSO has no line list. CS2 is in every fit, because WASP-80b's paper detects it. Its table is built from HITRAN
  lines and has no hot bands, so a CS2 abundance is less certain than the others.
- Every ratio is quoted against solar values (Lodders 2020), not the host star's. Host sulfur is measured for
  about 9 of the 15 hosts checked, and the sources disagree by more than our S/O error.
- The mass is sampled, with a normal prior at the published value and error (decided). Most published
  retrievals fix it. A mass 1 sigma higher, with the chemistry held, moves the model's CO2 band by 131 ppm
  (3.9 sigma) on WASP-39b. The sampled mass sets the gravity of the chemistry and of the spectrum. The
  temperature profile keeps the published mass, which equals a shift of its sampled opacity.
- S/O is a limit on WASP-15b and WASP-166b, and unconstrained on TOI-1130b, GJ 3470b, HAT-P-30b and NGTS-2b.
- Cloud freedom moves S/O: on WASP-39b the cloud law alone moved it from 0.17 to 2.70 x solar [M].
- The sampler can miss a peak narrower than about 1 % of a prior's width.
- HAT-P-26 has an unconfirmed candidate companion star (Piskorz et al. 2015). No correction is applied, as in
  every paper on the planet. If it is real, the depths near 4 um are diluted.
- HD 209458b's MIRI visit holds a partial transit, fitted with a fixed orbit; its mid-transit comes from our own
  full NIRCam transits of the planet.
- Tint is a deep-temperature parameter, not a measurement of interior heat. For a cold deep column with strong
  mixing the 100 bar chemistry bottom is wrong: by 60-150 ppm for the column tested, and by more in the coldest
  corner of the prior. Each result is reported with its posterior weight at T(100 bar) below 1450 K.
