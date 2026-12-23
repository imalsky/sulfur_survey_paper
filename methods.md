# JWST sulfur survey: methods

We measure how much sulfur, carbon and oxygen the atmospheres of 15 transiting giant planets hold. We reduce their public
JWST transit data ourselves, in one way for every planet, and fit every planet with the same photochemical model. The
main result is the sulfur-to-oxygen ratio (S/O).

- This page gives the main choices and the reasons for them. The smaller rules, the numbers, the sources and the notes on
  single visits are in [`extensive_methods.md`](extensive_methods.md), under the same headings.
- **Decided for the next full rerun** marks a choice that is settled but is not in the present spectra and fits.
- [M] is measured, [E] estimated. A visit (one JWST observation) is written program/observation. "Sigma" is the error of the
  quantity named.

## Sample

The sample is 15 planets: 13 that pass every cut below, and 2 added by the sulfur rule.

### Cuts

- **Planet:** a measured mass from 0.05 to 2 Jupiter masses (MJ) and an equilibrium temperature (Teq) from 700 to 2000 K. An upper limit
  on the mass does not count, and there is no cut on how precise the mass is.
- **Star:** hotter than 4000 K. Cooler M dwarfs have a different ultraviolet field and stronger spots.
- **Data:** a public JWST transit over 3.9-4.6 um, where SO2 and CO2 absorb, with a paper by the team that took it.
- **No strong starspots.** A planet is out when its own JWST paper prefers unocculted spots at about 3 sigma or more.
- **No strong difference between morning and evening limbs**, because our model is one column. The limit is a measured
  difference of 300 K. Eleven of the 13 planets have no such measurement and pass by default.
- **No need for H- opacity**, which the model does not have.

The 13 were fixed before any of our fits. The limb cut came later and uses no sulfur result. The sulfur rule came after interim fits
of WASP-39b and HD 189733b on published spectra, and before any final fit. It uses published detections only, never our
results. A planet stays in even if its S/O turns out to be only a limit. Detail: [Cuts](extensive_methods.md#cuts).

### The 13 planets that pass the cuts

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) | Wavelengths (um) | JWST modes in the fit |
| --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 | 1.02-9.88 | NIRCam F322W2, NIRSpec G395H, NIRISS SOSS, MIRI LRS |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 | 2.46-9.88 | NIRCam F322W2 and F444W, MIRI LRS |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 | 2.78-5.13 | NIRSpec G395H |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 | 2.46-4.97 | NIRCam F322W2 and F444W |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 | 1.02-9.88 | NIRSpec G395M, NIRISS SOSS, MIRI LRS |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 | 2.78-5.13 | NIRSpec G395H |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 | 2.78-5.13 | NIRSpec G395H |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 | 1.02-5.12 | NIRSpec G395M, NIRISS SOSS |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 | 1.02-5.13 | NIRSpec G395H, NIRISS SOSS |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 | 1.02-5.13 | NIRSpec G395H, NIRISS SOSS |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 | 2.78-5.13 | NIRSpec G395H |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 | 2.78-5.13 | NIRSpec G395H |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 | 2.46-9.88 | NIRCam F322W2 and F444W, MIRI LRS |

These are 26 visits. The masses are the NASA Exoplanet Archive composite values, which the cuts use; the fits use the most precise published
mass ([The two masses](extensive_methods.md#the-two-masses)). Visit numbers and the paper we compare each visit with:
[the longer table](extensive_methods.md#the-13-planets-that-pass-the-cuts).

### Added by the sulfur rule

A planet with a published JWST detection of SO2 is in the sample, whatever cut it breaks. H2S alone does not count. We state each broken cut as a
limitation, and give every result with and without these two planets.

- **WASP-107b** (0.104 MJ, 734 K, host 4425 K; 1.02-9.88 um) fails the spot rule at 5.2 sigma. Data: NIRSpec G395H (its NRS1 detector only),
  NIRCam F322W2 and F444W, NIRISS SOSS, MIRI LRS.
- **GJ 3470b** (0.044 MJ, 681 K, host 3600 K; 2.46-4.97 um) breaks the mass, temperature and star cuts. Data: NIRCam F322W2 and F444W.

With them, the sample holds the four clear SO2 detections (WASP-39b, WASP-107b, HAT-P-26b, GJ 3470b; Crossfield et al. 2025) and
TOI-1130b (3.6 sigma). Detail: [Added by the sulfur rule](extensive_methods.md#added-by-the-sulfur-rule).

### Planets that could still be added

WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b pass every cut, but nobody has published their 4 um visit. They join when it is
published, or sooner if its team agrees. Five more planets pass every cut and are held in reserve: WASP-127b, HAT-P-11b, TOI-4010c,
HAT-P-65b and TOI-2031 Ab. Detail: [Planets that could still be added](extensive_methods.md#planets-that-could-still-be-added).

### Data possible by email

We do not use public data that its own team has not published, and we have emailed no author (the maintainer's decision). The visits that would help
most are listed in [Data possible by email](extensive_methods.md#data-possible-by-email).

### Planets left out

- WASP-52b and HAT-P-18b: strong starspots (3.8 and 5.8 sigma).
- WASP-94Ab and Kepler-12b: strong limb differences (449 +- 83 K and 650 K). They were in the earlier sample.
- TrES-4b: its published masses differ by a factor of 1.85.
- WASP-17b: its paper detects H-.
- DS Tuc Ab: only an upper limit on its mass.

## Data

We reduce every published JWST transit of the sample planets in five modes, at a resolution of R = 100. No published spectrum enters a
fit; we use them only to check ours.

- **One published recipe per mode.** For each mode we start from one published reduction and reproduce its spectrum with our own pipeline. We then
  change a setting only where a test shows it is defective, or where one of our rules for all planets replaces it.
  - For NIRSpec (G395H and G395M) that recipe is the BOWIE-ALIGN reduction of WASP-15b (Kirk et al. 2025).
  - The published recipe supplies the detector steps, the extraction windows, the background, the removal of 1/f noise (slow electronic noise), the
    saturation handling and the time cut at the start.
- **Software:** Eureka! for every mode, except that exoTEDRF does the first three stages for NIRISS SOSS, where Eureka! alone did
  not pass our check against published spectra in a trial.
- **MIRI LRS is used from 5.0 to 10.0 um only, for every planet.** The published WASP-39b spectrum drops at 10 um in all three of its
  reductions, for no known reason (Powell et al. 2024), and no model fits the drop
  ([MIRI LRS past 10 um](extensive_methods.md#miri-lrs-past-10-um)).
- **MIRI start of visit:** the detector settles for up to about an hour. We now cut 144 s, or longer where the published reduction we compare
  with cut longer. Decided for the next full rerun: cut 30 min and fit an exponential ramp on every MIRI visit.
- **NIRSpec PRISM is not used.** Only WASP-39b has it, other modes cover its band at higher resolution, and its saturated part needs a
  rule of its own.
- **Bad pixels and columns** are found by one automatic rule, never by hand. Columns with light from another star are masked where that
  visit's paper or data record masks them.

Every setting and its source: [Where a setting comes from](extensive_methods.md#where-a-setting-comes-from) and
[Reduction settings and their sources](extensive_methods.md#reduction-settings-and-their-sources).

### Light curves

A light curve is the star's brightness through the transit. We first fit the sum of all wavelengths ("white light") for the orbit, then each
wavelength bin for the planet's radius with that orbit fixed.

- **Orbit:** circular for every planet, although five have published eccentricities (0.02 to 0.12); that moves a depth by under 0.3 ppm [M]. Each
  detector now has its own orbit. Decided for the next full rerun: the two NIRSpec detectors of a visit share one.
- **Baseline:** a straight line in time. An exponential ramp at the start of a visit is added only where that visit's paper fits one, never chosen from our
  data. HAT-P-12b MIRI takes its ramp from another published analysis of the visit.
- **Errors:** each light curve has a fitted factor on its errors. The atmospheric fit adds no further inflation.
- **Limb darkening** (the star looks darker toward its edge) is fixed to the MPS-ATLAS stellar models for each host. We quote the effect of using another
  stellar model as a systematic error.
- **Outliers:** points beyond 5 sigma in time are clipped. An outlying wavelength bin is listed but never dropped.
- **Spot crossings** are masked in time, not modelled. The times come from the visit's paper or its published light curve.
- **Mirror tilts** get a step in flux only where a paper identified the event. An automatic check stops any visit with an unexplained step so that we look at it.
- **Convergence:** a fit is refused when its chain for the radius or the orbit is too short.

Detail: [Orbit](extensive_methods.md#orbit), [Light curves](extensive_methods.md#light-curves),
[Tilt events](extensive_methods.md#tilt-events).

### Accepting a spectrum

We compare each spectrum with a published one of the same visit, after removing a constant offset. It passes when all four hold:

1. the median difference is under 0.5 sigma;
2. under 5 % of the bins differ by more than 2 sigma;
3. our errors are between 0.7 and 1.4 times the published ones;
4. the difference has no slope with wavelength beyond 3 times the slope's error.

- A failure stops the planet until the maintainer accepts it. It is called "known explanation" when a test shows that the spectrum passes once the
  cause is taken out. Otherwise the cause is open, as for HAT-P-1b on the NRS2 detector.
- HAT-P-12b MIRI fails and waits for a decision. Every other visit in the fits passes or has been accepted.
- Every choice made for one visit follows that visit's paper, has a traced cause, or fixes a clear error in the published
  record that causes the disagreement (decided).
- A visit with no published spectrum needs three other checks instead.

Detail: [Accepting a spectrum](extensive_methods.md#accepting-a-spectrum).

### Changes and data left out

Decided for the next full rerun:

- **Noise shared between wavelength bins:** the fits so far treat bins as independent, which makes slopes look too certain on NIRCam and SOSS.
  The next fits use a published error matrix, built from the light-curve residuals, on every planet. It moves the finished fits by up to 0.45 sigma.
- **1/f noise on NIRCam** is removed row by row, which cuts the slope error by 9-17 % on two visits.
- **MIRI errors** are now 1.1 to 1.8 times too small, because detector rows drift slowly. All five visits get the
  published WASP-80b noise model (a Gaussian process), and terms for the position and width of the star's trace.
- **Two small errors are added to the bins** that a light-curve fit cannot see: uneven pixels on every NIRCam visit, and the uncertainty of
  the sky-light correction on every MIRI visit ([detail](extensive_methods.md#errors-added-to-the-fits)).
- **Neighbouring stars on SOSS:** their light is subtracted wherever it could move a fitted value by over 0.25 sigma: WASP-39b and WASP-96b.
- **SOSS background** is scaled separately on each side of its step in brightness, as most papers do. WASP-166b's smaller subarray allows one scale only.

Corrected in finished fits by reweighting their samples: overlapping gas absorption in the spectrum code (all planets), sky light in MIRI, and SOSS wavelengths.

Left out or not done:

- **WASP-107b G395H, detector NRS2:** its slope disagrees with Sing et al. 2024 and we do not know why (open).
- **Free limb darkening:** no uniform rule passed its test. The fixed values may move C/O and O/H by 0.2-0.45 sigma on cool hosts [E].
- **Tuning by hand for one planet** (drifts at the start of a visit, spots): not done.

Detail: [Changes and data left out](extensive_methods.md#changes-and-data-left-out).

### Building the fit input

- Each visit and detector may shift up or down by up to 600 ppm. The bluest one of each planet is the reference and does not shift.
- Where two modes overlap, we keep the more precise one and cut the other.
- One NIRISS bin near 1.083 um is left out of every fit: it holds a line of helium escaping from the planet, which the model lacks.

Detail: [Building the fit input](extensive_methods.md#building-the-fit-input).

## Atmospheric model and retrieval

A retrieval compares many model atmospheres with the spectrum to find which compositions fit. Every planet has the same model and priors (the ranges
allowed before seeing the data). "x solar" means relative to the Sun.

- **Chemistry:** VULCAN 3, which follows reactions, vertical mixing and the breaking of molecules by starlight, with its 2025 network of S, N, C, H and O
  species, from 100 bar to 1e-8 bar.
- **Spectrum:** 100 layers from 10 bar to 1e-8 bar, with pre-computed (correlated-k) opacities.
- **Geometry:** one column at the day-night boundary, with the star 83 deg from overhead (decided), as Tsai et al. 2023 did for WASP-39b.
- **Temperature:** the four-parameter profile of Guillot.
- **Ultraviolet cross sections:** the room-temperature ones for every gas (decided). It is the simplest rule, it has the better data for SO2, and the
  published VULCAN models of WASP-39b do the same (Tsai et al. 2023; Powell et al. 2024).

| Parameter | Allowed range | Why |
| --- | --- | --- |
| Metallicity (O and N together) | 0.1-300 x solar, log-uniform | Room for Neptune-mass planets |
| C/O | 0.025-1.20, uniform | Shape from Ahrer et al. 2026; the edges are ours |
| S/O | 0.01-100 x solar, log-uniform | The science target |
| Vertical mixing Kzz, the same at every height | 1e7-1e12 cm^2/s, log-uniform | Poorly known; the data cannot constrain a profile |
| Irradiation temperature (Tirr) | 0.4-1.4 x sqrt(2) Teq, uniform | 1D fits to the limb run cooler than Teq |
| Infrared opacity, log10 kappa_IR (cm^2/g) | -4 to 1, uniform | Floor from Line et al. 2013 |
| Visible-to-infrared opacity ratio, log10 gamma | -3 to log10 2, uniform | Allows mild temperature inversions |
| Internal temperature (Tint) | 100-700 K, uniform | The WASP-39b fit is flat below 250 K; top from Thorngren et al. 2019 |
| Radius at 1 mbar | +-20 % | Ahrer et al. 2026 |
| Power-law cloud, every planet | log10 kappa -7 to 1 at 3.5 um; slope 0-12 | Every planet has the same. The slope limit of 12 starts at the next full rerun; earlier runs had 6, which WASP-96b presses against |
| Mineral (Mie) cloud, fits with MIRI only | log10 mass fraction -11 to 0; log10 radius -3 to 1 (um); width 0.5 fixed | Added where a MIRI spectrum is fitted |
| Offset of each visit and detector | +-600 ppm | Measured JWST offsets reach 282-482 ppm |
| Planet mass | Normal, at the most precise published value and its error | It sets the gravity |

The sampler is nautilus with 1000 live points, and a final run stops at 3000 effective samples. To save time, each chemistry solve starts from a
similar solved case. Every run therefore ends with a **cold check**: a batch of results is solved again from scratch, and the run fails if the mean metallicity, C/O, Kzz
or S/O shifts by more than 0.125 sigma, or if more than 15 % of them do not solve.

Detail: [Atmospheric model and retrieval](extensive_methods.md#atmospheric-model-and-retrieval) and
[Sampler and warm starts](extensive_methods.md#sampler-and-warm-starts).

### Stellar UV

Ultraviolet light drives the sulfur chemistry, but only two of our hosts have a spectrum in the MUSCLES survey: HAT-P-26 and HAT-P-12, which use their own. Every other host uses the
MUSCLES star nearest in temperature, scaled to the host. Using another star's UV moves S/O by at most 0.2 sigma on eleven planets and 0.3 on WASP-39b.
Detail: [Stellar UV](extensive_methods.md#stellar-uv).

## Starspots

- No fit has a spot term (decided). The free offsets absorb the part of a spot signal that is the same at all wavelengths.
- Typical spots move S/O by at most 0.1 sigma on nine planets and 0.16 on GJ 3470b. HD 189733b's C/O moves by -0.4 to +0.7 sigma.
- No paper on the 13 planets that pass the cuts prefers spots, but 8 never tested for them.
- **WASP-107b may need a spot term.** Its NIRISS paper prefers spots at 5.2 sigma, and finds about 40 times too much water without them
  (Krishnamurthy et al. 2026).

Detail: [Starspots](extensive_methods.md#starspots).

## Reporting

- Each planet's report gives its abundances, the cold-check numbers and how well each instrument is fitted (chi-square).
- Kzz and S/O are reported beside the share of the prior that the chemistry could not solve. That share is largest at low Kzz, so a lack of
  low-Kzz results is not read as a measurement.
- A fit with MIRI also gives S/O from the samples where the mineral cloud is negligible, if there are any.
- There are no injection runs, no S/O classes and no separate pilots (decided).
- Two checks follow the main runs (approved, not run yet):
  - **Is the sulfur gas needed?** For every planet, the finished run's spectra are computed again without SO2, then without H2S, and we report how
    much worse the fit gets.
  - **Does a simpler model agree?** WASP-39b, HAT-P-26b and HD 189733b are fitted again with another code (petitRADTRANS) and a model with one
    temperature and a free, constant amount of each gas. Its gas amounts are compared with ours.

Detail: [Reporting](extensive_methods.md#reporting).

## Limitations to state in the paper

The numbers and sources behind each point are in [the same section of the long file](extensive_methods.md#limitations-to-state-in-the-paper).

**The model**

- **One column stands for both limbs.** On WASP-39b, dayside geometry moves the SO2 band by -122 ppm [M]. Only four planets have a measured limb
  difference, and the bias does not simply follow it: HD 209458b has a small one, yet its C/O is 0.12 from one column and 0.39 from two limbs (Maguire et al. 2026).
- **Kzz is one number** for every height and gas. Circulation models give a Kzz that changes with height, temperature and gas.
- **UV cross sections ignore temperature.** Hot tables would move O/H, C/O, S/O and Kzz by at most about 0.6 sigma on 12 planets. The shifts on WASP-39b,
  WASP-107b and HAT-P-1b are not known without a new fit.
- **UV from similar stars** ignores stellar activity. WASP-107 is active, and GJ 3470b's stand-in star has a likely artefact (0.2 sigma in S/O).
- **C/O above 1 is for the gas only**, since the model has no graphite. We report such a result as carbon-rich, never as a value (decided). Near C/O 1.2 about a quarter of
  the prior samples do not solve, so the prior is thinner there [M].
- **Missing or poor opacities:** HSO, C6H6 and C2H6 have none, and the CS2 table lacks hot bands, so a CS2 abundance is less certain than the others.
- **Cloud freedom moves S/O:** on WASP-39b the cloud law alone moved it from 0.17 to 2.70 x solar [M].
- **Tint is not a measurement of interior heat.** With a cold deep atmosphere and strong mixing the 100 bar bottom of the chemistry is wrong, by 60-150 ppm in the
  case tested. Each result states how much of it lies in that cold region.
- **The mass is sampled** (decided), while most published retrievals fix it. A mass 1 sigma higher moves WASP-39b's CO2 band by 131 ppm (3.9 sigma) with the chemistry held.
- **The sampler** can miss a solution narrower than about 1 % of a prior's width.

**The sample and what it can show**

- Models put the cool edge of SO2 near 600 K (Crossfield et al. 2025), and our floor is 700 K, so we do not test where it disappears with temperature. On the warm side SO2 needs
  about 7 x solar metallicity at 800-1000 K and about 21 x at 1650 K [E].
- S/O is only a limit on WASP-15b and WASP-166b, and unconstrained on TOI-1130b, GJ 3470b, HAT-P-30b and NGTS-2b.
- Ratios are relative to the Sun (Lodders 2020), not to the host star. Host sulfur is measured for about 9 of the 15 hosts checked, and the sources disagree by more than our S/O error.

**Single planets**

- WASP-107b fails the spot rule, so its O/H may be too high. GJ 3470b breaks the star, mass and temperature cuts.
- TOI-1130b was observed in three exposures: before, during and after the transit. An offset between them of up to about 30 ppm (60 ppm on NRS1) cannot be told from
  the transit depth. We fit no step (decided).
- HAT-P-26 may have a companion star (Piskorz et al. 2015, unconfirmed), which would dilute the depths near 4 um. Like every paper on the planet, we do not correct for it.
- HD 209458b's MIRI visit holds only part of the transit, so its orbit is fixed; the mid-transit time comes from our own NIRCam transits.
