# JWST sulfur survey: methods

We measure how much sulfur, carbon and oxygen the atmospheres of 18 transiting giant planets hold. We reduce their public
JWST transit data ourselves, in one way for every planet, and fit every planet with the same photochemical model. The
main result is the sulfur-to-carbon ratio (S/C). The sulfur-to-oxygen ratio (S/O) comes second.

- **Why S/C leads.** Formation models predict it (Crossfield 2023), and in simple tests strongly different morning and evening sides distort it less than S/O. A test with the full chemistry was undecided, and typical starspots lower it more than S/O.
  Its limits: it is an average over the eleven planets above 0.2 Jupiter masses, not a claim about each; that group was chosen after seeing the results; and it
  depends on the photochemistry. Detail: [Reporting](extensive_methods.md#reporting).
- This page gives the main choices and their reasons. Everything smaller is in [`extensive_methods.md`](extensive_methods.md).
- **The spectra and the fits are new.** Every visit was reduced again in December 2026, and all 18 final fits passed their end checks. Some test results still come from earlier fits, and say so.
- [M] is measured, [E] estimated. A visit (one JWST observation) is written program/observation. "Sigma" is the error of the
  quantity named.

## Sample

The sample is 18 planets: 15 that pass every cut below, 2 added by the sulfur rule, and TrES-4b, whose published masses disagree.

### Cuts

- **Planet:** a measured mass from 0.05 to 2 Jupiter masses (MJ) and an equilibrium temperature (Teq) from 700 to 2000 K. An upper limit
  on the mass does not count, and there is no cut on how precise the mass is.
- **Star:** hotter than 4000 K. Cooler M dwarfs have a different ultraviolet field and stronger spots.
- **Data:** a public JWST transit over 3.9-4.6 um, where SO2 and CO2 absorb, with a paper by the team that took it.
- **No strong starspots.** A planet is out when its own JWST paper prefers unocculted spots at about 3 sigma or more.
- **No strong difference between morning and evening limbs**, because our model is one column. The limit is a measured
  difference of 300 K. Eleven of the first 13 planets have no such measurement and pass by default.
- **No need for H- opacity**, which the model does not have.

Thirteen planets were fixed before any of our fits. HAT-P-11b, LTT 9779b and TrES-4b were added after the first 15 fits and
before their own. The limb cut came later and uses no sulfur result. The sulfur rule came after interim fits of WASP-39b and
HD 189733b on published spectra, and before any final fit. It uses published detections only, never our results. A planet
stays in even if its S/O is only a limit. Its condition on the binning was added later still, after we had seen the first
fits of ten planets and read the paper on the one planet it leaves out (V1298 Tau b). The paper must say so. Detail:
[Cuts](extensive_methods.md#cuts).

### The 15 planets that pass the cuts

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
| HAT-P-11b | 0.079 | 0.39 | 805 | 4653 | 2.78-5.13 | NIRSpec G395H (two transits) |
| LTT 9779b | 0.092 | 0.42 | 1955 | 5443 | 1.02-5.13 | NIRSpec G395H, NIRISS SOSS |

These are 30 visits. The masses are the NASA Exoplanet Archive composite values, which the cuts use; the fits use the most precise published
mass ([The two masses](extensive_methods.md#the-two-masses)). Visit numbers and the paper we compare each visit with:
[the longer table](extensive_methods.md#the-15-planets-that-pass-the-cuts).

### Added by the sulfur rule

A planet with a published JWST detection of SO2 at 3 sigma or more is in the sample, whatever cut it breaks, if the detection holds when the binning of the
spectrum changes. GJ 3470b is a stated exception (below). H2S alone does not count. We state each broken cut as a limitation, and give every result with and without these two planets.

- **WASP-107b** (0.104 MJ, 734 K, host 4425 K; 2.46-9.88 um) fails the spot rule at 5.2 sigma. Data: NIRSpec G395H (its NRS1 detector only),
  NIRCam F322W2 and F444W, MIRI LRS.
  - **Its NIRISS spectrum is left out of the new fit** (decided). It is the one planet with a whole spectrum left out because the model cannot fit it. The star's
    surface is the likely cause, not proven, and our model has no term for it. The SO2 bands near 4 and 7-9 um stay in. The visit is still reduced, because it helps
    to set the orbit. The composition depends on this choice. [Detail](extensive_methods.md#changes-and-data-left-out).
- **GJ 3470b** (0.044 MJ, 681 K, host 3600 K; 2.46-4.97 um) breaks the mass, temperature and star cuts. Data: NIRCam F322W2 and F444W.
  Its paper (SO2 at 4.0 sigma) gives no test with other bins. We fitted its published NIRCam spectrum at two bin widths: SO2 is preferred at 2.8 sigma
  in 0.015 um bins and 2.95 in 0.03 um. That is just under the 3 sigma mark we set beforehand, but SO2 does not weaken when the bins widen.
  **It stays in as an exception to the rule** (decided after we had seen this result; the mark stays at 3 sigma). The paper must say so. [Detail](extensive_methods.md#added-by-the-sulfur-rule).

With them, the sample holds the four clear SO2 detections (WASP-39b, WASP-107b, HAT-P-26b, GJ 3470b; Crossfield et al. 2025) and
TOI-1130b (3.6 sigma, not tested with other bins, but it passes every cut). Detail: [Added by the sulfur rule](extensive_methods.md#added-by-the-sulfur-rule).

### Added with a disputed mass

- **TrES-4b** (0.780 MJ, 1784 K, host 6200 K; 2.78-5.13 um) passes the cuts above, but its published masses differ by a factor of 1.85. We use the most precise one, as for
  every planet, and state the dispute as a limitation. Data: NIRSpec G395H.

### Planets that could still be added

WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b pass every cut, but nobody has published their 4 um visit. They join only if it is
published. WASP-127b waits for its own team's paper.
HAT-P-65b, TOI-4010c and TOI-2031 Ab pass all but one: we found no paper by their own teams on their 4 um visits. Detail: [Planets that could still be added](extensive_methods.md#planets-that-could-still-be-added).

### Unpublished data, not used

The survey uses only JWST visits that their own team has published. It does not wait or ask for the others, which are
[listed](extensive_methods.md#unpublished-data-not-used).

### Planets left out

- WASP-52b and HAT-P-18b: strong starspots (3.8 and 5.8 sigma).
- WASP-94Ab and Kepler-12b: strong limb differences (449 +- 83 K and 650 K). They were in the earlier sample.
- WASP-17b: its paper detects H-.
- DS Tuc Ab: only an upper limit on its mass.
- V1298 Tau b: below the mass and temperature floors (0.041 MJ, 688 K). Its paper reports SO2 at 4 sigma, but not when the spectrum is put in wider
  bins, so the sulfur rule does not bring it in. Left out (decided).

## Data

We reduce every published JWST transit of the sample planets ourselves, in five modes, at a resolution of R = 100. Published spectra only check ours
and never enter a fit. Hubble spectra are left out (decided): a test on six planets showed little gain. What single planets needed on top of
these methods is in [Corrections for each planet](#corrections-for-each-planet).

### One published recipe per mode

For each mode we start from one published reduction and reproduce its spectrum. We change a setting only where a test shows that it is defective, or
where a rule for all planets replaces it. [Every setting and its source](extensive_methods.md#reduction-settings-and-their-sources).

| Mode | Published recipe we start from |
| --- | --- |
| NIRSpec G395H and G395M | WASP-15b (Kirk et al. 2025) |
| NIRCam F322W2 and F444W | WASP-80b (Triantafillides et al. 2026) |
| MIRI LRS | WASP-39b (Powell et al. 2024) |
| NIRISS SOSS | HAT-P-12b (Heinke et al. 2026) |

### From raw images to light curves

- **Software:** Eureka! for every mode, except that exoTEDRF does the early NIRISS steps.
- **Cosmic rays:** sudden jumps in a pixel are flagged and left out.
- **Extraction:** the light is collected in a strip of fixed width along the star's trace. The width is the same for every planet in that mode and filter.
- **Software repairs:** on NIRSpec, a gain map that was off by one pixel and an outlier test that did nothing. On NIRISS, a small wavelength shift that was
  applied with the wrong sign on all six spectra.
- **Bad pixels:** one automatic rule finds bad detector columns. On MIRI only the bad row itself is masked, not its neighbours. NIRISS columns lit by another
  star are masked as in the visit's paper.

### Background and neighbouring stars

- **NIRSpec** is cleaned column by column, and **NIRCam** row by row and then column by column. This removes electronic noise as well as sky light.
- **NIRISS:** the background has a step in brightness, so each side gets its own scale. Light from neighbouring stars is subtracted where it could move
  a fitted value by more than a quarter of its error.
- **MIRI:** the sky under the star's image is brighter than the sky beside it. We measure the difference on 26 blank-sky exposures and subtract it.
  This is our own step: no MIRI paper on these planets does it.
  A faint electronic signal (390 Hz) is removed too, as most papers that mention it do. It changes the depths by 3 ppm at most [M].

### Fitting the light curves

A light curve is the star's brightness through the transit. We fit a transit model together with the slow drifts described below, and explore the possible
answers with a standard sampler (MCMC). The sum of all wavelengths is fitted first and gives the orbit and the mid-transit time. Those are then held fixed while each
wavelength bin is fitted for the planet's radius. Points more than 5 sigma from the rest of a light curve are removed. A fit whose sampler has not run long
enough stops the visit.

### Orbit

Each planet has one circular orbit, fitted to all its visits together, with a separate mid-transit time for each detector. In tests with known planets in our real
noise, this cuts the error in a spectrum's slope by about 18 % compared with an orbit for each detector [M]. Five planets have published eccentricities (0.02 to
0.12); ignoring them moves a depth by under 0.3 ppm [M]. [Detail](extensive_methods.md#orbit).

### Slow drifts and the start of a visit

- Every light curve gets a straight line in time, because the brightness drifts during a visit.
- We cut the first 30 min on NIRCam and MIRI, about a minute and a half on NIRISS, and nothing on NIRSpec.
- The detector also settles at the start. A curve that dies away is added only by a rule set beforehand, never chosen from our data: on every MIRI visit,
  and on NIRCam only where that visit's paper fits one, which is HD 189733b.
- MIRI is also corrected for small shifts of the star's image on the detector. The first and last readings of each integration are dropped. Most MIRI papers
  drop the first one (14 of 15).

### Gaussian process for MIRI

MIRI's detector also drifts in ways that no simple curve describes. Our earlier fits treated this as random noise, which made their errors 1.1 to 1.8
times too small. A Gaussian process is a flexible noise model: it takes points close in time to be related, and learns from the light curve how
strongly and for how long. The drift then widens the error on the depth, as it should.

We use the process published for WASP-80b (Triantafillides et al. 2026), with the same settings on all five planets. In
tests it makes the errors about the right size. The other modes get none, since most of their light curves pass the same test without it.
[Detail](extensive_methods.md#changes-and-data-left-out).

### Limb darkening

A star looks darker toward its edge, which shapes the transit. We fix this from stellar models (MPS-ATLAS), matched to each star, and repaired how the
software averages it over a bin. No rule for fitting it freely passed our tests. With two other model sets S/C moves by under half an error
bar on every planet, S/O by about 1 on WASP-80b, and C/O by about 1 on GJ 3470b and WASP-107b and 2 to 3 on WASP-80b.

### Spots, mirror tilts and bad integrations

- Times when the planet crosses a starspot are masked, not modelled.
- A sudden mirror tilt gets a step in brightness only where a paper identified it. An automatic check stops any visit with a large unexplained step. It cannot
  see steps under about 800 ppm.
- An integration (one exposure of the time series) with an impossibly small error is removed automatically.

### Error bars and noise shared between bins

The size of the errors is fitted for each light curve, and the atmospheric fit inflates them no further. Two things are new in the fits launched on 2026-12-24 (decided):

- **Shared noise.** Neighbouring wavelength bins share some noise. Treating them as independent, as the earlier fits did, makes slopes look too certain. Every new retrieval
  uses a published error matrix that describes the sharing (Holmberg & Madhusudhan 2023), measured from what is left of each light curve after its fit.
  On NIRCam, 3 to 16 % of the noise is common to all bins of a detector, and neighbouring bins share up to 30 % more. Elsewhere at most 3 % is common to all bins [M].
- **[Three added errors](extensive_methods.md#errors-added-to-the-fits)** that a light curve cannot show: uneven pixels on NIRCam, the uncertainty of the
  sky correction on MIRI, and MIRI counts that do not follow a star's light exactly. The last makes transits look slightly too shallow at the blue end of MIRI, most on the
  brightest star. We measured it on stars alone, by one rule for all five planets. We do not correct the depths: the fit may shift the MIRI spectrum by this known shape.
  This error was added after the launch, so WASP-80b, HD 209458b and WASP-107b were fitted again with it. On HAT-P-12b and WASP-39b it changes almost nothing, so they need no new fit.

### Accepting a spectrum

Each spectrum must agree with a published one of the same visit within the errors and show no clear slope against it
([exact limits](extensive_methods.md#accepting-a-spectrum)). A failure stops the planet until the maintainer accepts it.
Of the 33 visits, 18 pass, 11 differ for a known and tested reason, and 4 were kept with the cause unknown or only partly known: HAT-P-1b NIRSpec (one detector),
HD 209458b NIRCam F444W, GJ 3470b NIRCam F322W2 and WASP-166b NIRSpec.

### Building the fit input

- We fit 1.02 to 5.1 um, and MIRI from 5 to 10 um. Its longer wavelengths are not reliable enough. MIRI bins are 0.25 um wide.
- Where two instruments overlap, the one with the smaller error is kept.
- Each detector can shift by up to 600 ppm against the bluest one. Only WASP-107b's MIRI shift reaches that limit; a wider one would move no result by more than 0.3 of its error.
- The NIRISS point at the 1.083 um helium line is dropped, because it traces escaping gas that our model does not have.
- Outlier points in the final spectra are listed but never dropped.

[Detail](extensive_methods.md#building-the-fit-input). See also [what is left out](extensive_methods.md#changes-and-data-left-out).

### Still open

- **NIRCam:** on some planets the shorter-wavelength spectrum jumps at 2.89 or 3.39 um, where two of the detector's amplifiers meet. The cause is not known. A test
  on WASP-107b from raw data shows that it is not the detector's electronic noise there. Stating it as a caveat is proposed.

## Corrections for each planet

The numbered items are what we did for that planet beyond the common methods above, or where a common rule had a notable effect on it. "Left alone" lists known issues that we did not correct. Integrations are numbered from the start of the visit.

"Left out of the fit" means a retrieval never sees that data. "Slope" means our spectrum tilts relative to the published one by more than our limit of 3 errors.

### WASP-39b

Data: NIRISS, NIRCam F322W2, NIRSpec G395H, MIRI.

1. **NIRSpec mirror tilt.** The mirror moved during the transit. We removed integrations 270 to 272 and fitted a step in brightness there.
2. **NIRISS bad columns.** We masked the ten narrow wavelength ranges that the published paper masks, plus one in the second order.
3. **NIRISS near 2 um.** We widened that paper's mask by six columns, because they were still about 900 ppm too shallow.
4. **NIRISS neighbouring star.** We subtracted the light of one star, worth up to about 200 ppm.
5. **NIRISS transit time.** The catalogue time is 21 minutes off for this visit, so we started from our own fit.
6. **MIRI sky.** This planet has the largest correction, from about 40 ppm at 5 to 6 um to about 280 ppm at 9 to 10 um.
7. **Overlaps.** We dropped NIRISS at 2.44 to 2.78 um, most of NIRCam at 2.78 to 3.90 um, and one MIRI bin at 5.12 um, in favour of the instrument with smaller errors.
8. **Accepted difference.** Our MIRI spectrum slopes against the published one, because that paper left the extra sky light in.

Left alone: a jump in the NIRCam spectrum at 2.89 um with no known cause (that stretch is left out of the fit, because NIRSpec covers it), and two NIRCam outlier bins near 3.75 and 3.79 um, which stay in. The borrowed ultraviolet spectrum is about 40% fainter, at the wavelengths that matter most, than the one the published WASP-39b model used. That one is borrowed too. The NIRSpec PRISM visit is not used. The NIRISS bin at 0.98 um is about 300 ppm too shallow, mostly because of extra light beside the trace, probably another star's image. The fit starts at 1.02 um, so it is not affected. Figures leave out 0.973 to 0.990 um (decided).

### HD 209458b

Data: NIRCam F322W2 and F444W, MIRI.

1. **MIRI covers only part of the transit** (about the first 28%). We fixed the orbit to the planet's shared orbit and took the mid-transit time from our own two NIRCam visits.
2. **MIRI sky.** The correction is small (up to about 26 ppm) and has the opposite sign to the other planets.
3. **MIRI first reading.** Dropping it, as on every MIRI planet, makes this planet's errors 16% larger. The cost is 4% or less on the others.
4. **Overlap.** We dropped the F444W bin at 3.91 um in favour of F322W2.
5. **Mineral cloud.** We use enstatite, as on the other MIRI planets. One paper prefers forsterite here. The choice moves C/O and S/O by about half an error bar (earlier fit).
6. **Accepted difference, F322W2.** Our errors are smaller than the published ones. Removing the row noise explains part of it.
7. **Accepted difference, F444W, cause unknown.** Our errors are much smaller than the published ones, and part of the gap is not explained.

Left alone: with so little of the MIRI transit observed, the settling curve could trade off against the transit depth. In simulations it biased the depth by only 7 ppm. The F444W light curve has a 15-minute dip of about 250 ppm inside the transit. Another team's light curves show it too. The detector most likely made it, because NIRCam's short-wavelength channel, which watches the same star at the same time, shows a much weaker one at most. Leaving it out would lower all depths by about 27 ppm and barely change their shape, and it does not explain item 7.

### HAT-P-26b

Data: NIRSpec G395H.

1. **No special corrections.** The spectrum passes every check.

Left alone: a possible companion star, never confirmed. If real, it would dilute the depths. No paper on this planet corrects for it.

### HD 189733b

Data: NIRCam F322W2 and F444W.

1. **Starspot crossing.** We masked about 24 minutes of the F322W2 transit (integrations 6500 to 7200).
2. **Settling curve.** Both filters get a curve that dies away at the start of the visit, because the published analysis uses one. No other NIRCam planet has it.
3. **Longer light-curve fits.** Both filters needed more sampling steps to settle.
4. **Overlap.** We dropped the F322W2 bin at 3.90 um in favour of F444W.
5. **Accepted difference, F322W2.** Our spectrum slopes against the published one, which comes from a different pipeline (SPARTA). It agrees with a second published reduction (Fu et al. 2024).

Left alone: starspots the planet does not cross. On the final fit they could move C/O by -0.9 to +0.7 error bars, and typical spots would lower S/C by 0.22 dex (0.6 error bars). A spot cover left unknown would lower it by 0.21 dex and let C/H reach 10 times solar. The borrowed ultraviolet spectrum is also about three to five times fainter below 200 nm than the one published models used. That one is borrowed too.

### HAT-P-12b

Data: NIRISS, NIRSpec G395M, MIRI.

1. **NIRISS likely starspot crossing.** We masked 0.4 to 0.8 hours after mid-transit. The published paper kept this stretch.
2. **NIRSpec hot pixel.** One bad pixel near 4.18 um was not flagged by the detector files. Our outlier repair removed it.
3. **MIRI sky.** The correction is the second largest, up to about 164 ppm.
4. **Overlap.** We dropped the MIRI bin at 5.12 um in favour of NIRSpec.
5. **Accepted difference, NIRISS.** Our spectrum slopes against the published one because of the shared orbit, the spot mask and the limb darkening.
6. **Accepted difference, MIRI.** Our depths are about 250 ppm larger than both published spectra, mostly from the settling curve and the sky correction. We pass against one of the two (TEATRO) and fail against the other (CASCADe). Our copy of the CASCADe spectrum also sits on slightly wrong wavelengths, which affects this comparison only. The published recipe is not public, so what its authors did is inferred.
7. **Longer retrieval.** The run gets a 72-hour limit instead of 24.

Left alone: starspots the planet does not cross. On the final fit, typical ones would raise C/O by 0.7 error bars, leave S/O unchanged and lower S/C by 0.08 dex (0.2 error bars).

### WASP-15b

Data: NIRSpec G395H. This is the reference planet for the NIRSpec recipe.

1. **Stricter cosmic-ray cut.** The published settings let some cosmic rays through after the transit, which made the published depths too deep by about 70 ppm on the redder detector and 27 ppm on the bluer one. The stricter cut is now the rule for all NIRSpec planets.
2. **Hot pixels.** Two bad columns on the bluer detector were not flagged by the detector files. Our outlier repair fixed them.

### HAT-P-30b

Data: NIRSpec G395H.

1. **Accepted difference.** Our redder-detector spectrum slopes against the published one, because the paper used different limb darkening. Nothing else needed special treatment.

### WASP-166b

Data: NIRISS, NIRSpec G395M.

1. **NIRISS small detector window.** The background step cannot be measured on both sides, so there is one background scale instead of two.
2. **NIRISS first order only.** The small window does not record the second order. This costs nothing, because no fit uses it.
3. **NIRISS cleaning.** We used our standard strip width and cosmic-ray step instead of the paper's own.
4. **NIRSpec bad column.** The automatic rule fixed a bin near 3.47 um that was about 500 ppm too deep. The paper masks ten columns by hand instead.
5. **Accepted difference, NIRSpec, partly explained.** Our spectrum slopes against the published one. Most of the slope is explained, and the rest is right at our limit.

### WASP-96b

Data: NIRISS, NIRSpec G395H.

1. **NIRISS image of another star.** We masked 2.044 to 2.058 um, where another star's image lands on the spectrum (an effect of about 750 ppm).
2. **NIRISS neighbouring star.** We also subtracted the fainter, spread-out light of one neighbouring star, worth up to about 105 ppm.
3. **Overlap.** We dropped two NIRISS bins at 2.75 to 2.78 um in favour of NIRSpec.
4. **Wider cloud slope.** The earlier fit pressed against the old limit of 6. The limit is now 12, for every planet.

Left alone: a mirror tilt reported near NIRISS integration 200, because no paper finds a step in brightness there. The NIRSpec depths are about 90 to 120 ppm off the published ones for an unknown reason. The free offsets absorb that. The published NIRSpec spectrum had to be read off a figure. The NIRSpec files are short, so the software uses a different cosmic-ray method there. On WASP-15b the two methods gave the same depths within 1 ppm on average.

### TOI-1130b

Data: NIRISS, NIRSpec G395H.

1. **Transit time.** The other planet in the system pulls this one off schedule, and the catalogue time is wrong by many hours. We measured the time from the data.
2. **NIRISS kink.** The paper reports a kink before the transit, probably a mirror tilt or an antenna move. We removed integration 217 and fitted a step there. The exact integration is provisional.
3. **NIRSpec comparison errors.** The published errors were scaled up by 1.38 before we compared.
4. **NIRISS second order.** It was not compared with a published spectrum. No fit uses it.
5. **Overlap.** We dropped two NIRISS bins at 2.75 to 2.78 um in favour of NIRSpec.

Left alone: the NIRSpec visit is three separate exposures. An offset between them of up to about 30 ppm (60 ppm on the bluer detector) cannot be told apart from the transit, so we fit none.

### NGTS-2b

Data: NIRSpec G395H.

1. **No special corrections.** The spectrum passes. It was compared with the paper's Tiberius reduction, because the paper gives no Eureka! one.

### TrES-4b

Data: NIRSpec G395H. Its published masses differ by a factor of 1.85.

1. **Star radius.** We use 1.81 solar radii, from the paper that gives the mass, and not the archive's 1.66. With 1.66 the planet's gravity came out 26% above the value that the transit and the star's velocity give. With 1.81 it is 6% above.

### HAT-P-11b

Data: NIRSpec G395H, two transits. Its fit has finished and passed its end check.

1. **Star radius.** We use 0.76 solar radii, from the paper that gives the mass, and not the archive's 0.683. With 0.683 the planet's gravity came out 22% above the value that the transit and the star's velocity give for that paper's orbit. With 0.76 it agrees within about 1%. The published orbits differ, and two of the six would favour 0.683.
2. **Longer chains.** The white-light fits take 12,000 steps and not 6,000, because one of them had not settled.

### LTT 9779b

Data: NIRSpec G395H and NIRISS, each cut from a phase curve around its transit. Its fit has finished and passed its end check.

1. **Accepted difference.** The redder NIRSpec detector slopes against the published spectrum, by 3.3 times the slope's error where we allow 3. We accept it with the cause not known. Its other checks pass, and so do all checks on the bluer detector and on NIRISS. With the slope taken out of our spectrum, the fitted O/H and S/O move by at most 0.2 of their errors.

### HAT-P-1b

Data: NIRSpec G395H.

1. **Accepted difference, cause unknown.** Our redder-detector spectrum slopes by about 70 ppm from end to end against the published one. It agrees with the same paper's second reduction (Tswift).

Left alone: on the bluer detector, the first half of the readings within each integration gives transits about 100 ppm deeper than the second half. We keep all readings and do not correct the depths (decided). The detector records slightly too little light at low charge. Corrected for that, S/C would drop by about 0.3 error bars, but this is not settled.

### WASP-80b

Data: NIRCam F322W2 and F444W, MIRI.

1. **F444W starspot crossings.** We masked two stretches (integrations 321 to 330 and 357 to 450). Together they are 58 minutes, or 46% of the transit.
2. **MIRI starspot crossings.** We masked two stretches (integrations 2232 to 2326 and 2690 to 3193). Together they are 48 minutes, or 37% of the transit.
3. **MIRI start of visit.** The paper's own files cut 800 integrations, though its text says 200. We used our common 30 minutes.
4. **Limb darkening.** The star falls between points of the model grid. Using the nearest point instead of interpolating would cost up to 40 ppm. No other planet depends as much on the choice of stellar models. We ran the whole fit again with the Stagger set: C/O falls by at least 1.9 error bars, down to the edge of its prior, S/O falls by 0.9 and O/H rises by 0.9, but S/C moves by only 0.3. Both sets fit the spectrum equally well. We keep ours, because the nearest Stagger star is 357 K too hot. The Kurucz set would lower C/O by about 2.8, an estimate scaled up from a small part of the change.
5. **MIRI sky.** The correction is about 40 ppm.
6. **Overlap.** We dropped the F444W bin at 3.91 um in favour of F322W2.
7. **Accepted difference, F322W2.** Our spectrum slopes against the published one because the paper shifted its limb darkening.
8. **CS2.** This planet is the reason CS2 is included in every fit.

Left alone: the bluest NIRCam points (2.45 to 2.58 um) are about 140 ppm low, which looks like a jump at 2.89 um. The fixed limb darkening explains about a quarter of it, and the rest has no known cause. These points stay in the fit. We have also not measured how much masking this much of the transit weakens the orbit, or how our mask compares with the paper's spot model.

### WASP-107b

Data in the fit: NIRCam F322W2 and F444W, NIRSpec G395H (bluer detector only), MIRI. In the sample because of its SO2, although it fails our starspot cut.

1. **NIRISS left out of the fit.** The model cannot fit it. The star's surface is the likely cause, not proven. We still reduce it, because it helps set the orbit.
2. **NIRSpec redder detector left out.** It has a slope we cannot explain.
3. **NIRSpec starspot crossing.** We masked integrations 800 to 836, about 0.2 to 0.4 hours after mid-transit.
4. **F444W noise spike.** We removed integrations 475 to 489.
5. **NIRISS bad integration.** We removed integration 443, where the whole image jumped. The automatic low-error rule was written because of it.
6. **NIRISS bad columns.** We masked four narrow ranges, near 0.94, 1.10, 1.78 and 1.84 um.
7. **Overlaps.** We dropped F322W2 at 2.78 to 3.71 um in favour of NIRSpec, and the F444W bin at 3.91 um in favour of F322W2.
8. **MIRI sky.** The correction is up to about 50 ppm.
9. **Accepted differences.** F322W2, the bluer NIRSpec detector and NIRISS slope against the published spectra. The main cause is that the papers treat limb darkening differently. On F322W2 the paper's curved time trend matters as well.
10. **Longer retrieval.** The run gets a 72-hour limit instead of 24.
11. **Limb darkening.** The two other sets of stellar models lower C/O by about 1.0 and 1.3 error bars and S/O by about 0.5. Our own set fits the planet's spectrum best.

Left alone:

- NIRCam and NIRSpec disagree in shape between 2.8 and 3.7 um. The likely cause is two jumps in the NIRCam spectrum, at 2.89 and 3.39 um. The fit uses only NIRSpec there, so it does not see the conflict.
- Four outlier bins are kept.
- Three MIRI bins, near 6.6, 7.6 and 7.9 um, show deeper transits than the fit. The gas CS2 would explain the first, but our chemistry makes far too little of it. A silicate cloud that ends near 0.1 mbar explains part of the other
  two; ours reaches the top of the atmosphere. Noise is not ruled out, and a second MIRI transit would tell. Keeping the common model, with this as a caveat, is proposed. Without these features O/H would be up to 50 % higher and S/O 10 to 35 % lower, at most 2.3 and 1.1 of their errors [E].
- There is a dip in the NIRISS light curve as the planet finishes entering the star.
- On the bluer NIRSpec detector, the first half of the readings within each integration gives transits about 170 ppm deeper than the second half.
- The star is active, but its borrowed ultraviolet spectrum does not account for that. Without a starspot term, the metallicity may also come out too high.

### GJ 3470b

Data: NIRCam F322W2 and F444W. In the sample because of its SO2, although it breaks the mass, temperature and star cuts. We tested its published spectrum: SO2 is preferred at 2.8 sigma in 0.015 um bins and 2.95 sigma in 0.03 um bins. That is just under the 3 sigma mark set beforehand, but the signal does not weaken in wider bins. The planet stays in as a stated exception to the 3 sigma mark.

1. **Overlap.** We dropped the F322W2 bin at 3.90 um in favour of F444W.
2. **Longer light-curve fits.** F322W2 needed more sampling steps.
3. **Accepted difference, F322W2, about half explained.** Our spectrum slopes strongly against the published one.
4. **Accepted difference, F444W.** Our spectrum slopes against the published one because the paper used different limb darkening.
5. **Limb darkening.** Only one other set of stellar models covers this star. It would lower O/H and C/O by about 0.6 and 0.7 error bars, but the light curves fit it worse than ours.

Left alone: the paper masks rows with a background star, but those rows are outside our strip. The borrowed ultraviolet spectrum has a likely artefact, worth about 0.2 error bars in S/O (earlier fit). It is unclear whether the NIRCam jump at 2.89 um is present here. Removing it would move S/O by about 0.5 error bars. A second transit with NIRSpec exists but is not published, so we do not use it.

Numbers, sources and tests behind each item: [Notes on single visits](extensive_methods.md#notes-on-single-visits) and [Accepting a spectrum](extensive_methods.md#accepting-a-spectrum).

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
| S/O | 0.01-100 x solar, log-uniform | With C/O it gives S/C, the main result |
| Vertical mixing Kzz, the same at every height | 1e7-1e12 cm^2/s, log-uniform | Poorly known; the data cannot constrain a profile |
| Irradiation temperature (Tirr) | 0.4-1.4 x sqrt(2) Teq, uniform | 1D fits to the limb run cooler than Teq |
| Infrared opacity, log10 kappa_IR (cm^2/g) | -4 to 1, uniform | Floor from Line et al. 2013 |
| Visible-to-infrared opacity ratio, log10 gamma | -3 to log10 2, uniform | Allows mild temperature inversions |
| Internal temperature (Tint) | 100-700 K, uniform | The WASP-39b fit is flat below 250 K; top from Thorngren et al. 2019 |
| Radius at 1 mbar | +-20 % | Ahrer et al. 2026 |
| Power-law cloud, every planet | log10 kappa -7 to 1 at 3.5 um; slope 0-12 | Every planet has the same. The slope limit of 12 is for the new fits; the earlier ones had 6, which WASP-96b pressed against |
| Mineral (Mie) cloud, fits with MIRI only | log10 mass fraction -11 to 0; log10 radius -3 to 1 (um); width 0.5 fixed | Added where a MIRI spectrum is fitted. The mineral is enstatite (MgSiO3) on all five planets |
| Offset of each visit and detector | +-600 ppm | Measured JWST offsets reach 282-482 ppm |
| Planet mass | Normal, at the most precise published value and its error | It sets the gravity |

**Why enstatite.** One mineral for all five planets avoids a choice planet by planet, and no paper on them pins the mineral down. Theory expects enstatite in silicate
clouds whatever the star's magnesium-to-silicon ratio (Calamari et al. 2024). With forsterite (Mg2SiO4) instead, in the earlier fits, the abundances move by 0.05 sigma or less on
WASP-39b, HAT-P-12b and WASP-80b. HD 209458b fits better with enstatite, and the choice moves its C/O and S/O by about half a sigma. Chubb et al. 2026 prefer
forsterite over enstatite alone for that planet once NIRCam and Hubble data join MIRI. On WASP-107b it fits MIRI better than the other silicates.

The sampler is nautilus with 1000 live points, and a final run stops at 3000 effective samples. Most runs that reach their time limit first are continued, at most twice. To save time, each chemistry solve starts from a
similar solved case. Every run therefore ends with a **cold check**: a batch of results is solved again from scratch, and the run fails if the mean metallicity, C/O, Kzz
or S/O shifts by more than 0.125 sigma, or if more than 15 % of them do not solve. A result that does not solve gets one second try, with more steps and with
very rare gases no longer slowing the solver. The second try only serves the check: the fit itself never uses it.

Detail: [Atmospheric model and retrieval](extensive_methods.md#atmospheric-model-and-retrieval) and
[Sampler and warm starts](extensive_methods.md#sampler-and-warm-starts).

### Stellar UV

Ultraviolet light drives the sulfur chemistry, but only three of our hosts have a spectrum in the MUSCLES survey: HAT-P-26, HAT-P-12 and LTT 9779, which use their own. Every other host uses the
MUSCLES star nearest in temperature, scaled to the host. Using another star's UV moves S/O by at most 0.2 sigma on eleven planets and 0.3 on WASP-39b.
Lowering the UV by a factor of 1.5 to 10 moves WASP-39b's S/O by -0.85 sigma and fits worse (ln B -1.9). These numbers are from earlier fits.
Detail: [Stellar UV](extensive_methods.md#stellar-uv).

## Starspots

- No fit has a spot term (decided). The free offsets absorb the part of a spot signal that is the same at all wavelengths.
- Typical spots move S/O by at most about 0.3 sigma. They lower S/C by up to 0.6 sigma (HD 189733b; WASP-80b 0.5) and raise C/O by up to 1.25 (WASP-80b).
- No paper on the first 13 planets that pass the cuts prefers spots, but 8 never tested for them.
- **WASP-107b may need a spot term.** Its NIRISS paper prefers spots at 5.2 sigma, and finds about 40 times too much water without them
  (Krishnamurthy et al. 2026). We leave that spectrum out, but the star is the same.

Detail: [Starspots](extensive_methods.md#starspots).

## Reporting

- Each planet's report gives its abundances, the cold-check numbers and how well each instrument is fitted (chi-square).
- Kzz and S/O are reported beside the share of the prior that the chemistry could not solve. That share is largest at low Kzz, so a lack of
  low-Kzz results is not read as a measurement.
- A fit with MIRI also gives S/O from the samples where the mineral cloud is negligible, if there are any.
- **Uncertain reaction rates**, tested on WASP-39b only: they shift its S/C by about 0.18 dex rms, or 0.07 when rate sets that fit better count more. The fit's own
  error is 0.20.
- There are no S/O classes, no separate pilots and no injection runs with the full chemistry (decided). One small injection test with equilibrium
  gases checks what fitting one edge to a planet with two does to carbon and sulfur.
- **How sure is the SO2?** Each planet gets the number that the WASP-39b papers give (Rustamkulov et al. 2023, 2.7 sigma; Alderson et al. 2023, 4.8 sigma; both quoted by
  Tsai et al. 2023). The spectrum is fitted with and without SO2, and the ratio of the evidences is turned into sigma. SO2 has one amount
  at every height. We quote two numbers for each planet (decided): one with the other gases in chemical equilibrium, as in those papers, and one with a free amount of each gas at one
  temperature. Where they differ, the answer depends on the chemistry assumed. On the published WASP-39b spectra our first number is higher than the papers' (6.1 against 4.8 sigma, 5.2
  against 2.7), so the two are not comparable. The [likely reasons](extensive_methods.md#reporting) are unproven. Both models are simpler than the main fit's, so the numbers say how clearly the
  spectrum shows SO2, not how much sulfur there is. All 18 planets are done (`data/so2_significance/so2_significance.csv`).
- Two checks follow (approved, not yet run on the final fits):
  - **Is H2S needed?** For every planet, the finished run's spectra are computed again without H2S, and we report how much worse the fit gets.
  - **Does a simpler model agree?** WASP-39b, HAT-P-26b and HD 189733b are fitted again with another code (petitRADTRANS) and a model with one
    temperature and a free, constant amount of each gas. Its gas amounts are compared with ours.

Detail: [Reporting](extensive_methods.md#reporting).

## Limitations to state in the paper

Numbers and sources: [the long file](extensive_methods.md#limitations-to-state-in-the-paper).

**The model**

- **One column stands for both limbs.** On WASP-39b, dayside geometry moves the SO2 band by -122 ppm [M]. Only four planets have a measured limb
  difference, and the bias does not simply follow it: HD 209458b has a small one, yet its C/O is 0.12 from one column and 0.39 from two limbs (Maguire et al. 2026).
- **Levels between instruments.** Two JWST instruments, or two detectors of one, can differ by up to about 1 % of the depth, and MIRI mostly sits low. On MIRI most of it is known: two effects of the counts,
  which are in the errors, and our way of adding up the light, which reads MIRI's shortest wavelengths about 0.3 % too shallow. The last is not corrected: it moves no result by more than its error.
  A free offset for each instrument takes a constant step up. On HD 209458b and WASP-107b the MIRI offset trades against the mineral cloud: with it held at zero, HD 209458b's cloud seems thinner, but that is not settled.
- **Light lost along the ramp.** NIRSpec depths are 0.3-0.6 % too deep, NIRCam's about 0.2 % too shallow; NIRISS and MIRI are untested. This is
  an uncertainty, not corrected (decided). S/C moves by at most 0.33 errors, C/O by 1.3 (not settled).
- **Kzz is one number** for every height and gas. Circulation models give a Kzz that changes with height, temperature and gas.
- **UV cross sections ignore temperature.** Hot tables would move O/H, C/O, S/O and Kzz by at most about 0.6 sigma on 12 planets (earlier fits). WASP-39b,
  WASP-107b and HAT-P-1b need a new fit to tell.
- **The network has few reactions that destroy HSO**, a minor sulfur gas: adding the missing ones raises SO2 by about 12 % in a model of WASP-39b. On 24 to 48 draws of each
  finished fit, reweighted, it moves S/O, S/C and S/H by at most about a third of a sigma (WASP-166b: S/O by -0.13 +- 0.05 dex), and WASP-39b's S/O by 0.01 +- 0.03 dex.
- **UV from similar stars** ignores stellar activity. WASP-107 is active.
- **C/O above 1 is for the gas only**, since the model has no graphite. We report such a result as carbon-rich, never as a value (decided). Near C/O 1.2 about a quarter of
  the prior samples do not solve, so the prior is thinner there [M].
- **Missing or poor opacities:** HSO, C6H6 and C2H6 have none, and the CS2 table lacks hot bands, so a CS2 abundance is less certain than the others.
- **Cloud freedom moves S/O:** on WASP-39b the cloud law alone moved it from 0.17 to 2.70 x solar (earlier fits) [M].
- **Tint is not a measurement of interior heat.** With a cold deep atmosphere and strong mixing the 100 bar bottom of the chemistry is wrong, by 60-150 ppm in the
  case tested. Each result states how much of it lies in that cold region.
- **The mass is sampled** (decided), while most published retrievals fix it. A mass 1 sigma higher moves WASP-39b's CO2 band by 131 ppm (3.9 sigma) with the chemistry held.
- **The sampler** can miss a solution narrower than about 1 % of a prior's width.

**The sample and what it can show**

- Models put the cool edge of SO2 near 600 K (Crossfield et al. 2025), and our floor is 700 K, so we do not test that edge. On the warm side SO2 needs
  about 7 x solar metallicity at 800-1000 K and about 21 x at 1650 K [E].
- In the final fits S/O reaches the low end of its prior on seven of the first 15 planets (on HAT-P-30b both ends). 95 % lies below 0.39 x solar on WASP-166b, 3.2 on HD 209458b, 3.7 on WASP-15b, 3.8 on WASP-96b,
  24 on TOI-1130b and 28 on NGTS-2b.
- Ratios are relative to the Sun (Lodders 2020), not to the host star. Host sulfur is measured for about 9 of the 15 hosts checked, and the sources disagree by more than our S/O error.

**Single planets**

- WASP-107b fails the spot rule, so its O/H may be too high, and its composition depends on leaving NIRISS out. GJ 3470b breaks the star, mass and temperature cuts. TrES-4b's published masses differ by a factor of 1.85.
- TOI-1130b was observed in three exposures: before, during and after the transit. An offset between them of up to about 30 ppm (60 ppm on NRS1) cannot be told from
  the transit depth. We fit no step (decided).
- HAT-P-26 may have a companion star (Piskorz et al. 2015, unconfirmed), which would dilute the depths near 4 um. Like every paper on the planet, we do not correct for it.
- HD 209458b's MIRI visit holds only part of the transit, so its orbit is fixed; the mid-transit time comes from our own NIRCam transits.
