# JWST sulfur survey: methods

We measure how much sulfur, carbon and oxygen the atmospheres of 15 transiting giant planets hold. We reduce their public
JWST transit data ourselves, in one way for every planet, and fit every planet with the same photochemical model. The
main result is the sulfur-to-oxygen ratio (S/O).

- This page gives the main choices and the reasons for them. The smaller rules, the numbers, the sources and the notes on
  single visits are in [`extensive_methods.md`](extensive_methods.md), mostly under the same headings.
- **The spectra are new, the fits are not.** Every visit was reduced again in December 2026 with the choices on this page. The finished atmospheric fits used the earlier spectra, and no fit has been run on the new ones yet.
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
results. A planet stays in even if its S/O turns out to be only a limit. Its condition on the binning was added later still, after we had seen the
first fits of ten planets and read the paper on the one planet it leaves out (V1298 Tau b). The paper must say so. Detail: [Cuts](extensive_methods.md#cuts).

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

A planet with a published JWST detection of SO2 is in the sample, whatever cut it breaks, if the detection holds when the binning of the spectrum
changes. H2S alone does not count. We state each broken cut as a limitation, and give every result with and without these two planets.

- **WASP-107b** (0.104 MJ, 734 K, host 4425 K; 2.46-9.88 um) fails the spot rule at 5.2 sigma. Data: NIRSpec G395H (its NRS1 detector only),
  NIRCam F322W2 and F444W, MIRI LRS.
  - **Its NIRISS spectrum is left out of the next fit** (decided). It is the one planet with a whole spectrum left out because the model cannot fit it. The star's
    surface is the likely cause, not proven, and our model has no term for it. The SO2 bands near 4 and 7-9 um stay in. The visit is still reduced, because it helps
    to set the orbit. The composition depends on this choice. [Detail](extensive_methods.md#changes-and-data-left-out).
- **GJ 3470b** (0.044 MJ, 681 K, host 3600 K; 2.46-4.97 um) breaks the mass, temperature and star cuts. Data: NIRCam F322W2 and F444W.
  Its paper (SO2 at 4.0 sigma) gives no test with other bins. We fitted its published NIRCam spectrum at two bin widths: SO2 is preferred at 2.8 sigma
  in 0.015 um bins and 2.95 in 0.03 um. That is just under the 3 sigma mark we set beforehand, but SO2 does not weaken when the bins widen.
  Open: it stays in until the maintainer decides. [Detail](extensive_methods.md#added-by-the-sulfur-rule).

With them, the sample holds the four clear SO2 detections (WASP-39b, WASP-107b, HAT-P-26b, GJ 3470b; Crossfield et al. 2025) and
TOI-1130b (3.6 sigma, not tested with other bins, but it passes every cut). Detail: [Added by the sulfur rule](extensive_methods.md#added-by-the-sulfur-rule).

### Planets that could still be added

WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b pass every cut, but nobody has published their 4 um visit. They join only if it is
published. Five more planets are held in reserve. WASP-127b and HAT-P-11b pass every cut. HAT-P-65b, TOI-4010c and TOI-2031 Ab pass
all but one: we found no paper by their own teams on their 4 um visits. Detail: [Planets that could still be added](extensive_methods.md#planets-that-could-still-be-added).

### Unpublished data, not used

The survey uses only JWST visits that their own team has published. It does not wait for the others or ask for them. They are
[listed](extensive_methods.md#unpublished-data-not-used) as a record of what is left out.

### Planets left out

- WASP-52b and HAT-P-18b: strong starspots (3.8 and 5.8 sigma).
- WASP-94Ab and Kepler-12b: strong limb differences (449 +- 83 K and 650 K). They were in the earlier sample.
- TrES-4b: its published masses differ by a factor of 1.85.
- WASP-17b: its paper detects H-.
- DS Tuc Ab: only an upper limit on its mass.
- V1298 Tau b: below the mass and temperature floors (0.041 MJ, 688 K). Its paper reports SO2 at 4 sigma, but not when the spectrum is put in wider
  bins, so the sulfur rule does not bring it in.

## Data

We reduce every published JWST transit of the sample planets ourselves, in five modes, at a resolution of R = 100. Published spectra only check ours
and never enter a fit. Hubble spectra are left out (decided): a test on six planets showed little gain.

A light curve is the star's brightness through the transit. We fit the sum of all wavelengths for the orbit, then each
wavelength bin for the planet's radius.

### One published recipe per mode

For each mode we start from one published reduction and reproduce its spectrum. We change a setting only where a test
shows that it is defective, or where a rule for all planets replaces it. For NIRSpec the starting point is the BOWIE-ALIGN reduction of WASP-15b
(Kirk et al. 2025). [Every setting and its source](extensive_methods.md#reduction-settings-and-their-sources).

### Orbit

**Orbit:** circular for every planet, although five have published eccentricities (0.02 to 0.12); that moves a depth by under 0.3 ppm [M]. Each
planet has one orbit, fitted to all its visits together, with a separate mid-transit time for each detector. In tests with known planets in our real noise,
this cuts the error in a spectrum's slope by about 18 % compared with an orbit for each detector [M].
[Detail](extensive_methods.md#orbit).

### Slow drifts and the start of a visit

The brightness drifts during a visit, so we fit a straight line in time. The detector also settles at the start. A curve that dies away is
added only by a rule set beforehand, never chosen from our data.

- **NIRCam** gets the curve only where that visit's paper fits one, which is HD 189733b.
- **MIRI** settles for up to about an hour. On all five planets we cut the first 30 min, fit
  a line and one such curve, and correct for small shifts of the star's image on the detector. The first reading of each integration, taken just after the
  detector is reset, is dropped too, as in 14 of 15 MIRI papers. That makes the errors of HD 209458b 16 % larger, and the others' 4 % or less [M]. A faint electronic signal (390 Hz) is removed too, as
  most papers that mention it do. It changes the depths by 3 ppm at most [M].

### Gaussian process for MIRI

MIRI's detector also drifts in ways that no simple curve describes. Our earlier light-curve fits treated this as random noise, which made their errors 1.1 to 1.8
times too small. A Gaussian process is a flexible noise model: it takes points close in time to be related, and learns from the light curve how
strongly and for how long. The drift then widens the error on the depth, as it should.

We use the process published for WASP-80b (Triantafillides et al. 2026), with the same settings on all five planets. In
tests it makes the errors about the right size. The other modes get none, since most of their light curves pass the same test without it.
[Detail](extensive_methods.md#changes-and-data-left-out).

### Limb darkening

A star looks darker toward its edge, which changes the shape of a transit. We fix this from stellar models, and quote the
effect of another set of models as a systematic error. No rule for fitting it freely passed our tests, so C/O and O/H may be slightly off on cool hosts.

### Background and neighbouring stars

- **MIRI:** the sky under the star's image differs slightly from the sky beside it. We measure this on blank-sky exposures and subtract it.
- **NIRISS:** the background has a step in brightness, so each side gets its own scale (WASP-166b allows only one).
  Light from neighbouring stars is subtracted where it matters: WASP-39b and WASP-96b.
- **NIRCam:** electronic noise is removed row by row.

### Error bars and noise shared between bins

The size of the errors is fitted for each light curve, and the atmospheric fit inflates them no further. Two things are new for the next fits (decided):

- **Shared noise.** Neighbouring wavelength bins share some noise. Treating them as independent, as the finished fits do, makes slopes look too certain. Every new retrieval will
  use a published error matrix that describes the sharing (Holmberg & Madhusudhan 2023), measured from what is left of each light curve after its fit.
  On NIRCam, 3 to 16 % of the noise is common to all bins of a detector, and neighbouring bins share up to 30 % more. Elsewhere at most 3 % is common to all bins [M].
- **[Two added errors](extensive_methods.md#errors-added-to-the-fits)** that a light curve cannot show: uneven pixels on NIRCam, and the uncertainty of the
  sky correction on MIRI.

### Spots, mirror tilts and bad pixels

- Times when the planet crosses a starspot are masked, not modelled.
- A sudden mirror tilt gets a step in brightness only where a paper identified it. An automatic check stops any visit with an unexplained step.
- Bad pixels are found by one automatic rule. NIRISS columns lit by another star are masked as in the visit's paper.

### Accepting a spectrum

Each spectrum must agree with a published one of the same visit within the errors and show no clear slope against it
([exact limits](extensive_methods.md#accepting-a-spectrum)). A failure stops the planet until the maintainer accepts it.
Of the 33 visits, 18 pass, 11 differ for a known and tested reason, and 4 were kept with the cause unknown or only partly known: HAT-P-1b NIRSpec (one detector), HD 209458b NIRCam F444W, GJ 3470b NIRCam F322W2 and WASP-166b NIRSpec. One of the accepted, HAT-P-12b with MIRI, agrees with one of its two published spectra. Our
depths are about 250 ppm larger than both, mostly because we follow the star's brightening at the start of the visit with a curve and remove the sky under the star's image. The published recipe is not public,
so what its authors did is inferred.

### Still open

- **NIRCam:** on some planets the shorter-wavelength spectrum jumps at 2.89 or 3.39 um, where two of the detector's amplifiers meet. The cause is not known. A test
  on WASP-107b from raw data shows that it is not the detector's electronic noise there. Stating it as a caveat is proposed.

The long file says [what is left out](extensive_methods.md#changes-and-data-left-out) (MIRI past 10 um, NIRSpec PRISM, one WASP-107b detector and that planet's NIRISS spectrum) and how
[the fit input is built](extensive_methods.md#building-the-fit-input).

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
| Power-law cloud, every planet | log10 kappa -7 to 1 at 3.5 um; slope 0-12 | Every planet has the same. The slope limit of 12 is for the next fits; the finished ones had 6, which WASP-96b presses against |
| Mineral (Mie) cloud, fits with MIRI only | log10 mass fraction -11 to 0; log10 radius -3 to 1 (um); width 0.5 fixed | Added where a MIRI spectrum is fitted. The mineral is enstatite (MgSiO3) on all five planets |
| Offset of each visit and detector | +-600 ppm | Measured JWST offsets reach 282-482 ppm |
| Planet mass | Normal, at the most precise published value and its error | It sets the gravity |

**Why enstatite.** One mineral for all five planets avoids a choice planet by planet, and no paper on them pins the mineral down. Theory expects enstatite in silicate
clouds whatever the star's magnesium-to-silicon ratio (Calamari et al. 2024). With forsterite (Mg2SiO4) instead, the abundances move by 0.05 sigma or less on
WASP-39b, HAT-P-12b and WASP-80b. HD 209458b fits better with enstatite, and the choice moves its C/O and S/O by about half a sigma. Chubb et al. 2026 prefer
forsterite over enstatite alone for that planet once NIRCam and Hubble data join MIRI. WASP-107b could not be tested, because its run had not settled.

The sampler is nautilus with 1000 live points, and a final run stops at 3000 effective samples. To save time, each chemistry solve starts from a
similar solved case. Every run therefore ends with a **cold check**: a batch of results is solved again from scratch, and the run fails if the mean metallicity, C/O, Kzz
or S/O shifts by more than 0.125 sigma, or if more than 15 % of them do not solve. A result that does not solve gets one second try, with more steps and with
very rare gases no longer slowing the solver. The second try only serves the check: the fit itself never uses it.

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
  (Krishnamurthy et al. 2026). That spectrum is left out of our next fit, so the 5.2 sigma no longer rests on data we fit. The caveat stays, since the same star
  is behind the other spectra.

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

- WASP-107b fails the spot rule, so its O/H may be too high, and its composition depends on leaving NIRISS out. GJ 3470b breaks the star, mass and temperature cuts.
- HAT-P-1b: the first readings of NIRSpec's bluer detector give deeper transits than the last ones, there and on WASP-107b, the two planets tested. We keep all readings and correct nothing. If
  half of the effect were real and corrected, HAT-P-1b's S/O would drop by about 0.6 sigma [M].
- TOI-1130b was observed in three exposures: before, during and after the transit. An offset between them of up to about 30 ppm (60 ppm on NRS1) cannot be told from
  the transit depth. We fit no step (decided).
- HAT-P-26 may have a companion star (Piskorz et al. 2015, unconfirmed), which would dilute the depths near 4 um. Like every paper on the planet, we do not correct for it.
- HD 209458b's MIRI visit holds only part of the transit, so its orbit is fixed; the mid-transit time comes from our own NIRCam transits.
