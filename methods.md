# The JWST sulfur survey methods

This survey uses JWST transit spectra to study sulfur in the atmospheres of 20 exoplanets. It estimates the
sulfur-to-oxygen ratio, S/O, along with other atmospheric properties. This file is the survey's methods record.
It covers sample selection, data, analysis rules and their reasons, checks, limitations, and the disposition
of earlier drafts and reviews.

## Glossary

| Term | Meaning |
| --- | --- |
| In-house reduction | We use Eureka! to turn raw JWST NIRSpec and NIRCam observations into spectra ourselves. |
| Published spectrum | A spectrum used as its authors published it. It is the fit input for NIRISS SOSS and MIRI LRS, an INTERIM input for NIRSpec and NIRCam, and the reference of the pass bar. |
| Visit | One observing session. The identifier is written as program/observation. |
| Transit, eclipse | The planet passes in front of the star during a transit and behind it during an eclipse. |
| Detector | The sensor that records the light. NRS1 and NRS2 are the two NIRSpec detectors discussed here. |
| Mode | An instrument setup, such as NIRSpec G395H or NIRCam grism with the F322W2 filter. |
| Grism, SOSS, LRS, IFU | A grism disperses light. SOSS is a NIRISS mode. LRS is low-resolution spectroscopy. |
| IFU | An integral field unit records spectra across a field. |
| Light curve | Brightness over time. A white light curve combines wavelengths. A spectroscopic curve uses one bin. |
| Bin, R100 | A bin is a wavelength interval. R is wavelength divided by bin width. R100 means R = 100. |
| Offset group | Depths from one visit and detector share one additive shift. The fit integrates over that shift. |
| Pass bar | The numerical agreement required before an in-house spectrum replaces a published comparison spectrum. |
| Spec, INTERIM spec | A spec configures a retrieval. An INTERIM spec uses published data pending acceptance of replacements. |
| Reserve | A ranked planet that meets the cuts and can be added to the sample. |
| Known-answer test | A test on a case whose answer is known: a reduction against a published spectrum of the same visit, or a sampler run on a made-up posterior. |
| Injection test | A test of whether the analysis recovers a signal put into the data. |
| Retrieval | A fit that estimates atmospheric properties from a spectrum. |
| ln Z, `lnZ` | In a model comparison, ln Z is the log model evidence. In a list of fitted parameters, `lnZ` is the log of the metallicity. |
| Prior, posterior | The parameter distribution before and after using the data, respectively. |
| Ephemeris, phase | An ephemeris predicts transit times. Phase gives the position within an orbit. |
| Teq, Teff | Planet equilibrium temperature and stellar effective temperature, respectively. |
| a/R*, Rp/R* | Orbital semimajor axis and planet radius, each divided by stellar radius. |
| MJ, RJ, um, ppm | Jupiter masses, Jupiter radii, micrometres, and parts per million. |
| [M], [E], [I] | Measured, estimated, and inferred, respectively. |

## Current state

- The maintainer selected 20 planets from the ranked list. No reserve has been added; the candidates are under
  “Planets that could still be added.”
- Six initial reductions have comparison results. HAT-P-26b, WASP-39b (G395H), HAT-P-12b and WASP-166b (G395M)
  pass the bar. TOI-1130b and WASP-96b (G395H) failed it against their first references, each for a cause that
  was found, and the maintainer decided both use the in-house spectra. All six used one orbit shared by the two
  detectors, so all six are rerun with separate detector fits before their spectra are final. Affected specs stay
  INTERIM until then.
- The reduction driver now fits each detector alone through Eureka!'s own white-light fit, and it reproduces the
  earlier fit on a one-detector visit (“Reduction results so far”). The driver was reviewed independently and
  its findings are fixed. No visit has been rerun with it yet: HAT-P-30b, the known-answer visit, is next.
- `hd189733b_all` finished on interim data. `wasp39b_all` stopped unfinished at its 46 h wall-time limit, with
  n_eff 3538 of 5000 and both warm-start warnings raised. It was resumed on 14 Dec (NAS job 140605). Both results
  are in the vulcan-retrieval notes under “Runs.”
- The literature status of every visit was checked on 14 Dec. The results are in “Data by planet.”
- Every planet is run once more on the final data and sample. This final run is called the big run. It has yet to
  launch.

Run results go first into the vulcan-retrieval notes under “Runs.” This file summarizes them. Open work is in `todo.md`.

## Sample

### Eligibility and ranking

Apply one rule to every planet. Add model freedom only where the data can constrain it. Nest each extension so that
it can reduce to the base model. Follow published precedent where available. Otherwise use an objective, stated rule.

- Require a measured mass of 0.05-2 MJ, the most precise published value. An upper limit does not qualify. The
  maintainer adopted no precision cut. A 15 % precision cut would have removed NGTS-2b.
- Require Teq of 700-2000 K.
- Require stellar Teff of at least 4000 K.
- Require public JWST NIRSpec or NIRCam transit data over 3.9-4.6 um. This interval covers the SO2 and CO2 bands.
- A published spectrum is no longer required for eligibility. Every NIRSpec and NIRCam transit is reduced
  in-house. NIRISS and MIRI enter the fit only as published spectra.
- Count only transits of the named planet. Eclipses and transits of other planets do not qualify.
- Apply the stellar contamination rule in “Starspots.”

Two mass values are in use. The search applied the cut to the Exoplanet Archive composite value. The fit fixes
the mass at the single most precise published value in `records/planet_parameters/mass_most_precise.csv`. For WASP-94Ab,
HAT-P-30b, and HAT-P-26b, those values are 0.452, 0.746, and 0.059 MJ, respectively. Their composite values appear
in the sample table. The 15 planets with a row in that file are inside the cut on both values (0.059-1.15 MJ
against 0.062-1.13 MJ) [M]. WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b have no row yet.

For the cut, Teq = Teff / sqrt(2 a/R*), for zero albedo and full redistribution. Use the Archive composite a/R*.
When that value is missing, calculate it as a / R*.

Rank planets by the expected sulfur information, mass precision, wavelength coverage, and population coverage.
Estimate sulfur information by comparing one atmospheric scale height with the bin error near 4 um. Freeze the sample
before looking at any sulfur result. Sulfur detections play no role in ranking. Keep upper limits and unconstrained
results.

The draft record gives the following reasons for the cuts [I, drafts in git history]:

- The host cut keeps M dwarfs out because their UV field differs and their spots are stronger. This was the reason
  given for leaving out GJ 3470b. The ranked table dated 13 Dec reopened the cut. The maintainer kept it.
- No derivation of the 0.05 MJ floor is recorded. It is below the masses of the two lightest planets kept,
  HAT-P-26b at 0.059 MJ and TOI-1130b at 0.062 MJ. It is just below Neptune at 0.054 MJ and above GJ 3470b at
  0.044 MJ.
- TOI-1130b stays in because its mass of 19.8 Earth masses, or 0.062 MJ, clears the 0.05 MJ floor. HAT-P-26b
  also clears it at 18.6 Earth masses.

### Search funnel

The search used the Exoplanet Archive composite table and MAST, the archive that holds JWST data, queried on 10 Dec 2026
[M, `records/planet_selection/`].

| Stage | Count | Record |
| --- | --- | --- |
| Transiting planets screened | 4831 | Archive composite table |
| Passed the mass, Teq, and host cuts in the search | 804 | `cuts_1to4.csv` |
| Had a public JWST transit of the planet over 3.9-4.6 um | 30 | `candidates.csv`, `build_out.txt` |
| Had additional public data with phase fitting neither a transit nor an eclipse | 4 | `candidates.csv`, `build_out.txt` |
| Total candidates | 34 | 20 in the sample, 5 reserves, 6 excluded on individual grounds, 3 unconfirmed as transits |

Of the 804, 116 carry a mass from a mass-radius relation and 19 have no mass. The sample contains none of those
planets. The search scripts do not read the Archive mass-limit flag. The 20 sample planets and 5 reserves all have
flag 0 [M, Archive query of 14 Dec 2026].

The catalogue screen counts a visit as a transit when its midpoint is within 0.1 in phase of mid-transit.
The reduction then verifies the transit from the visit's own light curve (`data/inhouse_reductions/manifest.csv`).

### The 20 planets

The maintainer made the selection from Codex's ranked table dated 13 Dec. The first 13 planets below were kept from
the 14 that already had specs. The last seven were added. The values are the Archive composite values used by the
search [M, `records/planet_selection/candidates.csv`].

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

The values below are Archive composites. Public visits and catalogue phases are from
`records/planet_selection/candidates.csv` [M]. Each candidate would add one or two visits to reduce.

The five reserves pass every cut and rank below the 20. Their order is shown below. The maintainer decided to add
none for now. The reasons come from the ranked table and have not been checked again
[I, `git show 3d73562:methods/drafts/sample_ranking_codex_2026-12-13.md`].

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public transit entries |
| --- | --- | --- | --- | --- |
| WASP-127b | 0.165 | 1422 | 5620 | G395H 2437/1 |
| HAT-P-11b | 0.079 | 805 | 4653 | G395H 4105/1, 4105/2 |
| TOI-4010c | 0.064 | 905 | 4960 | PRISM 5894/1, 5894/2 |
| HAT-P-65b | 0.554 | 1824 | 5872 | PRISM 3969/4, 3969/6 |
| TOI-2031 Ab | 0.800 | 1357 | 6490 | G395H 9025/4 |

- WASP-127b was in the sample. It moved out because about 10 % of the star's flux was in the slit. Its reduction
  fails the bar on NRS2.
- HAT-P-11b has two bright visits and an active star.
- The TOI-4010c proposal predicts saturation at short wavelengths.
- The ranked table assigns TOI-4010 visit 5894/1 to planet b. The search table assigns it to planet c. The
  assignment is unverified.
- HAT-P-65b is near the hot edge. Its mass is known to 16.5 %.
- TOI-2031 Ab's mass is known to 28.8 %. The mass is fixed in the fit.

The following three planets pass the Teq and host cuts, but no public visit is confirmed as a transit of the
planet, so none is eligible yet. HIP 67522c also has only a mass upper limit, which fails the measured-mass rule.
Their light curves would show whether the visits are transits of the named planets.

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public visits | Catalogue phase |
| --- | --- | --- | --- | --- | --- |
| HIP 67522c | 0.069, upper limit | 917 | 5675 | G395H 2498/1 | -0.32 |
| TOI-849b | 0.132 | 1932 | 5257 | G395M 5967/2, 5967/3, 5967/11 | +0.35 |
| WASP-47b | 1.177 | 1264 | 5565 | G395H 3615/1, 3615/2 | -0.24, -0.19 |

### Planets left out

The following six candidates are out on their own grounds. The first five pass every cut; DS Tuc Ab does not.
Adding any of them would require a change to the sample rules.

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public transits | Reason |
| --- | --- | --- | --- | --- | --- |
| WASP-107b | 0.104 | 734 | 4425 | G395H 1224/3, F444W 1185/9 | Spot rule, 5.2 sigma |
| WASP-52b | 0.460 | 1301 | 5000 | G395H 3969/3 | Spot rule, 3.8 sigma on G395H |
| HAT-P-18b | 0.175 | 847 | 4870 | G395M 5844/1 | Unocculted spots at 5.8 sigma on NIRISS |
| TrES-4b | 0.780 | 1784 | 6200 | G395H 3838/1 | Published masses differ by a factor of 1.85. The fit fixes mass. |
| WASP-17b | 0.780 | 1546 | 6550 | G395H 1353/3 | Needs H-, which was removed from the model. |
| DS Tuc Ab | under 1.30 | 851 | 5428 | G395H 6670/1 | The Archive's 1.30 MJ is an upper limit. |

DS Tuc Ab fails the measured-mass rule: its Archive entry has mass-limit flag 1 [M, Archive query of 14 Dec
2026]. The earlier record grouped it with the planets that pass every cut. It stays out; the maintainer left
this to the recommendation.

The following planets miss one cut narrowly and have public data in the required band. Transit status was not
checked
[M, `records/planet_selection/near_miss.txt`].

| Cut missed | Planet and value | Mode |
| --- | --- | --- |
| Host below 4000 K | TOI-3757b, 3913 K | PRISM |
| Host below 4000 K | HATS-75b, 3790 K | PRISM |
| Host below 4000 K | HATS-6b, 3724 K | PRISM |
| Host below 4000 K | TOI-3714b, 3660 K | PRISM |
| Host below 4000 K | TOI-5205b, 3430 K | PRISM |
| Planet above 2000 K | KELT-7b, 2041 K | G395H |
| Planet above 2000 K | WASP-19b, 2113 K | PRISM |
| Planet above 2 MJ | NGTS-10b, 2.16 MJ | PRISM |

HAT-P-14b is above the mass cut. GJ 3470b is below the 0.05 MJ floor at 0.044 MJ and has an M-dwarf host below
4000 K [M, `records/planet_selection/near_miss.txt`].

## Data by planet

Every JWST time-series visit of the 20 planets is listed below, with what the survey does with it. Dates and
identifiers are from MAST [M, `records/planet_selection/all_jwst_visits.csv`]. The publication status of each visit is
from the literature check of 14 Dec 2026 [I, `records/planet_selection/literature_status.md`, which gives the passage
behind each row]. The survey reduces 26 visits itself; all were public on 14 Dec 2026.

How to read the table:

- **We reduce it** means an in-house reduction from the raw data. The “Published spectrum” column then names the
  spectrum it is compared with. “None” means no published spectrum exists for the pass bar (“Acceptance and
  assembly of spectra” says what replaces it).
- **We use the published spectrum** applies to NIRISS SOSS and MIRI LRS.
- **A row in bold is public data with no published spectrum we can download.** These are the visits where writing
  to the authors could add data. The last column names who to ask: the author of the paper in preparation where
  one is announced, otherwise the principal investigator on MAST.

The fit plan has no published NIRISS SOSS or MIRI LRS input for HAT-P-26b, HD 189733b, WASP-15b, HAT-P-30b,
Kepler-12b, or NGTS-2b. For the seven added planets, the published NIRISS and MIRI inputs, the system numbers and
the specs are still to be assembled (`todo.md`).

| Planet | Mode | Program/obs. | Date | What the survey does | Published spectrum of this visit | Who to ask |
| --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | NIRISS SOSS | 1366/1 | 2022-07-26 | We use the published spectrum. | Feinstein et al. 2023; Carter et al. 2024 | |
| WASP-39b | NIRCam F322W2 | 1366/2 | 2022-07-22 | We reduce it. | Ahrer et al. 2023 | |
| WASP-39b | NIRSpec G395H | 1366/3 | 2022-07-30 | We reduce it. | Alderson et al. 2023; Carter et al. 2024 | |
| WASP-39b | NIRSpec PRISM | 1366/4 | 2022-07-10 | We reduce it. | Rustamkulov et al. 2023; Carter et al. 2024 | |
| WASP-39b | MIRI LRS | 2783/1 | 2023-02-14 | We use the published spectrum. | Powell et al. 2024 | |
| WASP-39b | NIRSpec G140H | 8017/1 | 2025-08-02 | Not used (recommended, see below). | None | Luis Welbanks |
| WASP-39b | NIRSpec G235H | 8017/2 | 2026-06-15 | Not used (recommended, see below). | None | Luis Welbanks |
| WASP-94Ab | NIRSpec G395H | 3154/1 | 2024-06-07 | We reduce it. | Ahrer et al. 2025 | |
| WASP-94Ab | NIRISS SOSS | 5924/4 | 2024-10-11 | We use the published spectrum. | Mukherjee et al. 2026 | |
| HD 209458b | NIRCam F322W2 | 1274/2 | 2022-11-10 | We reduce it. | Xue et al. 2024 | |
| HD 209458b | NIRCam F444W | 1274/3 | 2022-11-06 | We reduce it. | Xue et al. 2024 | |
| HD 209458b | MIRI LRS | 2667/51 | 2023-07-14 | We use the published spectrum. | Chubb et al. 2026 (ingress and 19 % of the transit) | |
| **HD 209458b** | **NIRISS SOSS** | **9709/13** | 2026-10-25 | **No published spectrum.** Observed in Oct 2026: too recent to ask. | None | David K. Sing |
| **HAT-P-26b** | **MIRI LRS** | **1177/6** | 2023-06-10 | **No published spectrum.** | None (Alderson et al. in prep.) | Alderson; PI Thomas P. Greene |
| **HAT-P-26b** | **NIRISS SOSS** | **1312/1** | 2023-07-02 | **No published spectrum.** | None (MacDonald et al. in prep.) | MacDonald; PI Nikole Lewis |
| HAT-P-26b | NIRSpec G395H | 1312/3 | 2023-06-15 | We reduce it. | Gressier et al. 2025 | |
| HD 189733b | NIRCam F322W2 | 1633/4 | 2022-08-29 | We reduce it. | Fu et al. 2024; Zhang et al. 2025 | |
| HD 189733b | NIRCam F444W | 1633/5 | 2022-08-25 | We reduce it. | Fu et al. 2024; Zhang et al. 2025 | |
| **HD 189733b** | **MIRI LRS** | **2001/1** | 2022-09-16 | **No published spectrum.** | None | Michiel Min |
| HAT-P-12b | MIRI LRS | 1281/1 | 2023-06-07 | We use the published spectrum. | Heinke et al. 2026 (the MIRI reduction is credited to Bouwman et al. in prep.) | |
| HAT-P-12b | NIRSpec G395M | 1281/2 | 2023-02-11 | We reduce it. | Crouzet et al. 2025 | |
| HAT-P-12b | NIRISS SOSS | 1281/3 | 2023-06-20 | We use the published spectrum. | Heinke et al. 2026 | |
| HAT-P-12b | MIRI LRS slit | 6219/1 | 2025-03-26 | Not in the fit plan; 1281/1 covers the band. Not decided. | Figure only (Dyrek et al. 2026, arXiv:2608.04110) | Achrene Dyrek |
| WASP-15b | NIRSpec G395H | 3838/4 | 2024-01-26 | We reduce it. | Kirk et al. 2025 | |
| HAT-P-30b | NIRSpec G395H | 3838/5 | 2024-03-10 | We reduce it. | Claringbold et al. 2026 | |
| **HAT-P-30b** | **NIRISS SOSS** | **5924/6** | 2025-03-31 | **No published spectrum.** | None | David K. Sing |
| WASP-166b | NIRSpec G395M | 2062/3 | 2024-01-16 | We reduce it. | Mayo et al. 2025 | |
| WASP-166b | NIRISS SOSS | 2062/4 | 2023-12-31 | We use the published spectrum. | Mayo et al. 2025 | |
| WASP-96b | NIRISS SOSS | 2734/2 | 2022-06-21 | We use the published spectrum. | Radica et al. 2023; Wang et al. 2026 | |
| WASP-96b | NIRSpec G395H | 4082/1 | 2024-08-10 | We reduce it. | arXiv:2604.05049 | |
| Kepler-12b | NIRSpec PRISM | 3969/1 | 2024-07-01 | We reduce it. | Holmberg et al. 2026 | |
| Kepler-12b | NIRSpec PRISM | 3969/5 | 2024-04-21 | We reduce it. | Holmberg et al. 2026 | |
| Kepler-12b | MIRI LRS | 7849/4 | 2026-06-12 | Not public until 2027-06-13. | None | |
| Kepler-12b | MIRI LRS | 7849/7 | 2026-07-26 | Not public until 2027-07-29. | None | |
| TOI-1130b | NIRSpec G395H | 3385/1 | 2025-04-04 | Not used: a transit of planet c. | None | |
| TOI-1130b | NIRSpec G395H | 3385/2 | 2024-08-20 | We reduce it. | Barat et al. 2026 | |
| TOI-1130b | NIRISS SOSS | 3385/3 | 2024-09-07 | Not used: holds no transit of planet b. | None | |
| TOI-1130b | NIRISS SOSS | 3385/4 | 2024-08-24 | We use the published spectrum. | Barat et al. 2026 | |
| NGTS-2b | NIRSpec G395H | 3838/3 | 2024-07-10 | We reduce it. | Fairman et al. 2026 | |
| **NGTS-2b** | **NIRISS SOSS** | **5924/5** | 2025-06-27 | **No published spectrum.** | None | David K. Sing |
| WASP-69b | NIRSpec G395H | 3712/1 | 2024-09-30 | We reduce it. | None | Patricio E. Cubillos (comparison only) |
| **WASP-69b** | **MIRI LRS** | **3712/2** | 2024-10-04 | **No published spectrum.** | None | Patricio E. Cubillos |
| **WASP-69b** | **NIRISS SOSS** | **5924/2** | 2025-05-04 | **Published as a figure only.** | Figure only (Wang et al. 2026, arXiv:2608.19756, submitted) | Le-Chris Wang |
| **HAT-P-1b** | **NIRISS SOSS** | **1201/3** | 2023-07-20 | **No published spectrum.** | None (Schmidt et al. in prep.) | Schmidt; PI David Lafreniere |
| **HAT-P-1b** | **MIRI LRS** | **2950/1** | 2024-10-27 | **No published spectrum.** | None | Rens Waters |
| HAT-P-1b | NIRSpec G395H | 5924/8 | 2024-11-18 | We reduce it. | Figure only (Ashtari et al. 2026) | Ashtari (comparison only) |
| **WASP-80b** | **MIRI LRS** | **1177/1** | 2022-09-24 | **Published as a figure only.** | Figure only (Triantafillides et al. 2026, arXiv:2604.13168; data promised at final submission) | Triantafillides |
| WASP-80b | NIRCam F322W2 | 1185/2 | 2022-10-30 | We reduce it. | Bell et al. 2023 | |
| WASP-80b | NIRCam F444W | 1185/103 | 2023-10-06 | We reduce it. | Figure only (Triantafillides et al. 2026) | Triantafillides (comparison only) |
| **WASP-80b** | **NIRISS SOSS** | **5924/3** | 2024-10-20 | **Only morning and evening limb spectra are public.** | Fu et al. 2025 (limb spectra); full spectrum: Gascon et al. in prep. | Gascon; PI David K. Sing |
| WASP-131b | NIRSpec G395H | 9709/10 | 2026-07-03 | We reduce it. | None | David K. Sing (comparison only) |
| **WASP-63b** | **NIRISS SOSS** | **2113/5** | 2023-09-28 | **No published spectrum.** | None | Nestor Espinoza |
| WASP-63b | NIRSpec G395H | 5924/9 | 2025-01-31 | We reduce it. | None | David K. Sing (comparison only) |
| HATS-72b | NIRSpec G395M | 2594/1 | 2023-11-15 | Not used: ends before the transit. | None | |
| HATS-72b | NIRSpec PRISM | 5924/10 | 2025-06-16 | We reduce it. | None | David K. Sing (comparison only) |
| HATS-72b | MIRI LRS | 7849/1 | 2026-06-02 | Not public until 2027-06-03. | None | |
| WASP-6b | NIRSpec PRISM | 5924/16 | 2025-10-16 | We reduce it. | None (Fu et al. in prep.) | David K. Sing (comparison only) |

Who to write to, most useful first [I, the literature check]:

1. WASP-80b MIRI 1177/1 (and F444W 1185/103): Triantafillides.
2. WASP-69b MIRI 3712/2 (and G395H 3712/1): Cubillos.
3. WASP-69b SOSS 5924/2: Wang.
4. HAT-P-26b MIRI 1177/6 and SOSS 1312/1: Alderson and MacDonald, or the PIs Greene and Lewis.
5. HAT-P-1b MIRI 2950/1: Waters. HAT-P-1b SOSS 1201/3: Schmidt or Lafreniere.
6. HD 189733b MIRI 2001/1: Min.
7. WASP-80b SOSS 5924/3: Gascon or Sing.
8. HAT-P-30b SOSS 5924/6 and NGTS-2b SOSS 5924/5: Sing.
9. WASP-63b SOSS 2113/5: Espinoza.

### Source matches and visit exceptions

- For WASP-39b SOSS, the manifest lists Feinstein et al. 2023 and Carter et al. 2024. It does not say which
  reduction the fit uses. The same holds for WASP-96b SOSS (Radica et al. 2023 and Wang et al. 2026).
- The manifest names no program or observation, so each link between a published spectrum and a visit comes from
  the paper's own text (a program number or a date) or, where the paper gives neither, from the visit being the
  only one in that mode. The literature file marks which.
- HD 209458b 2667/51 is the visit of Chubb et al. 2026 (arXiv:2606.00177, Zenodo 10.5281/zenodo.20089901). It
  covers the ingress and 19 % of the transit, so the visit file flags it `neither`.
- TOI-1130b. The Archive ephemeris is stale for this system, which has transit timing variations: it puts the
  transit in 3385/2 at phase 0.45. The visit file therefore uses the mid-transit time measured from the 3385/2
  light curve [M, `code/reduction_pipeline/targets.toml`]. Barat et al. 2026 date their two transits of planet b to
  20 Aug 2024 (G395H) and 24 Aug 2024 (SOSS), which are 3385/2 and 3385/4, one period apart. Visit 3385/1 is a
  transit of planet c [M, `records/planet_selection/candidates.csv`, phase per observation]. Visit 3385/3 falls 3.54
  periods of planet b after 3385/4 and 25.00 periods of planet c before 3385/1, so it is taken to be a planet c
  visit [I]. Nobody has published it.
- HATS-72b 2594/1 has catalogue phase -0.05, which passes the 0.1 screen only because the period is 7.3 d. The
  MAST time span is JD 2460263.526-2460263.795. It ends 4.5 h before predicted ingress. The Archive ephemeris
  gives mid-transit at JD 2460264.048 and places mid-transit in the middle of PRISM visit 5924/10. The light
  curve of 2594/1 was not inspected. The maintainer left its exclusion to the recommendation [M, MAST times and
  Archive ephemeris queried 14 Dec 2026].
- WASP-39b 8017/1 (G140H) and 8017/2 (G235H) are public NIRSpec transits that the survey does not reduce. The
  maintainer asked for a recommendation on 14 Dec, and the recommendation is to leave them out: no other planet
  has these modes, and NIRISS SOSS covers the band. They are the one exception to “every public NIRSpec transit.”
- Dates differ from MAST in three papers: Triantafillides et al. give the MIRI date as 2023 in one place (MAST:
  2022), Dyrek et al. write program 6215 once (MAST: 6219), and Maguire et al. 2026 date the two
  HD 209458b NIRCam visits of program 1274 to 10 and 16 Nov 2022 (MAST: 10 and 6 Nov) [I, the literature check].

### Archive rows left out of the visit table

An eclipse is outside the transit sample. The image rows are the short-wavelength photometry taken beside a NIRCam
grism exposure; the survey does not download them. The MIRI IFU rows are not LRS spectra, and no published
transmission spectrum of them is in hand (not searched).

| Reason | Planet | Program/observation and rows |
| --- | --- | --- |
| Eclipse | WASP-39b | 5634/1 G395H |
| Eclipse | HAT-P-26b | 1312/6 MIRI LRS, 1312/104 G395H |
| Eclipse | HD 189733b | 1185/1 F444W and WLP4 image, 1274/1 F322W2 and WLP4 image |
| Eclipse | HD 189733b | 2021/1, 2021/2, and 2021/11 MIRI LRS |
| Eclipse | WASP-69b | 1177/3 MIRI LRS, 1185/6 F322W2 and image, 1185/7 F444W and image |
| Eclipse | HAT-P-1b | 1201/4 SOSS |
| Eclipse | WASP-80b | 1177/2 MIRI LRS, 1185/4 F322W2 and image, 1185/5 F444W and image, 1201/7 SOSS |
| Grism companion image | WASP-39b | 1366/2 F210M and WLP8 |
| Grism companion image | HD 209458b | 1274/2 and 1274/3 WLP4 |
| Grism companion image | HD 189733b | 1633/4 and 1633/5 WLP4 |
| Grism companion image | WASP-80b | 1185/2 and 1185/103 F210M and WLP8 |
| MIRI IFU | HD 189733b | 1633/1 CH12-SHORT and CH34-SHORT |
| MIRI IFU | HD 189733b | 1633/2 CH12-MEDIUM and CH34-MEDIUM |
| MIRI IFU | HD 189733b | 1633/3 CH12-LONG and CH34-LONG |
| Catalogue flag `neither` | Kepler-12b | 7849/2 MIRI LRS |

The candidate phase record also identifies WASP-39b 5634/1, HAT-P-26b 1312/104, and HD 189733b 1185/1 and 1274/1
as eclipses [M, `records/planet_selection/candidates.csv`, phase per observation].

## Reduction method

### Recipe and literature basis

The maintainer chose Eureka! at R100 and the BOWIE-ALIGN recipe (Ahrer et al. 2026) for every public NIRSpec
(G395H, G395M, PRISM) and NIRCam grism transit, for all 20 planets. This includes the four BOWIE-ALIGN G395H planets:
HAT-P-30b, NGTS-2b, WASP-15b, and WASP-94Ab. Their published Eureka! files serve only as known-answer references.
NIRISS SOSS and MIRI LRS keep their published spectra and their authors' reduction geometry.

#### Orbits

Fit each detector's white light curve separately for mid-transit time, a/R*, inclination, Rp/R*, baseline,
and error multiplier. Hold that detector's mid-transit time, a/R*, and inclination fixed in its spectroscopic fits.
The white-light fit is Eureka!'s own (its `white_fixed` parameters), not separate code. The orbit is circular in
every fit. Barat et al. 2026 fix a small eccentricity for TOI-1130b; whether other papers do is not checked.

The maintainer chose the BOWIE-ALIGN Eureka! practice. That practice fits the detectors separately for WASP-15b,
TrES-4b, WASP-94Ab, KELT-7b, and HAT-P-30b. Analyses that combine data sets use a shared orbit, including
Carter, May et al. 2024 for WASP-39b, the GJ 1132b papers, and the WASP-96b paper. The outside recipe review
recommended a shared orbit. The HAT-P-30b paper tested a simultaneous fit. The spectra shifted by 32 ppm on
NRS1 and 26 ppm on NRS2, with no shape change. The free offset for each group absorbs those shifts
[I, `records/reduction_recipe_notes/recipe.md` and `records/reduction_recipe_notes/reviews/field_audit_g395.md`,
“What the field does with NRS1 and NRS2”].

Fit each visit separately for WASP-39b, Kepler-12b, HD 189733b, HD 209458b, and WASP-80b. The maintainer left
this to the simpler practice that someone has published. It follows the public set of control files. The review reports a joint fit of two visits in the
Kepler-12b paper and a joint fit of seven light curves in Carter, May et al. 2024. The approach in the
HD 189733b, HD 209458b, and WASP-80b papers has yet to be checked.

#### Control files and light curves

The maintainer asked that every rule here be the field's normal practice, and decided the rules on errors,
crossing masks, bins and limb darkening. Each other bullet says where its rule comes from. Four numbers are this
survey's own and have no published source: the two screen limits under “Tilt events”, the chain floor under
“Chains”, and the width of the uniform prior on a tilt step (0.1 in relative flux either way, about 35 times the
one step fitted so far). The first three only stop a visit; none of the four shapes a spectrum.

A setting comes from the first of these that states it: the text of the spectroscopic paper on that visit,
then that paper's published Eureka! control file; for NIRSpec, the text of the HAT-P-30b paper, which is the
BOWIE-ALIGN recipe the survey copies; a value on which every BOWIE-ALIGN control file agrees; the official
Eureka! template. A control file is the reducer's last saved state, so the paper's text comes first where the two
differ. The white-light set of 37 systems is a transit-timing study with no spectroscopic fits, so it is used
for information only. The files in hand are recorded in
`records/reduction_recipe_notes/public_control_files/SOURCE.md`, with the tables `compare_settings.log` and
`bowie_align_settings.log` [M].

The published BOWIE-ALIGN files are not one recipe [M, `bowie_align_settings.log`]. The two WASP-15b reductions
and the TrES-4b reduction disagree on the Stage 3 outlier thresholds, the background half-width, the Stage 4
clipping box, the limb-darkening treatment and the chains. Where they disagree, the survey's value must be one
of theirs, and it is: every Stage 3 value of the survey lies in their range. They all agree, and the survey
differs, on four settings: the wavelength-correction step of Stage 2 is on (`skip_wavecorr` False; the survey
skips it, as the Eureka! 1.4 template does), the Stage 3 window ends at column 2040 (survey: 2044), the
least-squares tolerance is 1e-6 (survey: 1e-7), and the priors on Rp/R* and the baseline are Normal (survey:
uniform). The trace mask of Stage 1 is 8 pixels in the files and 10 in the HAT-P-30b paper's text, which the
survey follows. The wavelength correction was measured on the published WASP-15b Stage 1 images: it moves the
wavelengths by 0.012 nm at most, 0.02 pixel, against bins 28 to 52 nm wide
[M, `records/reduction_recipe_notes/public_control_files/wavecorr_size.log`]. So the survey keeps skipping it. The
other three are kept as they are until the HAT-P-30b paper's own control files (Zenodo 18682265) are in hand.

| Public control files | Status |
| --- | --- |
| WASP-39b NIRCam F322W2, Stages 1-6, Ahrer et al. 2023 | In hand |
| White light curves of 37 systems, Stages 1-5 | In hand. A transit-timing study with no spectroscopic fits. |
| BOWIE-ALIGN WASP-15b (two reductions) and TrES-4b, Stages 1-6, records 14779026 and 15097695 | In hand, with their Stage 1 images and light curves |
| BOWIE-ALIGN HAT-P-30b, WASP-94Ab, NGTS-2b and KELT-7b, records 18682265, 15430203, 18864528 and 17092001 | Not in hand. Zenodo refuses this machine; the maintainer downloads them. |
| WASP-80b F322W2, Stages 1-6, Bell et al. 2023, record 8264964 | In hand |
| WASP-39b PRISM, F322W2 and G395H, Stage 4, Carter, May et al. 2024, record 10161743 | In hand |
| G395M and NIRCam F444W spectroscopic reductions, and PRISM Stages 1-3 | No public control file found. |

The white-light set includes 16 of the survey's 26 visits.

- **Baseline.** The baseline describes changes in the measured signal over time outside the transit model. Use a
  line in time. Add an exponential ramp if the white light curve prefers it by a BIC difference above 10.
  BIC is the Bayesian information criterion. The ramp is nested in the line model. Use the same threshold for
  every visit. The Kepler-12b and HD 189733b papers fit a ramp. The public control-file set uses one on 24 of its
  84 fits. The threshold of 10 is the survey's. The maintainer left this rule to the simplest well-supported
  method.
- **Tilt events.** A mirror tilt event shows as an abrupt change in the width of the spectral trace and a jump
  in flux. The WASP-39b G395H paper (Alderson et al. 2023) includes a pipeline that locates the event with a
  running median of trace width, fits a constant flux offset after it and removes the first affected integration.
  The survey does the same, as the maintainer asked. The known events are listed in
  `code/reduction_pipeline/targets.toml` with their source: so far WASP-39b 1366/3. That paper says the event affects
  about 3 integrations, and its Eureka! fit removes “the three integrations during the tilt event”; it gives no
  integration number. In this reduction the white light curve drops at integration 270, so integrations 270-272
  are removed (271 and 272 are within the noise; the first six reductions removed only 270). The step time is
  fixed at the first removed integration: with those integrations gone, any step time inside them gives the same
  model. The KELT-7b paper, a BOWIE-ALIGN Eureka! reduction, fits the step time and removes nothing. No
  guide-star tool is used.
  Two screens stop a visit on a step that is not listed, and neither fits anything
  [M, `code/reduction_pipeline/white_fit.py`]. The trace-width screen scores the WASP-39b event 12.1 on NRS1 but only
  3.3 on NRS2, and the largest score on the seven visits with no reported event is 6.2 (TOI-1130b NRS2); its
  limit is 8. So the width alone does not show that a visit has no event. The white-light residual screen
  scored the WASP-39b event 36.8 and 22.7 with the step left out of the model (measured with one integration
  removed). With the step fitted, the largest score left in the visit is 3.5 and
  3.9; its limit is 10. The screens only stop a visit. They do not see the first and last 30 integrations,
  a step under about 800 ppm, or a listed integration that is a few integrations off
  [M, `records/reduction_recipe_notes/reviews/driver_review.md`]. No paper uses an automatic rule; Eureka!'s
  white-light figures of every visit are looked at as well.
- **Outlier rejection in the extraction.** The maintainer asked that the threshold of the optimal extraction
  (`p7thresh`) be what the papers use. The published files do not agree: both WASP-15b reductions use 60, the
  TrES-4b reduction uses 5, and the white-light set uses 10 on 45 visits. The survey keeps 60: it is the value of
  the WASP-15b reduction that the BOWIE-ALIGN summary spectra come from, and of the official template. A test of
  5 against 60 on HAT-P-30b is owed, to show the spectrum does not depend on it (`todo.md`).
- **Chains.** Fits use emcee with 50 walkers, 3000 steps and 1000 burn-in for the white-light and channel fits:
  the HAT-P-30b paper's values. The kept chain is then 26-31 integrated autocorrelation
  times long for the white-light fits of the two visits of the driver check, and at least 36 for their
  channels [M]. The first six reductions used an earlier joint fit, which gave 16-33 for the white-light fits. emcee's advice for a trusted
  autocorrelation estimate is 50. The measured ratio is itself uncertain on a chain this short. At the paper's length a
  white-light median carries sampling noise of about 0.05 sigma [E]. The paper states the length for the
  white-light fit; using it for the channel fits is this survey's choice. The driver records the ratio for every
  fit and refuses one below 20. emcee's estimate saturates on a short chain: a chain only one autocorrelation
  time long still scores about 11 [M, `code/reduction_pipeline/tests/test_driver.py`]. A white-light fit under 20 stops its
  visit, and the case goes to the maintainer. The published BOWIE-ALIGN files use 50 walkers and 1000 steps (WASP-15b), 40 and
  2500 (the second WASP-15b reduction) and 450 and 20000 (TrES-4b), so the survey's length is inside the range in
  use.
- **PRISM.** PRISM is reduced in-house like the other NIRSpec modes. Kepler-12b, HATS-72b and WASP-6b have no
  other mode over 3.9-4.6 um. The maintainer asked that it follow what the published PRISM reductions do.
- **PRISM saturation.** Drop WASP-39b bins that overlap the partly saturated 0.63-2.06 um range reported by
  Carter, May et al. 2024. Do not recover a saturated ramp. For HATS-72b and WASP-6b, measure the range from
  the visit's own saturation flags and drop the affected columns.
- **Errors.** Fit an error multiplier for each spectroscopic light curve. The pipeline errors count only photon
  noise. Real light curves are about 1.3x noisier. The retrieval uses the resulting errors with no further inflation.
  Every published BOWIE-ALIGN fit file in hand has the same multiplier free [M, `bowie_align_settings.log`].
- **Crossings of starspots.** Mask the affected times in the HD 189733b F322W2 light curve, as in Fu et al. 2024
  and Zhang et al. 2025. The mask is a light-curve cleaning step, not a spot model. No starspot correction of
  any kind is applied. Mask the WASP-80b F444W crossing the same way. The WASP-80b paper (arXiv:2604.13168,
  Sec. 3.5) reports occulted spots just before egress in the F444W visit; it masks them in its broadband fit
  and fits a Gaussian spot in its spectroscopic fits. It gives no times, so set the window from the white-light
  residuals and state it. Masking in the spectroscopic fits is therefore the survey's choice, taken from that
  paper's broadband fit and from the HD 189733b papers. Bell et al. 2023 report no crossing in the F322W2 visit.
  A crossing is an occulted spot, so it does not trigger the drop rule in “Starspots,” and WASP-80b stays (the
  maintainer asked; this is the recommendation) [M, `records/retrieval_method_checks/spots/starspots/added_planets_literature.csv`].
- **Wavelength bins.** Use the published R100 edges from the HAT-P-30b files for G395H. Use constant R = 100
  for G395M, PRISM, and NIRCam. Use native bins where the resolution is below 100.
- **Limb darkening and coverage.** Fix limb darkening from 3D stellar models. Drop any bin that is less than half
  covered.
- **Single-bin outliers.** A single bin more than 5 sigma from the median of its six neighbours is listed, never
  dropped (no published reduction drops a bin this way). This is the field's practice, as the maintainer asked.
  It replaces the rule in the earlier referee response, which dropped and listed such a bin. That rule removed two bins, both
  from WASP-17b, which has left the sample.

#### Acceptance and assembly of spectra

The maintainer set the following rules.

- Compare the in-house spectrum to a published spectrum of the same observation after fitting one constant per
  group. Require a median absolute difference under 0.5 sigma, under 5 % of bins beyond 2 sigma, and an error
  ratio of 0.7-1.4. Compare HD 189733b with Zhang et al. 2025's uncorrected spectrum.
- A failed comparison stops work on that planet and raises an explicit error. Trace the cause with the maintainer.
  Use a test that reproduces the difference or shows which reduction is wrong. The maintainer then decides which
  spectrum the planet uses. Until then the planet keeps its INTERIM spec.
- If no published spectrum exists for the same observation, search the literature first. The maintainer left
  acceptance in this case to the recommendation below. Mark the result “no published comparison.”
- For that acceptance route, require a passing known-answer test of the same recipe and mode on another planet.
  Use the four BOWIE-ALIGN planets for G395H, WASP-39b for PRISM, and WASP-39b and HD 209458b for NIRCam.
- Also require recovery of a spectrum injected into that visit.
- Also list that visit's light-curve checks. Give the residual scatter, how it falls with binning, the error
  multiplier, and any dropped bins.
- Put each visit and detector in its own offset group. Integrate over a shift of +-600 ppm per group. Use the
  bluest group as the reference.
- Where two modes overlap, keep the one with smaller errors over the overlap. Cut the other at the handoff.
  Keeping both was rejected because mode-to-mode offsets can depend on wavelength.
- Use 1.02 um as the lower wavelength edge for every fit. An edge at 1.6 um would lose the 1.15 and 1.4 um
  water bands and the haze slope.
- Use R100 for in-house modes and keep the published resolution for published modes, as in Dubey et al. 2026.
  Rebinning published spectra to R100 was rejected. BOWIE-ALIGN reach R100 from raw data. Davey et al. 2025
  find that binning loses information in cloudy spectra. Use a common grid only for plots.
- Move a replaced published file to `superseded_published/` in its data folder. A spec never points to one of
  those files.
- Take host parameters from the Exoplanet Archive composite table. Take planet mass and a/R* from the single most
  precise Archive measurement. That a/R* sets Teq, irradiation, and stellar flux in the fit. Use a white-light
  a/R* only inside the reduction. The maintainer left this choice to the recommendation.

### Reduction results so far

The first six reductions used one orbit shared by the two detectors. The maintainer subsequently chose to fit
the detectors separately. Rerun all six before any is final (`todo.md`).

The driver now does this. It was checked on the kept Stage 4 products of two visits, at the shipped settings,
and reviewed independently [M, `records/reduction_recipe_notes/driver_check/result.json`,
`records/reduction_recipe_notes/reviews/driver_review.md`].

- HAT-P-12b (one detector): Eureka!'s white-light fit returns the earlier fit. Mid-transit time, a/R*,
  inclination and Rp/R* agree to 0.04 sigma or better. No bin of the spectrum moves by more than
  0.08 sigma. It passes the bar as before
  (0.45 sigma, error ratio
  0.85).
- WASP-39b (two detectors, one tilt event): fitted alone, the detectors give mid-transit times 8 s
  apart, 3.0 sigma from each other. The tilt step is -2954 ppm on NRS1 and
  -2610 ppm on NRS2. Against the earlier shared-orbit reduction the spectrum moves by a
  median of 0.36 sigma on NRS1 and 0.08
  sigma on NRS2, with 0.19 and 0.20 sigma of
  scatter from bin to bin and at most 0.72
  sigma in one bin. With one integration removed, not three, the scatter was 0.10 and 0.11 sigma
  [M, the same file at commit `fa7ffcc`]: the two further integrations add about 0.15 sigma in quadrature [I]. Both detectors pass the bar
  (0.27 and 0.16
  sigma; error ratios 0.98 and
  1.01).

| Planet | Mode where specified | Initial comparison [M, `data/inhouse_reductions/<Planet>/compare.json`] |
| --- | --- | --- |
| HAT-P-26b | G395H | Passed. |
| WASP-39b | G395H | Passed. |
| HAT-P-12b | G395M | Passed. |
| WASP-166b | G395M | Passed. |
| TOI-1130b | G395H | Failed against the first reference; the cause was found. The maintainer chose the in-house spectrum. |
| WASP-96b | G395H | Failed against the first reference; the cause was found. The maintainer chose the in-house spectrum. |

**TOI-1130b** [M, `records/reduction_checks/TOI-1130b_checks/`]. The maintainer chose to compare with the published errors
multiplied by the paper's own inflation. The tabulated errors of Barat et al. 2026 (arXiv:2605.02036) carry no
inflation. Without our fitted multiplier, our errors are 1.02 times theirs on both detectors. Their retrieval
has reduced chi-square 1.9 with the tabulated errors and 1.01 with fitted inflation. The corresponding multiplier
is near sqrt(1.9) = 1.38. Our fitted multipliers are 1.38 on NRS1 and 1.45 on NRS2. With their errors multiplied
by 1.38, the differences are 0.46 and 0.44 sigma, and the error ratios are 1.01 and 1.08, in NRS1/NRS2 order.

Tests ruled out their common-mode method as the cause (error ratios 1.04 and 1.01) and fitting at native
resolution before binning (1.04 and 1.02). Their 4 sigma jump threshold and 8-pixel aperture remain untested.

**WASP-96b** [M, `records/reduction_checks/WASP-96b_checks/`]. The maintainer chose to compare with the paper's own Eureka!
reduction. The paper (arXiv:2604.05049) used exoTEDRF and Eureka!. The first reference was the exoTEDRF table
(Zenodo 17065171). The paper's Eureka! spectrum is public only as a vector figure. The survey read the spectrum
from that figure. The same readback reproduces the exoTEDRF table to 0.0 ppm.

Against the paper's Eureka! spectrum, the differences are 0.08 and 0.39 sigma and the error ratios are 1.03
and 1.01, in NRS1/NRS2 order. The NRS2 comparison is approximate because the two sets of bins are a quarter
of a bin apart. The paper's own two reductions also fail the bar against each other. Their error ratios are
1.45 and 1.60, and the difference on NRS2 is 0.55 sigma.

Open: our NRS1 and NRS2 depths are 48 and 124 ppm above the exoTEDRF table, respectively. The orbits account for
-27 ppm. Limb darkening accounts for +14 ppm. The rest is unexplained. The free offset per group absorbs it.

**HAT-P-30b** [M, `records/reduction_checks/HAT-P-30b_checks/`]. The fitted error multipliers are 1.29 on NRS1 and 1.33 on
NRS2. The bins agree with the published bins to 0.25 and 0.32 sigma, respectively. An injection was recovered
without bias. A common +12 ppm shift comes from the white-light orbit, at 1 sigma of its errors. The free
planet radius absorbs it. Two bins shifted under a newer pipeline. Each detector had one hot pixel responsible
for a shift. The current reference files flag them (CRDS pmap 1535).

### Open reduction work

- Rerun the six initial reductions with separate detector fits, HAT-P-30b first. The WASP-15b and TrES-4b
  control files are in hand and leave the survey's Stage 1 and Stage 3 values inside the published range, so
  the rerun is Stages 4-5 on the kept Stage 3 products. HAT-P-30b's own control files (Zenodo 18682265) are
  asked for; if they change a Stage 1-3 value, the visits are reduced again from the raw data.
- The published WASP-15b Stage 1 images and light curves (Zenodo 14779026) allow a stage-by-stage comparison
  when WASP-15b is reduced.
- The visit-fitting choices of the HD 189733b, HD 209458b and WASP-80b papers are not checked.
- The WASP-96b depth difference above.
- The driver handles G395H and G395M. PRISM and NIRCam recipes are not written yet.
- Published reductions exist for Kepler-12b, WASP-80b, HD 189733b, HD 209458b, and WASP-39b. The search found
  none for the HATS-72b and WASP-6b PRISM visits
  [I, `records/reduction_recipe_notes/reviews/field_audit_prism_nircam.md`], nor for the G395H visits of WASP-69b,
  WASP-131b and WASP-63b; HAT-P-1b's is a figure only [I, the literature check].

## Atmospheric model and retrieval

Use the same model rules for every planet. The prior table gives the range or fixed setting and its basis.

| Parameter | Prior or setting | Basis |
| --- | --- | --- |
| Metallicity | 0.1-300x solar, log-uniform about 10x | The maintainer allowed room for Neptune-mass planets. |
| C/O, carbon to oxygen | 0.025-0.70, uniform in C/O | The maintainer used the prior shape from Ahrer et al. 2026. |
| S/O, sulfur to oxygen | x0.01-100 solar, log-uniform | Science target |
| Kzz, vertical mixing, constant | 1e7-1e12 cm^2/s, log-uniform | The maintainer |
| Guillot Tirr, irradiation temperature | 0.4-1.4 x sqrt(2) Teq | 1D limb fits run cooler than Teq. No reweighting. |
| Guillot log10 kappa_IR | -4 to 1, with kappa_IR in cm^2/g | The maintainer used the -4 floor of Line et al. 2013. |
| Guillot log10 gamma | -3 to log10 2 | Allows mild temperature inversions. |
| Guillot Tint, internal temperature | 200-700 K | Floor of Welbanks et al. 2024's grid, top from Thorngren et al. 2019. |
| Radius at 1 mbar | +-20 % | Ahrer et al. 2026 |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0-6 | Every planet |
| Mie cloud | log10 mass fraction -11 to 0, log10 radius -3 to 1 in um, width 0.5 | Fits with MIRI |
| Offsets | +-600 ppm per group, integrated out | Measured JWST offsets reach 282-482 ppm. |
| Mass | Fixed | The maintainer |

Ahrer et al. 2026 support the uniform C/O prior shape. The survey uses its own edges.

### Chemistry, radiative transfer, and temperature

- Use VULCAN 3 and the 2025 SNCHO chemical network from 100 bar to 1e-8 bar. The relative tolerance is
  rtol 0.2. The step limit is 10000 (`count_max`).
- Compute radiative transfer, or RT, over 100 layers from 10 bar to 1e-8 bar. Use correlated-k opacity on
  ExoMolOP tables and a CS2 table built from HITRAN.
- Use the Guillot temperature-pressure profile because Kzz is read where the chemistry freezes out. Profiles
  outside the opacity tables are rejected, never clipped. Report the fraction of prior draws that survive. It is 47-73 % [M].
- Use a chemistry bottom of 100 bar with Tint at least 200 K. A 10 bar bottom moved the WASP-39b spectrum
  by up to 583 ppm. At Tint of 300 K and above, a 1000-bar bottom changes it by at most 10 ppm. At 100 K,
  it changes the spectrum by up to 388 ppm [M].
- The maintainer accepted some error in the cold corner at Tint 200 K, the lowest kappa, and strong mixing.
  The reason was that the upper atmosphere matters more.
- The network contains the H2CS (CH2S) mechanism that makes CS2 [M, network file header and rows]. This answers
  the earlier question about sulfur chemistry on cool methane-bearing planets.
- Reject and count an unphysical start at high C/O, so it is never silently wrong. The corrected start makes these failures 1.7-5 % [M].
- Use one 83 deg column at the terminator, the boundary between day and night, with f_diurnal 1.0 for every planet.
- H-, the negative hydrogen ion, was removed. Below about 1800 K it is far too rare to matter [E, Saha].

### Stellar UV and clouds

The maintainer chose the host's own MUSCLES UV spectrum when available. Otherwise use the MUSCLES star nearest
in Teff. Scale to sigma Teff^4 with a blackbody tail. The published composites were rejected because they also use
proxies. These include Tsai et al. 2023 for WASP-39 and Moses et al. 2011 for HD 189733. The latter uses eps Eri's
UV with solar/10 above.

The maintainer chose a power-law cloud for every planet. For a fit that includes MIRI, add one Mie condensate
using `powerlaw_mie`. Use the material reported in the MIRI paper, or MgSiO3 if the paper gives none.

| Planet | Condensate |
| --- | --- |
| WASP-39b | MgSiO3 |
| HAT-P-12b | MgSiO3 |
| HD 209458b | Mg2SiO4 |

Cloud freedom moves S/O. On WASP-39b, the cloud law alone (a deck against the power law) moved S/O from x0.17
to x2.70 [M, vulcan-retrieval notes “Runs”]. The adopted cloud practice follows Dubey et al. 2026.

### Sampler and warm starts

- Use nautilus with 1000 live points. Its default is 2000. In 40 known-answer runs, a separate peak narrower
  than about 1 % of a prior's width was missed at 1000, 2000, and 3000 live points [M]. More live points gave
  no gain in that test. State the limit in the paper. The maintainer chose no repeat seeds.
- Warm starts continue from the nearest certified column. The likelihood can therefore depend on the order
  of the solves. Two certified steady states, separated by 39-69 ppm, appeared in 4 of 41 WASP-39b exploration
  draws [M].
- At the end of each run, solve about 200 weighted posterior rows cold, meaning without warm starts. Warn
  above a shift of 0.1 sigma. This is the only per-planet evidence against bias from the starting state.
- The cold re-check cost 2.2 % of the HD 189733b wall time, or 1187 s of 14.4 h [M]. Of 200 rows, 197 certified
  cold. The worst shift was 0.009 sigma [M].
- The check warns loudly and does not abort, because the check itself scatters by about 0.07 sigma (WASP-107b
  rechecks). There is no campaign-wide launch gate (Codex's review; the maintainer had asked whether the check
  could go).

### Starspots

The maintainer chose no fitted starspot term and no cloud fraction. Free offsets absorb the grey, or
wavelength-independent, part of the signal from unocculted spots. No JWST population study fits one (Dubey et al.
2026; Ahrer et al. 2026) [M, the papers].

Drop a planet if its own JWST analysis prefers unocculted spots at about 3 sigma or more on the data we fit.
This excludes WASP-107b and WASP-52b. The record gives WASP-52b ln B = 5.7 and 3.8 sigma on G395H. HAT-P-18b
is also out under this rule, with 5.8 sigma on NIRISS. Here B is the Bayes factor.

WASP-107b's 5.2 sigma was first entered as unverified. The recheck confirmed it, with delta ln Z 11.62 for
NIRISS alone (arXiv:2505.20588).

The recheck of the earlier 14 read each paper's full-text passage on stellar contamination or ran two full-text
term searches that found none. It found no preference of 3 sigma or more for unocculted spots on the data fitted
for those 14. None was dropped at that step [M, `records/retrieval_method_checks/spots/starspots/results.csv`].

| Tested and passed | Result |
| --- | --- |
| HAT-P-26b | ln B 0.28 |
| HAT-P-30b | Bayes factor 1.65 |
| WASP-94Ab | TESS bound of 6 ppm or less |
| Kepler-12b | ln B -1.6 on the two-visit mean |
| Kepler-12b | Visit-varying spots have ln B 2.2-3.3, about 2.6-3.1 sigma. Varying clouds give 5.7-6.5. |
| WASP-96b | No test statistic given. The paper says 5 % spots at 3900 K “cannot be ruled out.” |

The papers did not test unocculted spots for WASP-39b, TOI-1130b, NGTS-2b, WASP-15b, WASP-127b, HD 209458b,
or HAT-P-12b. The HAT-P-12b paper prefers a spot crossed by the planet in the NIRISS light curve at delta ln Z
8.85. The WASP-166b paper discusses spots without testing them. The maintainer kept HAT-P-12b and TOI-1130b
without further analysis.

Estimate the residual from spots after one free constant per group [E, `records/retrieval_method_checks/spots/starspots/tls_residual.py`].
Use PHOENIX spectra for spots only and the mean spot coverage for the spectral type from Rackham et al. 2019.
Repeat at twice the coverage. The results bound the residual from above because the free cloud slope can absorb
a smooth signal.

- At mean coverage, chi-square is at most 7.4 over 180 bins for WASP-39b and no higher for other planets except
  HD 189733b.
- At mean coverage, the SO2 band shifts by under half its band error everywhere. The largest quoted shift is
  -17 ppm against 57 ppm for HAT-P-12b.
- At twice the coverage, chi-square reaches 30 for WASP-39b and 16 for HAT-P-12b. Nearly all of it is a slope
  on NIRISS.
- At mean coverage, HD 189733b gives chi-square 42 over 139 bins. The H2S band shifts by -20 ppm against
  a 6 ppm band error because of a slope across F322W2.
- Fu et al. 2024 applied a fixed spot correction to HD 189733b with dimming of 1 % and 2.7 % and spots at
  4250 K, rather than fitting one, which the rule's wording does not cover. The maintainer kept HD 189733b with the crossing
  masked and the -20 ppm H2S shift stated. Flag its S/O as the most exposed to spots in the sample.
- The referee response gives chi-square 28 over 139 bins [E] for the residual after offsets on HD 189733b. The
  result file gives 42.0 at the mean coverage and 31.7 for the Fu et al. 2024 correction case
  [M, `records/retrieval_method_checks/spots/starspots/tls_residual.csv`]. The value 28 is in neither row, so it is from an earlier
  calculation; use the file's values.

Methods wording (proposed): “We fit no stellar-contamination term; a planet is excluded when its own JWST analysis
prefers unocculted spots or faculae at 3 sigma or more on the data we fit (WASP-107b, WASP-52b). For the remaining
hosts, a spot signal at the Rackham et al. (2019) coverage for the spectral type, computed with PHOENIX spectra and
one free constant per instrument group, shifts the 4.0-4.1 um SO2 band by under half its band-mean error.”

The same paper check was run on the seven added planets, and none is dropped
[M, `records/retrieval_method_checks/spots/starspots/added_planets_literature.csv`].

| Added planet | Result of the paper check |
| --- | --- |
| WASP-80b | Tested on the fitted NIRCam visits (arXiv:2604.13168): spots had “virtually no impact”, spot fraction 0.01 +0.01/-0.01. No statistic given. Kept. |
| WASP-69b | No paper on the fitted G395H visit. On NIRISS SOSS, which the survey does not fit from raw data, Wang et al. 2026 favour no contamination by delta BIC 10.3 and 8.2 for the two limbs. Kept. |
| HAT-P-1b | Ashtari et al. 2026 fit no stellar term. Untested. |
| WASP-131b, WASP-63b, HATS-72b | No JWST paper. Untested. |
| WASP-6b | No paper on the spectrum. The host is active (log R'HK = -4.741, arXiv:2609.00263). Untested; flagged. |

The spot residual estimate (`tls_residual.py`) is still owed for these seven; it needs their spectra
(`todo.md`).

## Checks

### Interim retrieval of HD 189733b

The completed interim retrieval gives S/H of 35.2 [23.4, 55.4] x solar [M, vulcan-retrieval notes “Runs”].
S/O tracks Tirr with correlation 0.80. S/O is 5.4x in the coolest Tirr quarter and 13x in the hottest quarter.
The sulfur signal is primarily H2S. Leaving H2S out gives a difference of 175 ppm, or 5.7 sigma, at 3.78 um.
The SO2 contribution is 52 ppm, or 2.0 sigma.

### Host UV sensitivity

The HD 189733b test re-solved 200 weighted posterior rows cold with the Moses et al. 2011 UV file. Of those,
197 certified. Reweighting gave n_eff 112. The changes were -0.01 sigma in `s_o`, -0.06 in lnZ, +0.12 in lnKzz,
+0.03 in Tirr, and -0.07 in the cloud parameters. The binned depth changed by at most 0.36 sigma
[M, `records/retrieval_method_checks/model/uv_sensitivity/`]. The adopted UV rule stands. These changes are the stated sensitivity bound.

### S/O contrast

The test used one atmospheric state per planet and three cold solves with S/O of 0.1x, 1x, and 10x
[M, `records/retrieval_method_checks/model/so_recovery/`]. The chi-square difference depends strongly on the state. For WASP-39b,
the 0.1x versus 1x comparison gave 16.4 at one state and 2.6 at another. HAT-P-26b, Kepler-12b, and
WASP-127b did not certify at the prior midpoint. The maintainer dropped this test as a condition for running
individual planets. S/O is classified after the runs.

### Numerical and opacity checks

- Every likelihood entry is VULCAN-certified at the stated rtol and step cap. Every run ends with the cold re-check.
- The CS2 table is on daw and the NAS. Its md5 checksums match [M].
- The leave-one-out absorber screen, the RT test to 12 um, and the injection tests are open (`todo.md`).
- The current injection plan uses three truths on WASP-39b. It replaces the earlier plan to test WASP-39b and
  one G395H-only planet.
- Existing RT resolution ladders pass their criterion.

The check files hold the script, log, and result for each check cited by the paper. Each has a line under “Checks” here.

| Directory under `records/retrieval_method_checks/` | Contents |
| --- | --- |
| `grid/` | Model top and bottom, and C/O bound |
| `starts/` | Dependence on the starting state |
| `spots/` | Stellar contamination checks |
| `opacity/` | Absorber screen, H-, and Mie |
| `sampler/` | Resolution ladders, error pass, priors review, and the HD 189733b run |
| `model/` | Host UV, S/O contrast, and the GPU end-to-end check |

## Reporting

- For each planet, report metallicity, C/O, S/O, Kzz, and S/H alongside S/O. Give the S/O-Tirr correlation,
  the cold re-check numbers, and chi-square by instrument.
- Treat chi-square as descriptive. Count offsets as fitted freedom.
- For each MIRI fit, show posterior `s_o` against `log10X_mie`, the log of the Mie cloud mass fraction.
- Classify S/O as measured, a limit, or unconstrained from how much its posterior narrows relative to its
  prior. Call the narrowing variance contraction and read it alongside the posterior weight near each prior
  edge. The maintainer chose to define the classification in the paper instead of setting thresholds ahead of
  the runs.
- Estimate population trends by reweighting each posterior over its sampling prior.
- The reported abundances describe the gas in the photosphere. Oxygen locked in deeper clouds is outside those
  abundances. Population claims apply to the selected sample.
- The maintainer dropped the spin-orbit comparison because the UV proxy confounds it among the hot hosts.

## Limitations to state in the paper

- The model uses one 1D limb column at 83 deg. On WASP-39b, dayside geometry moves the SO2 band by -122 ppm
  (3.8 sigma). Two limbs at +-150 K move it by -98 ppm (3.7 sigma) [M, fixed-parameter checks].
- Teff-matched UV proxies ignore stellar activity. The HD 189733 proxy, HAT-P-26, has 0.15-0.26x the published
  flux below 200 nm. The WASP-39 proxy, TOI-193, has 2.4x the published flux at 10-121 nm and about 0.65x
  at Lyman alpha and 122-200 nm [M].
- HSO has no line list anywhere. It reached 2.4e-4 in a withdrawn WASP-39b fit.
- The CS2 table uses 296 K HITRAN lines and air broadening. It is a lower bound at 800-2000 K. The report's
  1e-4 check for unmodelled volume mixing ratio is too loose for CS2. A mixing ratio of 1e-5 adds about
  420 ppm at 4.5-4.7 um [M, vulcan-forward].
- The model uses room-temperature UV cross sections and solar elemental ratios in place of host ratios.
- The likelihood is diagonal. This includes the treatment of Kepler-12b errors.
- Planet mass is fixed. Increasing it by +1 sigma moved CO2 by 3.9 sigma on WASP-39b.
- S/O may be only a limit for the five planets above 1500 K: HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab, and WASP-63b.
- At typical spot coverage, leakage into the HD 189733b H2S band reaches -20 ppm [E].
- Name the planets whose papers never tested for unocculted spots: WASP-39b, TOI-1130b, NGTS-2b, WASP-15b,
  WASP-127b, HD 209458b, and HAT-P-12b. The calculated residuals in “Starspots” bound the effect.
- The sampler can miss a distinct posterior peak narrower than about 1 % of a prior's width.

## Earlier decisions, drafts, and reviews

The decisions log, referee review, methodology and summary versions, handoff, planet table, and Codex and Gemini
reviews with their briefs are in git history. The archive is commit 3d73562, folder `methods/drafts/`.
Use `git show 3d73562:methods/drafts/<file>` to read a file.

### Decisions log (record dated 10 Dec)

The log planned 18 planets, a fitted spot term, metallicity to 1000x, Tint of 100-550 K, a chemistry grid
from 10 bar to 1e-9 bar, and Mie on five MIRI planets. This file replaces the log. Its surviving rules
cover the reductions, R100, overlaps, blue edge, system numbers, offsets, UV, and occulted crossings.

- The sample went from 18 to 16 to 14 and is now 20. At the earlier stage HAT-P-1b and WASP-80b were not built.
  WASP-107b and WASP-52b left under the spot rule. TrES-4b left over its mass. WASP-17b left when H- was removed.
- The maintainer replaced the fitted unocculted-spot term on every planet with the spot rule and no fitted spot term.
- The metallicity ceiling moved from 1000x to 300x. Tint moved from 100-550 K to 200-700 K. The chemistry bottom
  moved from 10 bar to 100 bar.
- Three of the five MIRI planets remain. WASP-107b and WASP-17b left the sample.
- Population reweighting was kept. The injection plan changed as described under “Checks.”

| Question in the log | Disposition |
| --- | --- |
| Q1. Mie material | Use the material from the MIRI paper, or MgSiO3 if none is reported. |
| Q2. CH2S chemistry | The 2025 network includes it. WASP-80b's CS2 now has an opacity table. WASP-80b is in the sample. |
| Q3. Spot fraction across visits | Closed when the spot term was removed. |
| Q4. Published NIRISS and MIRI geometry | Keep the authors' reductions. Each visit and detector has its own offset. |
| Q5. H- | Removed. |
| Q6. C/O range | Uniform over 0.025-0.70. Count failed starts. |
| Q7. Guillot priors | Use the priors in “Atmospheric model and retrieval.” |
| Q8. Offset reference | Use the bluest group. |
| Q9. GJ 3470b | Excluded for 0.044 MJ and an M-dwarf host below 4000 K. |

### Referee review (record dated 10 Dec)

The review made 17 points on the methodology.

1. **C/O-edge starts.** The review warned that failures bias C/O and Kzz. The corrected start reduced
   failures on 100 bar columns to 1.7-5 % [M]. A note dated 10 Dec proposed a fallback restart from
   equilibrium. The trial rescued 2 of 11 cases and made the likelihood depend on the route. It was dropped.
2. **HD 189733b spot correction.** The in-house reduction masks the crossing and uses no correction. The
   comparison is against Zhang et al. 2025's uncorrected spectrum. The recorded residual of chi-square 28
   over 139 bins [E] is retained beside the other estimate in “Starspots.”
3. **Activity-blind UV proxies.** Keep the nearest-Teff rule and state the limitation. The HD 189733b cold
   re-solve of 200 rows moved `s_o` by -0.01 sigma.
4. **WASP-17b.** The review proposed dropping it for sampling. Its exclusion followed the removal of H-.
5. **1000 live points provisional.** The 40-run known-answer test found no gain for narrower peaks with more live points.
   State that limit. The maintainer chose no repeat seeds.
6. **Selection on coverage and activity.** Limit claims to this sample. Name the planets whose papers never
   tested for spots.
7. **Numerical accuracy.** Certify every likelihood entry at the VULCAN tolerance and cap. Re-solve about 200
   posterior rows cold at the end of each run.
8. **Profiles outside opacity tables.** Reject them, never clip. Report the surviving prior fraction, 47-73 % [M].
9. **10 bar boundary.** Move the chemistry bottom to 100 bar. Accept the cold corner.
10. **Two-limb injection.** The test was not adopted. State the one-limb limitation and the -98 ppm SO2 shift
    for two limbs at +-150 K.
11. **CS2 completeness and broadening.** State the limitations of 296 K lines, their use as a lower bound at
    800-2000 K, and air broadening.
12. **Condensate oxygen.** Report abundances for the photospheric gas.
13. **Single-bin clipping.** The response kept a rule that drops and lists such a bin. The recipe now lists the
    bin and never drops it (“Control files and light curves”).
14. **Variance contraction.** Use that name and read it with the weight near each prior edge.
15. **Chi-square calibration.** Report it as descriptive and count offsets as fitted freedom.
16. **Citations.** Ahrer et al. 2026 support the uniform C/O shape. The survey sets its own edges. The WASP-69b
    NIRCam visits are eclipses. The HITRAN version in Triantafillides et al. 2026 remains unverified.
17. **Counts and coordinates.** The response records the counts at each stage of the search.

### Other reviews

| Review record | Disposition |
| --- | --- |
| Gemini review of four decisions, 10 Dec | Rejected keeping WASP-107b on a single-bin residual. It is out by the spot rule. |
| Same Gemini review, H- | Agreed with a temperature gate. H- was later removed from the model. |
| Same Gemini review, C/O | Agreed with a uniform prior from 0.025. Its caveat on the sub-unity upper edge is the stated 0.70 edge. |
| Same Gemini review, Guillot infrared opacity | Agreed with the range. Report profile rejection via the surviving fraction. |
| Codex methodology review and sample ranking, 13 Dec | Adopted as recorded in “Sample” and “Checks.” |
| Codex answers on the decisions log, 10 Dec | Informed the decisions on the nine open questions. |
| Codex cold re-check review, 13 Dec | Keep it on every planet. Warn and report without a campaign-wide launch gate. |
| Codex reduction driver review, 10 Dec | Returned no answer. |

### Settled settings (decided, not reopened) and proposals not adopted

The settled settings are fixed mass, no retrieval error inflation, no spot term or cloud fraction, the Guillot
profile, and the 2025 SNCHO network. They also include 100 RT layers from 10 bar to 1e-8 bar, `count_max` 10000,
rtol 0.2, warm starts, diagonal errors for Kepler-12b, offsets of +-600 ppm, the wide Tirr prior, the adopted
host UV and cloud rules, and one 83 deg column.

The survey did not adopt a per-planet S/O contrast requirement before the runs, reweighting to a narrower Tirr
prior, or a spin-orbit comparison. The papers' composite UV spectra and Mie in place of the power law were
also rejected.

The maintainer chose to omit new RT ladders for each planet, repeat seeds, a second HD 189733b fit on the
Zhang et al. 2025 spectrum, Mie on/off runs, wider absorber-screen states, and a cold-corner test. The existing
RT ladders pass their criterion.

## Files and run records

The only top-level Markdown files are `methods.md` for this record, `oracle.md` for the goal and the criteria
for success and failure, `todo.md` for open work, and `CLAUDE.md` for working instructions. `todo.md` is outside git.
Add new methods text to this file by topic.

Three top folders: `code/` is what runs, `data/` is spectra and reduction products, `records/` is how each choice
was made. Logs and saved results written before this layout name the old paths and are left as written.

| Location | Contents or use |
| --- | --- |
| `records/planet_selection/` | Candidate search, cuts, and JWST data inventory |
| `records/planet_parameters/` | Host and planet parameters, UV sources, and `obliquity/` |
| `records/planet_papers/` | Notes and saved papers by planet |
| `code/retrieval_spec_builder/` | Spec builder, which writes into vulcan-retrieval |
| `code/reduction_pipeline/` | The reduction code: the Eureka! driver, its tests and `RECIPE_USED.md` |
| `data/inhouse_reductions/` | Per-planet outputs, the visit manifest and the run's queue |
| `data/reduction_reference_files/` | Limb-darkening grids and other reference inputs. Outside git. |
| `records/reduction_recipe_notes/` | Sources behind the recipe: paper notes, reviews, public control files, the driver check |
| `records/reduction_checks/` | Checks of single reductions |
| `data/inhouse_reductions/<Planet>/spectrum/` | In-house spectra |
| `data/published_spectra/` | Published spectra as downloaded. `raw/` is outside git. |
| `records/retrieval_method_checks/` | Check scripts, logs, and results by topic |
| `data/retrieval_results/<planet>/` | Certificate, posterior, and figures for a finished run (made when the first run is copied) |

Reductions run on daw. The NAS is for production runs and jobs that need a GH200. Copy a finished run's certificate,
posterior, and figures after recording its numbers in the vulcan-retrieval notes under “Runs.”

Keep run inputs in vulcan-retrieval under `runs/survey/` and `data/survey/`. These inputs include specs, spectra,
chemistry configurations, and UV files. The code and the NAS read them there. Never point a spec at this folder. The old vulcan-retrieval scratch paths link back here until its notes are repointed (`todo.md`).

The git repository is private. Commit to `main` and stage explicit paths. Keep large products out using
`.gitignore`. No file over 50 MB is committed.

