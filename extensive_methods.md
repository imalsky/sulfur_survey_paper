# Extensive methods: the detail behind methods.md

- This is the long form of `methods.md`: the measured numbers, the sources and the notes on single visits behind
  each rule.
- `methods.md` gives the main choices in plain words, and this file holds every rule in full. Where the two differ, `methods.md` wins.
- A new measurement or note goes here, under the heading of its rule, or in the records file that heading names.

- Numbers are tagged [M] measured, [E] estimated or [I] inferred.
- A visit is written program/observation.

## Sample

- The sample is 18 transiting planets: 15 that pass every cut below (measured masses from 0.05 to 2 MJ,
  equilibrium temperatures from 700 to 2000 K, stars hotter than 4000 K), WASP-107b and GJ 3470b, added by
  the sulfur rule ("Added by the sulfur rule"), and TrES-4b, whose published masses disagree ("Extension of the
  sample, fixed before its fits"). Each cut the sulfur-rule pair breaks, and
  TrES-4b's mass, is stated as a limitation.
- It is centred on public JWST NIRSpec and NIRCam transit spectra that cover 3.9-4.6 um, where SO2 and CO2 absorb.
- NIRISS SOSS and MIRI LRS visits with a published spectrum are included too, reduced in house.

### Cuts

- The mass is a measurement between 0.05 and 2 MJ.
  - An upper limit does not count.
  - There is no cut on mass precision, because a 15 % cut would remove NGTS-2b.
  - The 0.05 MJ floor has no recorded derivation. It sits below HAT-P-26b (0.059 MJ, 18.6 Earth masses) and
    TOI-1130b (0.062 MJ, 19.8 Earth masses), just below Neptune (0.054 MJ), and above GJ 3470b (0.044 MJ).
- The equilibrium temperature is between 700 and 2000 K.
  - The 700 K floor stays (decided by the maintainer, after an outside review asked whether the sample
    brackets the SO2 shoreline). Crossfield et al. 2025 put the steep temperature edge of SO2 near 600 K, so
    all 13 planets (824-1650 K), and every planet that could pass the cut, are on its warm side. The limit is
    stated in the paper. Among the candidates with a public 4 um transit, the ones cooler than the sample are
    HAT-P-11b (805 K, in the sample), HATS-72b (740 K, no paper yet) and WASP-107b (734 K, in by the sulfur rule) [M,
    `records/planet_selection/candidates.csv`]. Which planets a lower floor would add was not searched: that
    table starts at 700 K.
  - It is Teq = Teff / sqrt(2 a/R*), which assumes zero albedo and full redistribution.
  - a/R* is the Archive composite value, or a / R* when that is missing.
  - This is the Teq of the cut and of the `methods.md` table. The fit's Tirr prior and starting profile use Teq from
    the most precise a/R* instead ("Building the fit input"); the two differ by up to 78 K (HAT-P-30b 1635
    against 1713 K, HAT-P-26b 993 against 1015 K, WASP-80b 824 against 813 K).
- The host is hotter than 4000 K, because M dwarfs have a different UV field and stronger spots.
- The planet has a public JWST NIRSpec or NIRCam transit over 3.9-4.6 um.
  - Only transits of the named planet count. Eclipses and transits of other planets in the system do not.
  - The 4 um transit has a paper by its own team. Data that nobody has published are not used
    ("Unpublished data, not used").
- The planet's own paper does not find strong starspot contamination ("Starspots").
- The planet needs no H- opacity, which the model does not have. WASP-17b is left out because its paper detects H-, and the 2000 K
  ceiling removes the planets where thermal dissociation matters.
- The planet's own JWST paper does not measure a strong difference between its two limbs, because the model is
  one column.
  - Two planets of the earlier 15-planet selection (before the limb cut and the sulfur rule) are out by this
    rule. WASP-94Ab: Mukherjee et al. 2026 measure a
    morning-evening temperature difference of 449 +- 83 K, with two limbs preferred at 6 sigma
    [I, `arXiv:2505.10910`]. Kepler-12b: Holmberg et al. 2026 report a 650 (+130/-140) K contrast
    between the limbs [I, `arXiv:2611.41912`, abstract].
  - The limit is 300 K, on the central value of the temperature difference measured in a JWST paper on the
    planet's own data. Any limit from 200 to 400 K removes the same two planets. At 300 K, WASP-39b (177
    +65/-57 K, Espinoza et al. 2024) is 1.9 sigma below and WASP-94Ab 1.8 sigma above [I]; Kepler-12b's 95 %
    lower limit is 408 K [M, `arXiv:2611.41912`].
  - The screen of the 15 planets' papers: `records/planet_selection/limb_asymmetry/limb.csv`, read by hand,
    each row with its file and line. Four planets have a measured temperature difference: HD 209458b about
    40-45 K (Maguire et al. 2026), WASP-39b, WASP-94Ab, Kepler-12b. Five more have another limb test:
    WASP-166b, WASP-80b, TOI-1130b and HAT-P-1b null or inconclusive; WASP-96b a symmetric light curve
    preferred, with a water-band index at 2.6 sigma and a tentative timing offset (Radica et al. 2026; Wang et
    al. 2026). Six have none: HAT-P-26b,
    HD 189733b, HAT-P-12b, WASP-15b, HAT-P-30b, NGTS-2b. A planet with no measurement passes.
  - The rule is on size and not on detection significance, because a rule on significance removes the planets
    with the best data: at about 3 sigma it would also remove WASP-39b, whose every limb statistic passes
    3 sigma.
  - What the rule does not show (to state in the paper):
    - The four temperature differences are not like for like (1 mbar against isothermal, free against
      equilibrium chemistry), and such a number depends on the reduction: WASP-107b gives 68 to 180 K
      (Murphy et al. 2024).
    - The published one-column biases do not follow the temperature difference. Kepler-12b (650 K): its
      limb-averaged and limb-resolved abundances agree. HD 209458b (about 40 K): C/O is 0.12 from one column
      and 0.39 from two limbs [M, `maguire26_hd209limbs.txt`]. WASP-94Ab: metallicity 170 against 13 x
      solar (Fairnington et al. 2026). WASP-39b's water-band asymmetry (2.20 +- 0.31 scale heights) is close
      to WASP-94Ab's (2.83 +- 0.34) (Fu et al. 2025).
    - Other published rules remove other planets. Fu et al. 2025's water-band index above 5 sigma removes
      WASP-39b and WASP-94Ab and cannot test Kepler-12b (no SOSS). Their predicted "asymmetry horizon" puts
      WASP-39b, WASP-15b, HAT-P-30b and NGTS-2b on the asymmetric side with the two removed planets [I, from
      the sample table's mass, radius and Teq]; the last three are untested.
  - The cut was added on an outside reviewer's advice, after the sample was fixed and  before any final fit.

### Ranking

- The planets that pass were ranked by four things: the sulfur information expected (one scale height against
  the bin error near 4 um), mass precision, wavelength coverage, and how they cover the population.
- The ranked sample was fixed before any sulfur result was seen. Detections played no part in the ranking.
- A planet whose S/O turns out to be an upper limit or unconstrained stays in.
- The 13 were fixed before any of our fits. The two planets with limb asymmetry were removed later, by a rule that uses no sulfur
  result. The sulfur rule was added after interim fits of WASP-39b and HD 189733b on published spectra, and before any final fit; it
  picks planets by published detections only, never by our results. Its condition on the binning was added after the first fits of ten planets
  had been seen, and after reading the paper on V1298 Tau b, the one planet it leaves out. The paper must say so.

### The two masses

- The search cut uses the Archive composite mass.
- The fit's mass prior is centred on the most precise published value
  (`records/planet_parameters/mass_most_precise.csv`):
  0.746 MJ for HAT-P-30b and 0.059 for HAT-P-26b. It differs from the composite value for seven of the 13 planets.
- The 13 planets, each with a row in that file, pass the cut on both values (0.059-1.15 against 0.062-1.13 MJ) [M].
- WASP-69b, WASP-131b, WASP-63b, HATS-72b and WASP-6b have no row yet.
- GJ 3470b's prior is Fukui et al. 2013, 0.0444 +- 0.0041 MJ, the most precise Archive row, by the rule [M].

### Search

- The `in_survey` column of `records/planet_selection/candidates.csv` is the sample when the search ran: it
  still marks WASP-127b, WASP-94Ab, Kepler-12b, TrES-4b, WASP-17b and WASP-107b, none of which passes the
  cuts now (WASP-107b is in by the sulfur rule).
- The search used the Exoplanet Archive composite table and MAST, queried on 10 Dec 2026
  [M, `records/planet_selection/`].
- It went through these stages:
  1. 4831 transiting planets were screened (Archive composite table).
  2. 804 pass the mass, Teq and host cuts (`cuts_1to4.csv`).
  3. 30 of them have a public JWST transit of the planet over 3.9-4.6 um (`candidates.csv`, `build_out.txt`).
  4. 4 more have public data at a phase that is neither transit nor eclipse (the same files).
  5. These 34 candidates are the 13 in the sample, the 2 removed for limb asymmetry, the 5 that could still
     be added, 5 reserves, 6 left out and 3 not confirmed as transits.
- Of the 804 planets, 116 have a mass from a mass-radius relation and 19 have none. None of these is in the
  sample.
- The scripts do not read the Archive mass-limit flag, but the 13 planets, the 2 removed for limb asymmetry,
  the 5 that could still be added and the 5 reserves all have flag 0 [M, Archive query of 14 Dec 2026].
- The search counts a visit as a transit when its midpoint is within 0.1 in phase of mid-transit.
- The reduction then checks each visit's own light curve (`data/inhouse_reductions/manifest.csv`).

### The 15 planets that pass the cuts

- The sample is these 15, the two sulfur-rule planets and TrES-4b ("Extension of the sample, fixed before its fits"). Elsewhere on this page "the 13 planets" are the ones below without
  HAT-P-11b and LTT 9779b, and "the 15 planets" are those 13 and the two sulfur-rule planets: a check with one of these numbers was made on them only.
- Fifteen were chosen from the ranked table of 13 Dec. WASP-94Ab and Kepler-12b were then removed for limb
  asymmetry ("Cuts"). All 18 planets have retrieval specs built on our own spectra.
- The wavelength range in the `methods.md` table is that of the spectra in the fit [M, the bin centres of the built fit inputs]. G395H
  has a gap between its detectors near 3.7-3.8 um. MIRI ends at 10.0 um, where every MIRI spectrum is cut ("MIRI LRS past 10 um").
- Mass, radius, Teq and host Teff are from the Archive composite table
  [M, `records/planet_selection/candidates.csv`].
- **In house** is every visit in the fit, 30 in all: NIRSpec, NIRCam, NIRISS SOSS and MIRI LRS. The paper in
  brackets has the published spectrum that ours is compared with.
- **Published data used** is empty: published spectra are comparisons only ("Reduction").
- **Non-public data** is the NIRISS SOSS and MIRI LRS data with no public spectrum, so they are not in the fit.
  - For the bold entries the raw data are public and only the spectrum is not. They stay out unless a paper is published.
- Every visit, with its date and status, is in `records/planet_selection/all_jwst_visits.csv` [M, MAST]. The
  literature behind each entry is in `extensive_methods.md` "What the papers on each planet did" [I, checked 14 Dec
  2026].

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) | In house (compared with) | Published data used | Non-public data |
| --- | --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 | F322W2 1366/2 (Ahrer et al. 2023); G395H 1366/3 (Alderson et al. 2023; Carter et al. 2024); SOSS 1366/1 (Feinstein et al. 2023; Carter et al. 2024); MIRI 2783/1 (Powell et al. 2024) |  |  |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 | F322W2 1274/2 and F444W 1274/3 (Xue et al. 2024); MIRI 2667/51 (Chubb et al. 2026) |  | **SOSS 9709/13 (unpublished)** |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 | G395H 1312/3 (Gressier et al. 2025) |  | **SOSS 1312/1 (unpublished)**; **MIRI 1177/6 (unpublished)** |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 | F322W2 1633/4 and F444W 1633/5 (Zhang et al. 2025) |  | **MIRI 2001/1 (unpublished)** |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 | G395M 1281/2 (Crouzet et al. 2025); SOSS 1281/3 (Heinke et al. 2026); MIRI 1281/1 (Heinke et al. 2026) |  |  |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 | G395H 3838/4 (Kirk et al. 2025) |  |  |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 | G395H 3838/5 (Claringbold et al. 2026) |  | **SOSS 5924/6 (unpublished)** |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 | G395M 2062/3 (Mayo et al. 2025); SOSS 2062/4 (Mayo et al. 2025) |  |  |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 | G395H 4082/1 (arXiv:2604.05049); SOSS 2734/2 (Radica et al. 2023; Wang et al. 2026) |  |  |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 | G395H 3385/2 (Barat et al. 2026); SOSS 3385/4 (Barat et al. 2026) |  |  |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 | G395H 3838/3 (Fairman et al. 2026) |  | **SOSS 5924/5 (unpublished)** |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 | G395H 5924/8 (Ashtari et al. 2026) |  | **SOSS 1201/3 (unpublished)**; **MIRI 2950/1 (unpublished)** |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 | F322W2 1185/2 (Triantafillides et al. 2026); F444W 1185/103 (Triantafillides et al. 2026); MIRI 1177/1 (Triantafillides et al. 2026) |  | **SOSS 5924/3, limb spectra only** |
| HAT-P-11b | 0.079 | 0.39 | 805 | 4653 | G395H 4105/1 and 4105/2 (arXiv:2612.27513) |  |  |
| LTT 9779b | 0.092 | 0.42 | 1955 | 5443 | G395H 3231/1 (Stamer et al. 2026); SOSS 1201/2 (Radica et al. 2024) |  |  |

### Added by the sulfur rule

- The rule: a planet with a published JWST detection of SO2 at 3 sigma or more that holds when the binning of the spectrum changes is in the sample, whatever cut
  it breaks, and each broken cut is stated as a limitation. The four clear SO2 detections (Crossfield et al. 2025: WASP-39b, WASP-107b, HAT-P-26b, GJ 3470b) and TOI-1130b (3.6
  sigma) are then all in. A claim of H2S alone does not count (TOI-5205b, Kepler-12b).
- The condition on the binning is met by a test in the paper, or by SO2 found again in another spectrum of the planet with other bins. Each
  planet with a published detection, checked in its papers:

  | Planet | In by | Holds when the bins change? | Evidence |
  | --- | --- | --- | --- |
  | WASP-39b | the cuts | yes | MIRI: "insensitive to the chosen bin size (smaller bins of 0.15 um derive the same results)" (Powell et al. 2024, 0.25 um bins). Also 4.8 sigma on G395H in 10-pixel bins (Alderson et al. 2023) and 2.7 sigma on PRISM (Rustamkulov et al. 2023) |
  | HAT-P-26b | the cuts | yes | R of about 100 in the fit; "We also tested higher-resolution versions of the spectra and found that they yielded consistent constraints" (Gressier et al. 2025) |
  | WASP-107b | this rule | yes, across spectra | 5.5 sigma on G395H (Sing et al. 2024; one of their reductions has 0.01 um bins), 9 sigma with NIRCam in 0.015 um bins (Welbanks et al. 2024), about 9 sigma on MIRI in 0.15 um bins (Dyrek et al. 2024). No paper refits one spectrum in other bins |
  | GJ 3470b | this rule | our test: same abundance and preference, but just under 3 sigma at both widths | 4.0 sigma in 0.015 um bins; three reductions agree and the detection does not depend on the offset between the filters, but no other bin width is reported (Beatty et al. 2024). Our fits of its NIRCam spectrum alone: 2.8 sigma in 0.015 um bins, 2.95 in 0.03 um |
  | TOI-1130b | the cuts | not tested | 3.6 sigma in 50-pixel (0.03 um) bins, a width chosen from the noise of NRS1; over 3 sigma in all their free retrievals, but none uses other bins (Barat et al. 2026) |

  TOI-1130b passes every cut, so it does not need the rule. GJ 3470b is in by the rule alone. We fitted its
  published NIRCam spectrum with and without SO2 (petitRADTRANS, free abundances, one temperature, a free offset between the filters, one seed a fit), as published and
  with the bins joined in pairs. The mark, set before the fits, was SO2 preferred at 3 sigma at both widths (ln B 3.14; Sellke et al. 2001). It narrowly misses it:

  | Bins | ln B for SO2 | Sigma | log10 SO2 (16, 50, 84 %) |
  | --- | --- | --- | --- |
  | 0.015 um (172) | 2.56 | 2.8 | -4.98, -4.33, -3.84 |
  | 0.03 um (86) | 3.01 | 2.95 | -4.88, -4.31, -3.86 |

  SO2 does not weaken when the bins widen. The paper's 4.0 sigma also uses Hubble and Spitzer data and another model, so the two are not directly
  comparable. Decided after this result was seen: GJ 3470b stays in as a stated exception, and the mark stays at 3 sigma. The paper must say so. Record: `records/retrieval_method_checks/gj3470b_so2_binning/`.
- V1298 Tau b is out (decided; "Planets left out").
- Weaker published SO2 claims, below the 3 sigma mark [the papers' own numbers; for WASP-96b our conversion of the Bayes factor by Sellke et al. 2001]:

  | Planet | SO2 against the same model without it | Bins | Tested in wider bins? | In the sample? |
  | --- | --- | --- | --- | --- |
  | WASP-96b | ln B 2.69, about 2.8 sigma (arXiv:2604.05049) | R = 300 | partly: at R = 100 SO2 is "not fully resolved" and its abundance "not well constrained" | yes, by the cuts |
  | TOI-421b | 2.4 and 1.7 sigma in two reductions; a second code prefers no SO2 (arXiv:2501.01498) | R = 50 | no | no |
  | L 98-59b | 2.2 to 2.4 sigma; the paper's 3.6 sigma is against a flat line (arXiv:2501.18680) | 0.01 um | yes, about 2 sigma in 0.02 and 0.04 um bins too | no: rocky |
  | L 98-59d | "about 2 sigma" (arXiv:2408.15707) | R about 100 | no | no |
  | HIP 67522b | 1.8 sigma (arXiv:2409.16355) | 15 pixels (about 0.01 um) | not checked | no |
  | WASP-166b | 1.5 sigma (Mayo et al. 2025) | 0.018 um | not checked | yes, by the cuts |
  | WASP-15b | no significant gain from SO2 alone (Kirk et al. 2025) | R = 100 and 400 | not reported for SO2 | yes, by the cuts |

  WASP-17b has 2.3 sigma in its nightside emission (arXiv:2510.06169), which is not a transit. TOI-270d has "potential signatures" without a significance (Benneke et al. 2024).
  A mark of 2.5 sigma would add no planet and would make the exception for GJ 3470b unnecessary. A mark of 2 sigma would add L 98-59b, and TOI-421b and L 98-59d on
  a loose reading. No mark brings in V1298 Tau b, because its paper does not find SO2 in wider bins, and no mark removes a planet that passes the cuts.
- WASP-107b: SO2 at 9 sigma in MIRI LRS (Dyrek et al. 2024), also in Welbanks et al. 2024 and Sing et al. 2024.
  It fails the spot rule at 5.2 sigma and may need a spot term, which our fit does not have ("Starspots"). Visits used: NIRSpec G395H 1224/3, NIRCam F322W2 1185/8 and F444W 1185/9,
  MIRI LRS 1280/1 (Dyrek et al.). NIRISS SOSS 1201/8 is reduced but left out of the fit ("Changes and data left out"). G395M 1201/502 is an eclipse and is not used. Sing et al.
  2024 infer Kzz = 10^11.6 +- 0.1, inside the prior.
- GJ 3470b: SO2 near 4.1 um from NIRCam (Beatty et al. 2024). 11.1 +- 0.9 Earth masses (0.035 MJ), host 3650
  K, Teq 600 K: it breaks the host, mass and temperature cuts. Visits used: NIRCam F322W2 1185/16 and F444W
  1185/17. Not used: G395H 1201/10 (an eclipse) and G395H 4536/1 (no published spectrum).
- Both have been through the screens of the 13. WASP-107b breaks only the spot rule. GJ 3470b breaks the
  mass floor (0.044 MJ), the Teq floor (681 K) and the host cut (3600 K). Each passes the rest:
  - its 4 um transit has a paper by its own team, since the program PI is an author (Sing et al. 2024, GTO 1224;
    Welbanks et al. 2024 and Beatty et al. 2024, GTO 1185);
  - neither has a limb temperature difference above 300 K. WASP-107b has 180 +- 36 K on F322W2 (Murphy et al.
    2024; 68 and 137 K in their other two reductions). GJ 3470b has no measurement;
  - neither paper claims H-;
  - the published masses agree: WASP-107b max/min 1.25 over seven rows; GJ 3470b 13.9 Earth masses (Archive)
    against 11.1 +- 0.9 (Beatty et al.).
  GJ 3470b's paper fits stellar heterogeneity in its grid retrieval and the spot fraction goes to zero
  (no statistic) [M, the saved paper texts]. Murphy et al. 2025 suspect further spot crossings on WASP-107b
  (G395H near third contact; SOSS near second and third) but give no times and are not the paper on those visits,
  so under the spot-window rule they stay unmasked. The visit list is
  `records/planet_selection/visit_plan/visits.csv`.

### Planets that could still be added

- Five planets pass every cut, but their 4 um visit has no paper yet, so they are not in the sample. They join
  only if it is published. HATS-72b and WASP-6b have only PRISM, so they would also need that mode back:
  1. **WASP-69b** (0.260 MJ, Teq 971 K, host 4792 K; G395H 3712/1). SOSS 5924/2 (a figure only, Wang et al.
     2026) and MIRI 3712/2 are also unpublished.
  2. **WASP-131b** (0.273 MJ, 1464 K, host 5990 K; G395H 9709/10).
  3. **WASP-63b** (0.370 MJ, 1529 K, host 5550 K; G395H 5924/9). SOSS 2113/5 is also unpublished.
  4. **HATS-72b** (0.125 MJ, 740 K, host 4656 K; PRISM 5924/10). MIRI 7849/1 is proprietary until 2027.
  5. **WASP-6b** (0.467 MJ, 1148 K, host 5438 K; PRISM 5924/16). Another team's paper is in preparation.
- Five reserves ranked below the first sample. HAT-P-11b has joined it ("Extension of the sample, fixed before its fits"), none of the others for now. Each would add one or two visits to reduce, and the two PRISM ones would need
  that mode back.
- HAT-P-11b (arXiv:2612.27513, which finds no SO2) passes every cut; WASP-127b's own team has its analysis in preparation ("Extension of the sample, fixed
  before its fits"). TOI-4010c, HAT-P-65b and
  TOI-2031 Ab pass all but the one on the data: no paper by their own teams on these visits was found [I, arXiv searches of December 2026].
- The notes come from the ranked table and were not rechecked
  [I, `git show 3d73562:methods/drafts/sample_ranking_codex_2026-12-13.md`].
- In rank order:
  1. **WASP-127b** (0.165 MJ, Teq 1422 K, host 5620 K; G395H 2437/1). It is a reserve, not in the sample. About
     10 % of the star's flux is in the slit, and its reduction fails the bar on NRS2.
  2. **HAT-P-11b** (0.079 MJ, 805 K, host 4653 K; G395H 4105/1 and 4105/2). It has two bright visits and an
     active star.
  3. **TOI-4010c** (0.064 MJ, 905 K, host 4960 K; PRISM 5894/1 and 5894/2). The proposal predicts saturation in
     the blue. The ranked table gives 5894/1 to planet b and the search table to planet c; this is unverified.
  4. **HAT-P-65b** (0.554 MJ, 1824 K, host 5872 K; PRISM 3969/4 and 3969/6). It is near the hot edge, and its
     mass is known to 16.5 %.
  5. **TOI-2031 Ab** (0.800 MJ, 1357 K, host 6490 K; G395H 9025/4). Its mass is known to 28.8 %.
- Three more planets pass the Teq and host cuts, but none of their public visits is confirmed as a transit of
  the planet. Their light curves would settle it.
  - HIP 67522c (0.069 MJ, an upper limit; 917 K, host 5675 K): G395H 2498/1 at catalogue phase -0.32.
  - TOI-849b (0.132 MJ, 1932 K, host 5257 K): G395M 5967/2, 5967/3 and 5967/11 at phase +0.35.
  - WASP-47b (1.177 MJ, 1264 K, host 5565 K): G395H 3615/1 and 3615/2 at phases -0.24 and -0.19.

### Extension of the sample, fixed before its fits

Set on 26 Dec 2026, after the first fits of the 15 planets were seen and before any fit of an added planet. The aim is to test their mean
S/C on planets that did not suggest it. The published H2S
and metallicity values of the added planets were known when the list was made, so it is not blind to them. It is inclusive instead: every
planet that meets the rules is added, and none is dropped after its fit. A paper that appears later starts a new list.

- Added under the cuts as they stand: HAT-P-11b (G395H 4105/1 and 4105/2) and LTT 9779b (G395H 3231/1 and SOSS 1201/2). Both fits have finished and passed their end checks.
- WASP-127b is left out for now: Fu et al. 2025 (arXiv:2501.02081, with the program's PI) show its spectrum but leave the analysis to a paper of the
  observing team, in preparation.
- LTT 9779b (0.092 MJ, 1955 K, host 5443 K; G395H 3231/1) was added in the same way on the same day. The first search missed it: it marked this
  21 h phase curve "eclipse/phase only", but the curve holds a full transit, and the team published its spectrum in September 2026 (Stamer et al.,
  arXiv:2609.36206). A second search of every phase curve for a transit found one other planet inside the cuts, WASP-43b (G395H 1224/2), with no paper
  on its transmission spectrum.
- A phase curve is reduced around its transit only, from the exposure segments its paper fits: segment 4 of 7 for LTT 9779b G395H (Stamer et al.: "the middle
  segment (out of 7)"; integrations 4411-5880) and segments 12-16 of 26 for its SOSS curve, the whole segments inside the integrations 2000-3000
  that Radica et al. 2024 (arXiv:2401.15548, sec. 3.1) fit. The planet's own brightness changes over those hours; as in both papers, the straight line in
  time takes it up. Code: `segments` in `targets.toml`.
- LTT 9779b crosses near the star's edge (impact parameter 0.92 +- 0.01, Radica et al. 2024), so its depth leans on the limb darkening. The two published SOSS
  spectra differ by 170 ppm in the mean and by about 100 ppm more past 2.4 um [M, the two reference files in `pass_bar_references/LTT9779b/`]. The pass bar compares with
  Radica et al., whose code became exoTEDRF; Stamer et al. themselves warn about the shape of theirs near 2.4 um.
- Added with one cut relaxed: TrES-4b (disputed mass; every published value is above 0.2 MJ, and the fit takes the most precise one, as
  for every planet), fitted. WASP-94Ab and Kepler-12b (limb temperature difference above 300 K) were allowed too, and are not fitted.
- Condition for the last two: noise-free fakes with solar S/C, made with two edges at the published contrast on the planet's own bins and errors and fitted
  with one edge, read back a median S/C within a factor 1.5 of solar. If not, they are not added.
- All 18 planets are the sample, and every average and trend uses all of them (decided 30 Dec 2026, after their fits; before that the three were to be reported apart).
  The first 15 alone are given for comparison, and each average also without WASP-107b and GJ 3470b, which came in by the sulfur rule.
- The mass split stays at 0.2 MJ. It was chosen after the first 15 were seen, so the slope with log mass is given beside it, and the split is repeated with
  HAT-P-12b (0.208 MJ) in the lower group. The difference between the groups is given with one scatter for both and with one each.
- The high mean of the planets above 0.2 MJ holds if the average with the added planets is above solar at 0.977 or more, fails below 0.84, and is weaker between.
- Expected gain [E, simulation with the present posteriors as stand-ins]: with three added giants the error of their mean falls from 0.167 to about 0.145 dex; if
  the mean is real, the three alone show it at 95 % in about 1 trial of 5; ten would in about 3 of 4.
  An independent calculation gives the same means, errors and probabilities for the first 15. The chance for the three alone depends on the largest
  scatter between planets the fit allows, because three planets cannot measure it: 0.12 with a limit of 2.5 dex, 0.23 with the 1.5 dex used here, 0.38
  with 1.0 dex. With the scatter taken from the first ten planets it is 0.49, but a truly solar mean then passes in 0.09 of the trials and not 0.04 [E].

### Planets left out

- Five planets pass the cuts on mass, temperature, star and data but fail another, so adding one of them would change a sample rule. Two of them, WASP-107b and TrES-4b, are back in.
  - WASP-107b (0.104 MJ, 734 K, host 4425 K; G395H 1224/3, F444W 1185/9): its paper prefers spots at 5.2 sigma.
    It is in the sample by the sulfur rule ("Added by the sulfur rule").
  - WASP-52b (0.460 MJ, 1301 K, host 5000 K; G395H 3969/3): its paper prefers spots at 3.8 sigma on G395H.
  - HAT-P-18b (0.175 MJ, 847 K, host 4870 K; G395M 5844/1): its paper prefers spots at 5.8 sigma on NIRISS.
  - TrES-4b (0.780 MJ, 1784 K, host 6200 K; G395H 3838/1): its published masses differ by a factor of 1.85.
    It is in the sample all the same, with that limitation stated ("Extension of the sample, fixed before its fits").
  - WASP-17b (0.780 MJ, 1546 K, host 6550 K; G395H 1353/3): it needs H-, which the model does not have.
- Two planets of the earlier 15-planet selection were removed for limb asymmetry ("Cuts").
  - WASP-94Ab (0.500 MJ, 1502 K, host 6170 K; G395H 3154/1, Ahrer et al. 2025; SOSS 5924/4, Mukherjee et al.
    2026). Its G395H visit is still reduced, as a known-answer check against the BOWIE-ALIGN file; its
    spectrum enters no fit.
  - Kepler-12b (0.432 MJ, 1485 K, host 5947 K; PRISM 3969/1 and 3969/5, Holmberg et al. 2026). Its PRISM
    visits are not reduced. Its MIRI LRS visits 7849/4 and 7849/7 are proprietary until 2027.
  - The notes on these two planets further down (starspots, UV proxy, companions, what their papers did)
    are kept as records.
- DS Tuc Ab (under 1.30 MJ, 851 K, host 5428 K; G395H 6670/1) fails the mass cut: its Archive mass is an upper
  limit (flag 1) [M, 14 Dec 2026].
- V1298 Tau b (0.041 MJ, 688 K, host 4970 K; G395H 2149, Barat et al. 2025, arXiv:2507.08837) is below the mass and Teq floors, and the sulfur
  rule does not bring it in.
  - The paper finds SO2 at 4 sigma in 10-pixel bins. In 20-pixel bins, "we do not find SO2". The authors say wider bins may dilute a narrow
    feature. Their self-consistent grid does not predict SO2.
  - The host is 10-30 Myr old and active, and it flared during the transit.
  - The rule had no condition on the binning when the paper was read. Without that condition the planet would be in.
- Some planets with public data in the band miss one cut. Their transit status was not checked
  [M, `records/planet_selection/near_miss.txt`].
  - Five PRISM targets have hosts below 4000 K: TOI-3757b (3913 K), HATS-75b (3790 K), HATS-6b (3724 K),
    TOI-3714b (3660 K) and TOI-5205b (3430 K). GJ 3470b also fails the mass floor.
  - KELT-7b (2041 K, G395H) and WASP-19b (2113 K, PRISM) are too hot.
  - NGTS-10b (2.16 MJ, PRISM) and HAT-P-14b are too massive.

## Data

- The table in "The 15 planets that pass the cuts" gives the data of each planet, by instrument.
- Six of the 13 have no NIRISS or MIRI spectrum in the fit: HAT-P-26b, HD 189733b, WASP-15b,
  HAT-P-30b, NGTS-2b and HAT-P-1b.
- The reductions' start values (ephemeris, orbit, host) of every sample planet, the two sulfur-rule planets
  included, are in `records/planet_parameters/reduction_params.csv`.
- The NIRCam, MIRI and SOSS visits, and every visit of the two sulfur-rule planets, are listed with their transit test, reference
  file, trims, tilt and spot settings in `records/planet_selection/visit_plan/visits.csv`.
- Hubble spectra are left out (decided by the maintainer). Adding the WFC3 spectra of Tsiaras et al. 2018 to the six planets without NIRISS data that have one is
  expected to change the widths of O/H, C/O and S/O by x0.88 to x1.08 (WASP-80b: C/O x0.73, S/O x0.80) [M, simulated data]. Record: `records/retrieval_method_checks/hubble_wfc3/result.txt`.

### Unpublished data, not used

- The survey uses only published visits. It neither waits for nor asks for data with no paper by their own team (decided). They are listed as a
  record of what is left out [I, `extensive_methods.md` "What the papers on each planet did"]:
  - the 4 um visits of the five planets that could still be added, and of the reserves TOI-4010c, HAT-P-65b and TOI-2031 Ab;
  - the nine NIRISS SOSS and MIRI LRS data sets in bold in "The 15 planets that pass the cuts";
  - WASP-39b G140H 8017/1 and G235H 8017/2 ("Notes on single visits").
  - GJ 3470b G395H 4536/1 (program 4536, "Constraining the SO2 Abundance of GJ 3470 b"; public
    2026-03-07; no paper found) [M, MAST, the data audit].
- All are public on MAST. Most useful for S/O first:
  1. **GJ 3470b G395H 4536/1**: a second 4 um transit, from a program aimed at SO2.
  2. **HAT-P-26b MIRI 1177/6**: the 7.3 um SO2 band.
  3. **HAT-P-1b MIRI 2950/1**: a program aimed at SO2.
  4. **HD 189733b MIRI 2001/1**.
  5. **NIRISS SOSS** (no sulfur band, but the blue end of the fit): HD 209458b 9709/13, HAT-P-30b 5924/6 and NGTS-2b 5924/5;
     HAT-P-26b 1312/1; HAT-P-1b 1201/3. WASP-80b 5924/3 is published as limb spectra only.
  6. **WASP-39b G140H 8017/1 and G235H 8017/2**.
  7. The 4 um visits of the five planets that could still be added.
- One of these has a spectrum as a figure only: WASP-69b SOSS 5924/2 (Wang et al. 2026, arXiv:2608.19756). The WASP-80b
  MIRI 1177/1 spectrum (arXiv:2604.13168) was a figure only until its authors released it: 28 bins from 5 to 12 um, with
  the control files (Zenodo 25105532) [M, the file on disk]. It is the comparison for our reduction, cut to 5-10 um like
  every MIRI spectrum. Its paper fits three spot crossings in this visit. For WASP-80b SOSS 5924/3 only the morning and
  evening limb spectra are public (Fu et al. 2025), and the visit covers no sulfur band; it stays out (decided).

### Notes on single visits

- **WASP-39b SOSS and WASP-96b SOSS** each list two papers; the fit uses our own reduction.
  - The published-spectra manifest names no program. Each match of a spectrum to a visit comes from the paper's text, or
    from the visit being the only one in that mode. The `evidence` column of
    `records/planet_selection/literature_status.csv` marks which.
- **HD 209458b 2667/51** is the visit of Chubb et al. 2026 (arXiv:2606.00177, Zenodo 10.5281/zenodo.20089901).
  - It holds the first 28 % of the transit, counted from first to fourth contact: 50.8 of 184 min [M, the visit's time stamps against the fixed orbit
    and mid-transit of our fit]. So the visit file flags it `neither`. That is the ingress (25.9 min) and 24.8 min after it, or 19 % of the 132 min
    between second and third contact, which matches the "ingress plus 19% of full transit" of Chubb et al. The start trim removes only
    time before the transit.
- **TOI-1130b** has transit timing variations, and the Archive ephemeris is stale.
  - The Archive puts the transit in 3385/2 at phase 0.45.
  - We use the mid-transit time measured from the 3385/2 light curve
    [M, `code/reduction_pipeline/targets.toml`].
  - Barat et al. 2026 date their transits of planet b to 20 Aug 2024 (G395H) and 24 Aug 2024 (SOSS). These are
    3385/2 and 3385/4, one period apart.
  - 3385/1 is a transit of planet c [M, `candidates.csv`].
  - 3385/3 falls 3.54 periods of planet b after 3385/4 and 25.00 periods of planet c before 3385/1, so we take
    it as a planet c visit [I]. Nobody has published it. It is listed under `[[excluded]]` in `targets.toml`
    and `manifest.csv`.
- **HATS-72b 2594/1** ends before the transit.
  - Its catalogue phase is -0.05, inside the 0.1 screen only because the period is 7.3 d.
  - Its MAST time span (JD 2460263.526-2460263.795) ends 4.5 h before the predicted ingress.
  - The Archive ephemeris gives mid-transit at JD 2460264.048, and it puts mid-transit in the middle of the
    PRISM visit 5924/10.
  - The 2594/1 light curve was not inspected [M, MAST and Archive, 14 Dec 2026].
- **WASP-39b 8017/1 and 8017/2** (G140H and G235H) are public NIRSpec transits that we do not reduce.
  - They have no paper by their own team, so the rule on unpublished data leaves them out.
  - No other planet has these modes, and NIRISS SOSS covers the band.
- **HAT-P-12b 6219/1** (MIRI LRS slit, 2025-03-26) is public and left out: its spectrum is a figure only (Dyrek
  et al. 2026, arXiv:2608.04110), so the rule on unpublished data applies. 1281/1 covers the band.
- **HD 189733b MIRI MRS 1633/1-3** are public and left out: no paper with their spectrum was found (a web search
  of 20 Dec), and MRS is not a survey mode.
- **WASP-80b F444W 1185/103 and MIRI 1177/1** rest on Triantafillides et al. 2026 (arXiv:2604.13168, revised after
  the referee, no journal reference yet), by the programs' own team; it counts as published.
  - The MIRI reduction of 1281/1 in Heinke et al. 2026 is credited there to a paper in preparation. It states no wavelength map; our pass-bar
    reference assumes specwcs_0006, which is wrong: the bins are on 0009.
- **Three MIRI LRS visits are not public yet**, none of a planet of the sample: Kepler-12b 7849/4 (until
  2027-06-13) and 7849/7 (until 2027-07-29), and HATS-72b 7849/1 (until 2027-06-03).
- **Other archive rows** are not used: 16 eclipse visits, the short-wave images taken beside a NIRCam grism
  exposure, three MIRI IFU visits of HD 189733b, and Kepler-12b 7849/2 (flagged `neither`). They are rows of
  `records/planet_selection/all_jwst_visits.csv` (column `event` `eclipse` or `neither`; instrument
  `NIRCAM/IMAGE` or `MIRI/IFU`).
- **Three papers carry date or program errors** [I].
  - Triantafillides et al. give the MIRI date as 2023 in one place (MAST: 2022).
  - Dyrek et al. write program 6215 once (MAST: 6219).
  - Maguire et al. 2026 date the HD 209458b NIRCam visits of program 1274 to 10 and 16 Nov 2022 (MAST: 10 and
    6 Nov).

- **Companions and field stars of the 15 hosts screened** (the 13 of the sample, WASP-94A and Kepler-12)
  [I, the outside review of the G395H and G395M recipe; the
  arXiv ids are as it gives them and were not re-read here, except Carter et al. 2024, Triantafillides et al.
  2026, Radica et al. 2026 and Mayo et al. 2025 (arXiv:2407.13893, 2604.13168, 2604.05049, 2501.00609)]. The NIRSpec
  S1600A1 aperture is 1.6 arcsec square (Mayo et al. 2025, sec. II). Only HAT-P-26 can have a star inside it.
  The review did not measure diffracted or scattered light and set no 3-5 um dilution limit for any host. The
  screen is against this NIRSpec aperture only; the NIRCam, SOSS and MIRI visits are not screened (the WASP-94A
  companion's wing sits in the SOSS background rows).
  - HAT-P-12: no AO companion (Ngo et al., arXiv:1501.00013, sec. 3.1, Table 2).
  - HAT-P-26: a 4000 K spectroscopic candidate within 54 au, possibly in the aperture (next bullet).
  - HAT-P-30: outside; a companion at 3.856 arcsec and a background source near 10 arcsec (Evans et al.,
    arXiv:1603.03274, sec. 4.7).
  - HAT-P-1: outside; a bright binary at 11 arcsec (Nikolov et al., arXiv:1310.0083, sec. 1).
  - HD 189733: an M dwarf at about 11 arcsec; the visits are NIRCam (Boyajian et al., arXiv:1411.5638, sec. 2.1).
  - HD 209458: a 1.66 arcsec candidate rejected by NACO follow-up; the visits are NIRCam and MIRI (Faedi et al.,
    arXiv:1305.3795, App. A).
  - Kepler-12: outside; a source 5 arcsec SE, about 8 mag fainter in J (Fortney et al., arXiv:1109.1611, sec. 3.1).
  - NGTS-2: Gaia and centroid vetting, too little for a limit (Raynard et al., arXiv:1805.10449, sec. 2.1).
  - TOI-1130: no NaCo detection to 5.7 mag contrast at 1 arcsec (Huang et al., arXiv:2003.10852).
  - WASP-15: no detection in imaging (Evans et al., arXiv:1603.03274, sec. 5.2).
  - WASP-39: no close source; Carter et al. 2024 fix every dilution factor to 1 (arXiv:2407.13893, Methods).
  - WASP-80: a candidate at 2.132 arcsec, 9.25 mag fainter (Bohn et al., arXiv:2001.08224, sec. 4.2.13); the
    visits are NIRCam and MIRI, and Triantafillides et al. 2026 mask a background star's trace (sec. 3.2.1).
  - WASP-94A: outside; a bright binary companion at 15 arcsec (Neveu-VanMalle et al., arXiv:1409.7566, sec. 2).
  - WASP-96: two field spectra cross the SOSS trace and Radica et al. 2026 correct them (arXiv:2604.05049);
    none is known for G395H. The correction is that of Radica et al. 2023 (arXiv:2305.17001, sec. 2.2.4): a
    zeroth order near column 790 (about 2.04 um, about 15 columns, about 750 ppm of dilution) is measured by
    interpolating the trace profile across it; a first-order contaminant (Gaia DR3 4990044874536787328, Teff
    3900 K) is modelled with a PHOENIX spectrum and dilutes up to about 100 ppm over a wide range. Both are
    subtracted from every integration's spectrum as a function of wavelength: no single dilution factor, and
    Zenodo 17065171 holds only the corrected light curves. Our SOSS reduction masks the zeroth order (columns
    783-797, 2.0437-2.0584 um; "Published masks" in "Reduction settings and their sources") and subtracts the
    first-order field star ("Neighbouring stars on SOSS" below), while the pass-bar reference is corrected for both. The subtraction cannot be repeated exactly
    from published information, though the star's place and stellar model are given (`records/reduction_checks/soss_field_stars/`): exoTEDRF has no such step (2.0.0, 2.5.0, GitHub main), Zenodo 17065171 holds only the
    corrected spectra (`WASP-96_box_spectra_fullres_contamcorr.fits`), and neither paper gives the order-0 column range
    and flux or the contaminant's extraction box, PHOENIX normalisation and smoothing. Wang et al. 2026 (sec. 2) repeat
    the correction on the images (order 0 over about 11 columns, order-1 contaminant mainly 1.3-1.5 um). Before
    the full rerun the first-order field star was left in [E, from the papers' numbers on the reference grid]: up to about 100 ppm, at most
    0.75 of the median error, over 1.27-1.75 um (95 of 361 order-1 bins; range read from Radica et al. 2023 Fig. C3).
    The mask leaves the two R=300 reference bins 2.0452-2.0589 um without a fit; the pass bar excludes them
    (`pass_bar_excluded_um`, Radica et al. 2023 sec. 2.2.4) (decided).
  - WASP-166: outside; the nearest Gaia DR2 source is 8 arcsec away and 9 mag fainter (Hellier et al.,
    arXiv:1811.05292, sec. 3).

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
  - The survey applies no correction. Stated as a limitation.
  - Size, if the star is real and wholly in the extraction: a flux ratio of 0.36-0.39 over 3-5 um, so depths
    26-28 % lower [E, outside review]. It
    assumes blackbodies, a 4000 K, 0.60 R_sun companion and a 5142 K, 0.816 R_sun primary. The review calls it
    illustrative, not a measured dilution or a correction to apply.

## Reduction

- We reduce every published JWST transit of the 18 planets ourselves, with Eureka! (exoTEDRF for SOSS
  Stages 1-3), at R = 100. For the 15 that pass the cuts: 30 visits, 20 of
  NIRSpec (G395H, G395M) and NIRCam grism, 6 of NIRISS SOSS and 4 of MIRI LRS [M, the table in "The 15
  planets that pass the cuts"].
- The NIRSpec recipe is the BOWIE-ALIGN Eureka! reduction of WASP-15b (Kirk et al. 2025) ("Where a setting comes
  from").
- The known answers: for G395H the WASP-15b baseline, for G395M WASP-166b (Mayo et al. 2025), for NIRCam
  WASP-39b F322W2 1366/2 (the Carter et al. 2024 R = 100 spectrum, the fixed-LD table of Zenodo 10161743 [M,
  byte-identical to `Fixed_LimbDarkening/NIRCam_F322W2/R100.csv` in its archive]; the stage-by-stage match uses the
  Ahrer et al. 2023 ERS control files)
  and HD 189733b F444W 1633/5, for MIRI LRS
  WASP-39b 2783/1 (Powell et al. 2024) and HAT-P-12b 1281/1, for NIRISS SOSS HAT-P-12b 1281/3, WASP-39b
  1366/1 and WASP-96b 2734/2.
- A mode's spectra enter a fit only after its known-answer visit passes.
- The modes are done in this order: G395H and G395M, NIRCam, MIRI LRS, NIRISS SOSS. Each visit has passed or is
  accepted for a stated reason (`accepted_comparisons.csv`); the published SOSS and MIRI spectra are comparisons only.
- **NIRISS SOSS (decided by the maintainer).** exoTEDRF does Stages 1-3 for every SOSS visit, followed by the
  survey's light-curve fits (`records/reduction_recipe_notes/register/outside_choices.csv`). The rule was that
  Eureka! reduces it if its pilot on WASP-39b and WASP-96b passes the bar against the published spectra; the
  pilot did not pass (`records/reduction_checks/soss_pilot/result.json`).
  - The outside audit preferred exoTEDRF. The installed Eureka! lacks corrections that changed published SOSS
    spectra, and the timing of the 1/f correction can change a spectrum's shape [I, the outside audit].
  - No survey SOSS visit has a public Eureka! recipe. The nearest is KELT-7b (Zenodo 20419021), not a survey
    planet [M, `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv`].
  - The baseline record (Heinke et al. 2026, HAT-P-12b) is reproduced from raw data on its own software:
    every bin's depth within 0.63 sigma of the record's, fitted the same way [M, `records/reduction_checks/baseline_soss/replica/`]. That run was fed the record's first-pass products (pixel flags,
    white light curve, trace centroids).
  - Each SOSS visit gets one first pass and then the standard pass. The first pass is the standard
    configuration with the three first-pass inputs unset; its pixel flags, white light curve and trace
    centroids feed the standard pass. The record's first-pass settings are not published. On HAT-P-12b
    this recipe moves no binned depth by more than 0.13 sigma from the run fed the record's own products.
    A second first pass (centroids in every stage) comes closer to the record's first-pass files. It was
    not fed to a standard pass; the 0.5 and 0.9 ppm by which our run differs from the one fed the record's
    products is taken as the most it could gain [M for the 0.13 sigma, I for the bound; `records/reduction_checks/baseline_soss/twopass/`]. The choice has no published precedent;
    the maintainer decided on one first pass.
  - Every SOSS run opens the raw files as ramp models. This departs from the record's own path, which
    stops on the files MAST serves now (`errors_found.md` item 15).
  - exoTEDRF runs as released, with its unmasked reset artefact in the last integration of each file, as
    in the published reductions (`errors_found.md` item 15). The size is not separated; an upper limit is
    1.5e-4 of one integration's flux.
- **Cosmic rays (NIRSpec).** The jwst jump step runs as released, at threshold 6: sigma clipping across the
  integrations of a file of 100 integrations or more, the two-point method below that. The WASP-15b recipe's
  own thresholds (15 and 10) are defective on short files (`errors_found.md` item 8). A test with the visit cut
  into files four ways found no dependence on the cut once the two Eureka! repairs are on, and the same depths
  for clipping at 6, clipping at 10 and two-point at 10 within 1 ppm in the mean [M,
  `records/reduction_checks/baseline_w15/recut_compare.log`]. The driver's template holds 6.0 [M, `templates/nirspec/S1.ecf`].
- Every setting, with its source, is in `extensive_methods.md` "Reduction settings and their sources".
- Every choice of every mode is one row of `records/reduction_recipe_notes/register/choice_register.csv`, with its source and the test that
  closes it. A mode is not run while one of its Stage 1 to 3 rows is open.
- A wavelength range that cannot be reduced reliably is cut for every planet, by one stated criterion.

### Where a setting comes from

- **The other modes (decided by the maintainer).** NIRCam, MIRI LRS and SOSS follow the same path as
  NIRSpec: one published reduction per mode is the baseline, and each setting of ours is a step away from it,
  measured where the mode's table gives a size. NIRCam: the WASP-80b record (Triantafillides et al. 2026) holds
  no stage products, so its control files set the settings and the stage-by-stage match is the WASP-39b F322W2
  pilot (Zenodo 10161743); rows the table marks unmeasured are not yet steps measured.
  - Order of sources for a setting: (1) a rule set for every planet in `methods.md`; (2) the baseline
    record's control file, for what the instrument forces; (3) the paper on that visit, then the other published
    control files of the mode, then the Eureka! 1.4 template.
  - A paper's choice that a rule overrides is run once on the known-answer visit and its size is listed here.
  - The baseline supplies what the instrument forces: the detector steps, the windows, the background, the correction of 1/f noise, the
    saturation handling and the integrations trimmed at the start.
  - A published hand-made mask of bad pixels or columns is never copied. It is used as a test: the automatic rule must catch what it
    holds, or the difference is measured. Columns that a paper or its record masks for light from another star are copied, with their source
    (SOSS only: "Published masks" in the SOSS table). One is widened: WASP-39b SOSS near 2 um, by six columns that read low in both light curves. One range is
    left out of figures only: WASP-39b SOSS at 0.973-0.990 um, below the fit's blue edge (`records/reduction_checks/soss_field_stars/light_at_098um/`).
  - MIRI: the pass bar is read inside 5.0 to 10.0 um, since the only full Eureka! record of a survey visit is
    the WASP-39b reduction with the unexplained drop.
  - SOSS: exoTEDRF runs in its own Python environment beside the Eureka! one. The version is the baseline
    record's (exoTEDRF 2.0.0, jwst 1.12.5; Heinke et al. 2026, Zenodo 19356398) for every SOSS visit, so that
    no step between that version and a newer one is unmeasured. Build:
    `records/reduction_checks/baseline_soss/env_baseline/build.sh`.
  - Every MIRI visit cuts the first 30 min and fits a line and one exponential ramp, HD 209458b
    included [`records/reduction_checks/miri_settling/one_rule/`]. The per-visit trims below are those of the spectra before the full rerun.
  - The start trim is an elapsed time. NIRCam: 30 min for both filters and no end trim (the baseline gives
    29 min and 42 min and an end trim; cadence runs from 2 s to 81 s over the eleven visits) [I]. MIRI settles for up to about an hour after the exposure
    starts, by a different amount on each visit. Before the full rerun it trimmed 144 s,
    the baseline's 9 integrations, which is 9, 114, 6, 31 and 23 integrations on WASP-39b, HD 209458b, HAT-P-12b,
    WASP-80b and WASP-107b [M for WASP-39b, HAT-P-12b and WASP-80b, from their Stage 4 time arrays; I for the
    other two, from the cadences in `records/planet_selection/visit_plan/visits.csv`]. The 9 is the
    record's Stage 5 file (`manual_clip [[None,9]]`, Zenodo 10055845); the paper's text says it trimmed the
    first 10 [M, `arXiv:2407.07965`]. A MIRI visit whose compared reduction trimmed more
    took that trim, its record's Stage 5 file over its text (never chosen from our data):
    - WASP-107b 1630 s: the 250 integrations of Dyrek et al. 2024 Methods 1.2 (Welbanks et al. 2024 trim 800,
      CASCADe 744, TEATRO 1.4 h) [M, `arXiv:2311.12515` lines 1152-1155; `records/reduction_checks/miri_start_trim/summary.txt`].
    - HD 209458b 12724 s: the 10,000 integrations of the short-baseline branch with a linear baseline (Chubb et
      al. 2026 Sec. 3.3, "short cutting 10,000", and App. A), which their record shows is the compared spectrum,
      not the 2,000 cut the paper's Fig. 3 labels it with [I, `errors_found.md` item 29].
    - WASP-80b 3816 s: the 800 integrations of Triantafillides et al.'s record (`manual_clip [[None,800]]`,
      Zenodo 25105532, `LRS_ECFs/S5_wasp80b_transit.ecf`); the paper's Sec. 3.8.1 says 200 [M].
    - Each count is checked on the visit's own time array (1.27243 s and 4.77093 s cadences).
    SOSS: as its baseline record.
  - NIRCam choices closed on the WASP-39b F322W2 pilot (sizes in `records/reduction_checks/baseline_nircam/pilot_f322w2/`; every arm passes the
    bar, so none is decided by it):
    - No group-level background in Stage 1, as Ahrer et al. 2023 and the baseline record. Column by column adds
      noise; row by row moves depths by amplifier, by up to 0.87 sigma.
    - `poly_wavelength True` on F322W2: the Eureka! template's value and that of the public NIRCam Stage 3 files
      that set the key (the ERS WASP-39b file leaves it out; its archived wavelength array equals Eureka!'s cubic
      to 2e-4 nm), within 2.9 nm of the pipeline solution. F444W: our Stage 3 `wave_1d` equals the polynomial on
      HD 189733b and the current pipeline map differs from it by at most 3.0 nm (`records/reduction_checks/nircam_wavelength/nircam_wavelength.log`); the stellar-line check is owed.
    - Both Eureka! repairs are off on NIRCam, which is Eureka! as released (`eureka_repairs = false`): the
      median-frame repair changes the mean by -1.9 ppm and harms one bin by 1.0 sigma, and the gain-map repair
      changes nothing there (the current gain file is uniform on this detector).
    - Half-widths as the baseline record: 9 (F322W2) and 5 (F444W). The ERS record used 5 on F322W2
      (`errors_found.md` item 11); 5 against 9 is 15 ppm rms.
    - `nfiles` covers every file of the visit (the baseline's 4 and 100): with 1 the median frame comes from
      the first file only, a step of -25 ppm here. `bg_row_by_row False` is written in every Stage 3 file.
  - MIRI acceptance: the four checks of "Accepting a spectrum", as for every mode, read from 5 to 10 um;
    `compare.py` applies them to every compared detector and a failure stops the visit. Against the record of
    Powell et al. 2024 WASP-39b fails two of them since the sky under the trace is subtracted: median 0.567 sigma, 0 % beyond
    2 sigma, error ratio 1.00, slope 4.7 of its scaled error [M, `data/inhouse_reductions/WASP-39b_MIRI_LRS/compare.json`]. With the
    predicted sky added to the published depths all four pass [M, tested on our spectrum before the full rerun, not repeated on the new one], and the maintainer accepted it (`accepted_comparisons.csv`). For scale, from 5 to
    10 um the published WASP-39b reductions differ pairwise by a median of 0.46 (Eureka!, SPARTA), 0.59 (Eureka!,
    Tiberius) and 0.48 sigma (SPARTA, Tiberius), and the four published HD 209458b spectra by 0.26 to 0.57 [I, an
    outside review of the draft recipe]. Its published-grid bins at 5.5-6.2 um read 0.3 to 0.7 of an error below
    the published Eureka! spectrum: that is the record's free limb darkening against the survey's fixed values
    [M, `records/reduction_checks/baseline_miri/pilot_w39/`].
  - Every MIRI visit takes two linear terms, trace position and width, prior N(0, 0.1) each as in the
    WASP-80b files. 9 of 14 MIRI LRS transit papers use them; depths move by 3-7 ppm rms on the five visits [M, `records/reduction_checks/miri_settling/one_rule/`].
  - The spectra before the full rerun had no such terms. The baseline and 15
    of 16 public MIRI files use them and the NIRSpec recipe has none; a run on WASP-39b had decided it. Without
    the terms the 5-10 um depths move by 7 ppm rms (at most 0.08 sigma), and BIC prefers the fit without
    them in white light (by 7.5) and in 25 of 28 channels, none the other way [M, `records/reduction_checks/baseline_miri/pilot_w39/`].
  - MIRI Stage 3 gain: the gain file the jwst pipeline itself used, named in the Stage 3 file. Eureka! 1.4
    cannot take the baseline's scalar 3.1, and its own lookup returns another file (`errors_found.md`
    item 14). Depths differ by 11 ppm rms between the three gains [M, `records/reduction_checks/baseline_miri/pilot_w39/`].
  - MIRI bins are cut on the wavelength map of the pinned CRDS context. A comparison with a published
    MIRI spectrum uses the published bins carried to the same detector rows on the pinned map (the rows the
    record's older map gives them; MIRI table row "Pass-bar grid"): the two maps differ by up to 0.17 um at the
    blue end [M, `records/reduction_checks/baseline_miri/pilot_w39/`].
  - MIRI cosmic rays: the jwst jump step as released, clipping across integrations, at the baseline's
    threshold 7. The baseline (jwst 1.8.3) could only use the two-point difference, which flags 82 % of
    the trace pixels from 5 to 7 um on WASP-39b: a detector response, not cosmic rays. The change moves the
    5-10 um depths by +53 ppm in the mean and 70 ppm rms. The driver refuses a MIRI file with fewer than
    100 integrations, where jwst would fall back to two-point. Threshold 6 against 7 is 7 ppm rms [M, `records/reduction_checks/baseline_miri/pilot_w39/`; an outside review agrees].
  - MIRI groups: the first and the last are dropped. The spectra before the full rerun kept the first, as the baseline does. Dropping the first as
    well moves the 5-10 um depths by +42 ppm in the mean and 63 ppm rms under two-point; under clipping it
    is measured on WASP-39b: +10.7 ppm in the mean, 28.6 ppm rms, at most 67 ppm (0.35 errors), and the
    spectrum still passes the bar (median 0.497). A rerun of the production recipe from raw data is
    byte-identical, so that change is all from the first group [M, `records/reduction_checks/baseline_miri/pilot_w39/`]. 14 of 15 MIRI transit
    papers drop it [M]; reasons and cost: `records/reduction_checks/miri_settling/one_rule/`. The blank skies behind the sky correction drop it too.
  - A spot crossing with no published window and no published record: none at present. The three windows set
    from records (WASP-107b G395H, WASP-80b F444W and MIRI) use one rule ("Light curves"); an outside review
    found that the scatter measured in transit is inflated by the spot itself, so the threshold uses the
    out-of-transit scatter.
  - Fixed limb darkening for WASP-80b: closed. The driver uses MPS-ATLAS set 1 interpolated to the host, and
    the grid brackets WASP-80 (Teff 4100-4200 K, log g 4.6-4.7, [M/H] -0.15 to -0.10; all eight nodes on disk,
    the nearest 43 K away) [M, `records/reduction_checks/wasp80b_spot_window/ld_check.log`].
  - NGTS-2b (G395H) is compared with the record's Tiberius spectrum, since the record holds no Eureka! spectrum.
    A failed bar there can be a difference between pipelines and goes to the maintainer.
  - The draft recipe of each mode, with its sources, is made from the records listed in
    `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv`. A mode's rows are closed in the register before its first run.

- **The baseline rule (decided by the maintainer).** The NIRSpec recipe is one fully published reduction: the
  BOWIE-ALIGN Eureka! reduction of WASP-15b (Kirk et al. 2025, Zenodo 14779026), for G395H and G395M. That record
  holds the control files of Stages 1-5, the Stage 1 images, the light curves and the spectra.
  - Our pipeline first reproduces its published spectrum from its own files
    (`records/reduction_checks/baseline_w15/`).
    - First rung: the published Stage 1 images through the record's Stage 2-5 files give the published spectrum
      to +3.7 +- 10.4 ppm (NRS1) and +0.3 +- 9.6 ppm (NRS2), mean and scatter [M,
      `records/reduction_checks/baseline_w15/lsq_depths_rung0_R100.log`].
    - This needs two Stage 4 settings that the record's files do not hold: a binned clip at 3 sigma with a box
      of 5 (the files and the paper say 5 sigma), and no unbinned clip on NRS2 (its file has it on) [M,
      `mask_rule.log`, `template_differences.log`].
    - The published fits hold u2 free on NRS1 and fixed on NRS2, although the paper says it is free in all fits
      [M, `published_fit_values.log`].
    - Second rung, our Stage 1 from the raw files: our NRS2 depths are 72 to 76 ppm below the published table [M,
      `rung1_nrs2.log`]. The cause is cosmic rays that the published Stage 1 left unflagged after the transit
      (`errors_found.md` items 1 and 8). Ours still passes on NRS2: the full fit gives an offset of -60.9 ppm, a
      median of 0.31 sigma and an error ratio of 0.96 [M, `records/reduction_checks/baseline_w15/rung1_full_fit.log`]. With the cosmic-ray rule since chosen (threshold 6) and both repairs, NRS1 is
      -27.0 ppm with a median of 0.18 sigma and NRS2 is -71.1 ppm with 0.27 sigma, no bin beyond 2 sigma [M,
      least squares, `records/reduction_checks/baseline_w15/`].
  - Each setting where ours differs is then measured as one step away from it. Ours stays only where a test shows
    that the baseline's value is defective.
    - Measured [M, `records/reduction_checks/baseline_w15/setting_steps_compare.log`]: five settings change
      nothing or under 0.02 sigma (`bg_y1`, `bg_y2`, Stage 3 `p3thresh`, `box_width`, `maxiters`,
      `window_len`). Our `expand_mask` 10 is a little noisier than the baseline's 8.
    - Taken from the baseline: `expand_mask` 8, `window_len` 20, `box_width` 5, `maxiters` 10, `bg_y` 16, 16.
    - Where the record's NRS1 and NRS2 files differ, both detectors take the NRS1 value, which gives the lower
      scatter: Stage 1 `p3thresh` 3, Stage 3 `bg_deg` 0 and `p3thresh` 5.
    - Kept as ours, away from the baseline: cosmic rays at threshold 6, the two Eureka! repairs, the binned
      clip at 5 sigma and the column rule, each with its test, and longer chains (50 walkers, 6000 steps,
      2000 burned, against 1000 and 500).
  - The record's files are not always the ones behind its published products. Where they differ, the published
    product is what a test is compared with, and the difference is recorded.
  - WASP-166b (Mayo et al. 2025, Zenodo 14503925) is the G395M known answer. Its own recipe is not copied: it
    differs from the baseline in choices that do not depend on the grating.
    - Its constant-width files differ in these ways: the default jwst Stage 1 (MAST rate files of jwst 1.13.3, no
      group-level background); `window_len 1`, so no median-frame test; `p7thresh 10`; 10 columns masked by hand;
      a 3 sigma clip in a 5-point box; dynesty with 2000 live points; the orbit fixed; both limb-darkening
      coefficients free; trace position and width terms; Eureka! v0.10 [M,
      `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv`].
    - With the survey's limb darkening the offset is +30.7 ppm and the slope +23.5 +- 3.9 ppm/um (6.1 scaled errors),
      which fails the slope check; the visit is used on its assigned slope (`records/reduction_checks/ld_grids/refit_change/ld_change.log`). The split below was measured with the earlier model (Stagger at the nearest node).
    - Ours passed the three checks on single bins, with a constant offset of +35.8 ppm. About 29 ppm of it
      is the limb-darkening rule: the paper fits both coefficients, in its white-light orbit and in every
      channel, and the survey holds them at the model. About 8 ppm is in the light curves (our Stage 1
      4.8 ppm). The difference also has a slope of +21.9 +- 3.9 ppm/um: 14 ppm/um of it is the same rule
      and its posterior-median estimator (`errors_found.md` item 17), and +8.5 +- 2.4 ppm/um past 4.6 um is
      open (`records/reduction_checks/baseline_w166/offset_ladder.log`). Earlier arms: +42.1 ppm on the
      rerun at `4d06b6b` (median 0.25 sigma, error ratio 0.93) [M,
      `records/reduction_checks/rerun_4d06b6b/WASP-166b_compare.json`]; +38.5 ppm with the 7 sigma column test
      and +37.6 ppm with the full column rule [M, `records/reduction_checks/outlier_bins/column_rule.log`, arms
      `w166_m7` and `w166_m7dq`].
    - The slope of the difference is 15.8 +- 10.8 ppm/um on the rerun and 19.3 +- 10.8 ppm/um in both column
      arms [M, same files].
- **Baseline records of the other modes** [M, `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv`]:
  - PRISM (mode dropped later; the record stays as a check): Schleich et al. 2025, WASP-39b (Zenodo 17295045,
    Stages 1-6 with the fit priors);
  - NIRCam: Triantafillides et al. 2026, WASP-80b (Zenodo 25105532, control files and spectra). It holds no
    stage products, so the stage-by-stage match uses the Stage 3 and 4 files of WASP-39b F322W2 (Zenodo
    10161743) and of GJ 341b F444W (Zenodo 10572758);
  - MIRI LRS: Powell et al. 2024, WASP-39b (Zenodo 10055845, control files and the light curves of three
    pipelines);
  - NIRISS SOSS: Heinke et al. 2026, HAT-P-12b (Zenodo 19356398: exoTEDRF 2.0.0 configuration, Stage 3
    spectra, light-curve scripts and one-choice tests).
- **Pinned versions.** Every visit is reduced with Eureka! 1.4, jwst 2.0.1 and CRDS context `jwst_1535.pmap`
  [M, `extensive_methods.md` "Reduction settings and their sources"]. The papers used the versions of their date: jwst
  1.12.2 with
  pmap 1253 for HAT-P-30b, and jwst 1.12.2 with pmap 1242 for the WASP-15b Stage 1 images [M,
  `records/reduction_checks/baseline_w15/jump_flags.log`].
  - The version matters. Under a jwst 1.12.2 rerun two HAT-P-30b bins moved, 3.596 um by 3.1 sigma and 4.736 um
    by 1.0 sigma, from one hot pixel per detector that pmap 1253 leaves unflagged and pmap 1535 flags [M, the in-house HAT-P-30b check].
- A setting the baseline does not state comes from the first of these that states it: the paper on that visit,
  that paper's control file, a value on which every BOWIE-ALIGN control file agrees, the Eureka! template.
- The templates in `code/reduction_pipeline/templates/` follow this rule; "Reduction settings and their sources"
  lists the source of each setting.
- **Choices that are ours.** No paper is behind these:

  1. one ramp rule for all five MIRI visits, taken from Triantafillides et al. 2026 (WASP-80b); a paper on the visit itself
     fits an exponential on four of the five;
  2. two screens that stop a visit with an unlisted step (trace width over 8, white-light residual over 7);
     locating an event from the trace width has a paper (Alderson et al. 2023, "Tilt events"), stopping a visit
     on it has none;
  3. a floor of 20 autocorrelation times on the Rp/R* chains and the white-light orbit chains, under which a
     visit stops (the ramp, baseline, step and error-multiplier chains are reported only);
  4. masking the WASP-80b crossing in the spectral fits, where the paper fits a spot.
- The four settings on which every BOWIE-ALIGN file agrees (the Stage 2 wavelength correction, the Stage 3 window,
  the least-squares tolerance and the prior shape) are adopted from the files of the HAT-P-30b era, so they are
  not ours ("Published control files").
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
  - The paper's best model fits its Tiberius spectrum at chi-square 14.7 and its Eureka! spectrum at 45.4. The
    released tables hold 26 Tiberius bins (to 11.38 um) and 28 Eureka! bins [M,
    `records/reduction_checks/miri_red_end/published_drop.log`]. The Eureka! one "reports much smaller
    measurement uncertainties". Tiberius did not extract as far red.
  - The retrieved abundances are "highly sensitive to the wavelengths considered". The paper keeps 5-12 um, because
    it finds no data-driven reason to cut the long end.
- **Another proposed cause.** Flagg et al. (arXiv:2406.02305, sections 4-6) propose excess emission from
  circumstellar material; it is not an established cause of the drop [I, the outside SOSS and MIRI audit].
- **In the interim fit** (`wasp39b_all` on the published Eureka! spectrum to 12 um):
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
  `records/reduction_checks/miri_red_end/published_drop.log`]. So it does not come from one pipeline, and our
  in-house Eureka! reduction shows it too. The chi-square difference above comes from the error
  bars and the coverage, not from the drop being absent in Tiberius.
- **Red limits in the literature** (the outside audit): 12 um (Powell et al. 2024; WASP-17b; HD 209458b), 12.4 um (HAT-P-12b CASCADe [M,
  `arXiv:2604.01219`, data table]) and about 11.9 um (its TEATRO reduction [I]), 11.83 um
  (WASP-107b, Dyrek et al. 2024, arXiv:2311.12515, from 4.61 um [M]),
  about 10.5 um (WASP-43b) and 10 um (GJ 1214b, Gao et al. 2023, arXiv:2305.05697; a WASP-39b retrieval, Grübel
  et al. 2026, arXiv:2607.19579). There is no common limit.
  - Why the 10 um papers cut: Grübel et al. remove "any wavelengths above 10 µm", a range of large scatter and
    possible circumstellar debris [M, `arXiv:2607.19579`]. Gao et al. (section 3.2) cut it
    for uncertain background subtraction [I, as the audit quotes it; the paper exists, checked on arXiv, and was
    not re-read here].
  - Contrasts of 10-12 um minus 9-10 um, descriptive only (diagonal errors; reductions of one visit share
    photons) [I, the audit]: WASP-39b -1140 +- 255 (Eureka!), -1001 +- 226 (SPARTA), -1248 +- 342 ppm
    (Tiberius); HAT-P-12b +58 +- 147 (CASCADe), +526 +- 228 (TEATRO); HD 209458b -90 +- 65; WASP-17b -420 +- 213
    and -394 +- 193; WASP-107b -462 +- 82, -344 +- 68 and -554 +- 79.
- **The audit's proposal.** Bins wholly inside 5.0-10.0 um for every planet in the fit, with the 5-12 um spectrum
  still extracted and reported. It keeps the SO2 bands near 7.7 and 8.5 um and gives up the silicate range.
  It lists ten tests (background, aperture, ramp, groups, EMI, odd and even rows, bin origin, shadowed region,
  injection, band contrasts) to pass on all three visits before the range is extended.
- **Rule (decided by the maintainer).** MIRI LRS bins enter a fit only if they lie wholly inside 5.0-10.0 um, for
  every planet. Stage 3 still extracts the full range, but only 5-10 um is binned, fitted and reported (decided
  by the maintainer). The range is extended only for every planet at once, after the audit's ten tests pass on
  every MIRI visit.
  - What our own products show (`records/reduction_checks/baseline_miri/red_drop/`): the background's early
    ramp turns at detector row 218 (10.55 um, the shadowed region) in WASP-39b, HAT-P-12b and WASP-80b; the WASP-39b step
    starts at row 242 (10.0 um) and is in all three published reductions and ours; 10.0-10.5 um sits within 1.5 % of
    the depth in five other planets' published spectra. The cause of the WASP-39b step is not known. Ruled out so far:
    Eureka! Stage 3 and the fit (an injected step is recovered), one half of the visit; no sign of a count-level cause
    or of a feature in the Stage 1 reference files; WASP-80b shows a smaller step at the same row. The four quarters
    of the ramp show no sign that it depends on the readings used, but at +- 1600 ppm each they cannot exclude it.
  - Passing means, by the audit: injected smooth and stepped spectra come back with no step made by the
    reduction; the spectrum agrees with the published ones after one overall offset; the bins past 10 um stay
    stable under the changes the tests make; their residual noise matches the quoted errors. A poor fit of an
    atmospheric model alone is no reason to drop a wavelength range.

### Published control files

- Published control files are in hand for WASP-39b F322W2, WASP-80b F322W2, WASP-39b Stage 4 (PRISM, F322W2,
  G395H), and the BOWIE-ALIGN reductions of WASP-15b and TrES-4b.
- Later searches found G395M (WASP-166b, Zenodo 14503925), PRISM Stages 1-6 (WASP-39b, 17295045) and NIRCam
  F322W2 and F444W (WASP-80b, 25105532) [M, `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv`].
- The BOWIE-ALIGN records of HAT-P-30b, WASP-94Ab, NGTS-2b and KELT-7b are in hand. Only the HAT-P-30b record
  holds Eureka! control files.
- The BOWIE-ALIGN files are not one recipe, and every Stage 3 value of ours lies inside their range.
- The two detector files of one reduction also differ: the HAT-P-30b NRS1 and NRS2 files disagree on seven
  settings. A control file is the last saved state of one detector's run.

Decisions on the G395H recipe, made before the baseline rule (the maintainer accepted the recommendations). The
driver has since been brought to the baseline (`extensive_methods.md` "Reduction settings and their sources"): each
value below that
differed from the WASP-15b files was measured as a step, and the baseline's value was taken unless a test
showed it defective. What still differs after Eureka!'s defaults is listed in
`records/reduction_checks/baseline_w15/resolved_settings.log`:
- ours, each with its test: cosmic rays at threshold 6, `ignore_low` unset on NRS2, the NRS1 window from
  column 600, the column rule (`mad_sigma` 7 and the static-flag list), the 5 sigma clip, longer chains;
- the NRS1 file's value on both detectors, where the two files differ: Stage 1 `p3thresh` 3, Stage 3 `bg_deg` 0
  and `p3thresh` 5;
- keys that Eureka! 1.4 does not read with these settings.
Taken from the baseline in the same change, each measured earlier on HAT-P-30b
[M, `records/reduction_checks/register_set1/set1_table.log`]: the Stage 2 slit limits (`None`; no bit changes),
`ywindow` [1, 30] (0.47 errors at most), `minmu` 0.1 (8.7 and 11.4 ppm at most), and `bg_hw` 8 on NRS2 (not
measured; the HAT-P-30b file has 10).

1. The four settings on which every published file agrees are adopted from the files of the HAT-P-30b era, so
   none of them is a choice of ours:
   - the Stage 2 wavelength correction is on. It moves wavelengths by 0.012 nm at most, against bins 28-52 nm
     wide [M], so this changes no result; it is adopted to match the files;
   - the Stage 3 window ends at column 2040;
   - the least-squares tolerance is 1e-6;
   - the priors are Normal: Rp/R* N(catalogue value, 0.01), baseline offset N(1, 0.05), slope N(0, 0.01), error
     multiplier N(1.1, 1).
2. The centre of the Rp/R* prior is the catalogue value. The files use a rounded catalogue value, and the
   TrES-4b files carry the WASP-15b value (0.09 for a planet at 0.105). The pull of this prior on a channel
   depth is a few ppm [E: channel error on Rp/R* about 0.0005, prior width 0.01].
3. The chains are 50 walkers and 6000 steps with 2000 burn-in, for the white-light and channel fits: twice the
   3000 and 1000 that the HAT-P-30b paper's text gives, so that every kept Rp/R* and orbit chain is over 20
   autocorrelation times (WASP-94Ab NRS2, then read over all parameters, was 15 at 2000 kept). The paper's files
   have 5000 steps and 100 or 50 walkers; the
   WASP-15b files have 50 walkers, 1000 steps and 500 burn-in [M, `template_differences.log`].
4. Where the detector files of a reduction disagree, the templates keep the NRS1 value or the Eureka! default:
   trace mask 10 pixels then (now 8, the baseline's), saturation step on, median background, `median_thresh` 5, no
   clipping of the unbinned light curves (the paper's text names the binned ones only), least-squares start on.
   - The WASP-15b files differ in these, among others: `expand_mask` 8, a jump threshold of 15 in the NRS1 file
     only, Stage 1 `p3thresh` 5 on NRS2, and the unbinned clip on in the NRS2 file [M, `template_differences.log`].
     Each was measured as a step (`records/reduction_checks/baseline_w15/setting_steps_compare.log`), except the
     threshold of 15, which a test shows defective (`errors_found.md` item 8): the driver uses 6.
   - The cost of the unbinned clip, on HAT-P-30b: it shifts NRS2 by -12 ppm on average, moves bins by up to
     31.5 ppm (0.39 errors) and raises the white-light error multipliers from 1.59 and 1.45 to 1.69 and 1.72 [M].
5. `ignore_low` stays unset on NRS2. All six published Stage 1 files have 600 there, which holds the trace mask
   at its column-600 position over the first 600 columns, where NRS2 has light [I, from Eureka!'s
   `group_level.py`]. Setting it to 600 on NRS2 of HAT-P-30b 3838/5 moves the bins by 3.2 ppm (median) and
   13.8 ppm (0.24 errors) at most [M, `records/reduction_checks/register_set1/set1_table.log`, arm `ignlow`].
6. Each adopted setting was measured on HAT-P-30b 3838/5 before the templates changed: the base run, then one
   change at a time, each compared with the base and with the published Eureka! spectrum. The four together move
   the bins by 1.6 ppm (median) and 0.13 bin errors at most, which is the size of the chain noise (1.7 ppm) [M].
7. The G395M window ends at column 2040 too. No G395M control file was in hand then (the WASP-166b files have
   `xwindow [668,2047]`); 5.17 um falls on column 2040 and the bins end at 5.144 um, so no bin changes [I, from
   the wavelength map].
8. The six visits reduced before this were reduced again from raw data on the new templates.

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
  - **Decided by the maintainer: both repairs are on for NIRSpec.** Against the baseline they add 8 to 14 ppm of
    scatter per bin on WASP-15b, and the two largest steps are traced to those hot pixels. `reduce.py` runs them
    only where the mode's `eureka_repairs` is true in `targets.toml`: G395H and G395M. NIRCam and MIRI LRS run
    Eureka! 1.4 as released, where neither repair helps ("Where a setting comes from").
  - The reason they go together: on the misplaced gain map, the clip alone made several columns 23 to 39 % noisier.
  - What the safety rests on: `p7thresh` 60. At 10 to 20, a profile that the clip changed can make a column flip
    between two flux levels (issue 903).
- `median_thresh` stays 5. The published files have 3 and 5; with the test shipped as it is, neither value acted.
- A third defect, not repaired because the survey does not meet it: `background.fitbg` with `bg_deg` below 0 takes
  the median of masked pixels, so the background is NaN. The WASP-15b record's NRS2 Stage 3 file has `bg_deg -1`;
  the baseline driver restores the intended call. The survey driver uses `bg_deg 0` [M, `errors_found.md` item 7].
  Measured as a step, `bg_deg` 0 is the less noisy (`records/reduction_checks/baseline_w15/setting_steps_compare.log`).
- Numbers: `records/reduction_checks/outlier_bins/`.
- Every public Eureka! NIRSpec spectrum made with release 1.4 or earlier carries the gain cut, and none ran the
  outlier test. HAT-P-30b's spectrum moves by 3 to 5 ppm per bin under the repairs, so the known-answer
  comparison with the BOWIE-ALIGN Eureka! spectra still holds.

- The full list of public records is in `records/reduction_recipe_notes/public_control_files/zenodo_inventory/published_records.csv`.

### Orbit

- Each detector's white light curve is fitted alone for the mid-transit time, a/R*, inclination, Rp/R*, baseline
  and error multiplier.
  - The spectral fits of that detector then hold its mid-transit time fixed, and the planet's shared a/R* and inclination (below).
  - The white-light fit is Eureka!'s own (`white_fixed`).
  - One a/R* and one inclination per planet (decided), from one fit to the white light curves of all
    its visits and modes, MIRI included (`planet_orbit.py`, run after `white_fit.py` on every visit and before the spectral fits). The spectral fits hold these; each detector's own fit is kept beside them in `orbit.json`.
    - Each detector keeps its own radius, limb darkening (fixed, as now), baseline, ramp and error multiplier, and its own mid-transit time, because the time stamps of
      the two NIRSpec detectors differ by up to 9.3 s [M, `records/reduction_checks/shared_orbit_position_terms/`].
    - A curve's weight is 1/(sigma s beta)^2, with s its fitted error multiplier and beta its ratio of binned to white scatter over 2 to 30 minutes, at least 1. The baseline is solved exactly and the ramp rate held at the detector's own fit. Its terms add up, where Eureka! multiplies the line and the ramp: the product left out is at most 1.4 ppm of the flux (HAT-P-12b MIRI), under 0.4 elsewhere [M]. NIRISS order 2 uses the orbit
      but does not help to set it.
    - A partial transit (HD 209458b MIRI) takes the planet's orbit from the other visits; its mid-transit time still comes from outside.
    - Why, and what it does to the depths and the fits: `records/reduction_checks/shared_orbit_position_terms/one_orbit_per_planet/`.
  - Of 36 papers with both NIRSpec detectors, 17 adopt one orbit in the main reduction (Ashtari et al. 2026, arXiv:2608.28538, sec. 2.3: "using a
    simultaneous joint fit to the NRS1 and NRS2 light curves"), 10 in one of several reductions, and 9 fit each detector alone. BOWIE-ALIGN fits
    each alone in Eureka! and usually takes the weighted mean in Tiberius [P, `records/reduction_checks/shared_orbit_position_terms/`].
  - The HAT-P-30b paper tested a joint fit. Its spectra moved by 32 ppm on NRS1 and 26 ppm on NRS2 with no
    change of shape, and the free offset per group absorbs such a shift
    [I, `extensive_methods.md` "Reduction settings and their sources"].
- The visits of a planet with several share that orbit (WASP-39b, HD 189733b, HD 209458b, WASP-80b and others); before the full rerun
  each visit was fitted alone. Published practice:
  - The public control files fit each visit alone. In 10 of 12 NIRCam papers the visits share one orbit [P].
  - The Kepler-12b paper fits its two visits jointly, and Carter, May et al. 2024 fit seven light curves
    jointly.
  - The NIRCam papers of the other three: on HD 209458b Xue et al. 2024 fit i and a/R* on the white curve of
    the less noisy F322W2 visit and a mid-transit time on each visit's white curve [M, the saved text
    `arXiv:2310.03245`], and Maguire et al. 2026
    fit one orbit jointly with outside data; on HD 189733b Zhang et al. 2025 average the geometry of the two
    white-light fits; on WASP-80b Triantafillides et al. 2026 fit a broadband joint transit model [I, the PRISM
    and NIRCam audit].
- All orbits are circular. Five planets have published eccentricities (0.02 to 0.12): TOI-1130b, WASP-107b, GJ 3470b, HAT-P-26b and HAT-P-30b.
  A circular fit moves a depth by under 0.3 ppm at worst [M].
  - The literature on each of the 13 planets was checked [M, `records/reduction_checks/eccentricity/ecc.csv`].
    Eleven are circular or have only an upper limit. Bonomo et al. 2017 give upper limits for nine of them, and
    Hellier et al. 2019 and Raynard et al. 2018 adopt e = 0 for WASP-166b and NGTS-2b.
  - TOI-1130b is eccentric: e = 0.052 (Borsato et al. 2024; Korth et al. 2023 give 0.0541 +- 0.0015). Its
    JWST paper fixes the eccentricity from Borsato et al.
  - HAT-P-26b has a hint that its authors do not claim: e = 0.124 +- 0.060, 95 % limit 0.22 (Hartman et al.
    2011). Its JWST paper fixes e = 0.
  - HD 209458b: one JWST test fit gives e = 0.0112 +- 0.0028; its authors keep the circular orbit (Maguire et
    al. 2026). A circular fit of that orbit changes the depth by 0.046 ppm, and by 0.082 ppm at 3 sigma above
    it.
  - A circular fit of a noise-free eccentric transit, for every published non-zero value: the depth changes
    by at most 0.20 ppm in white light, and 0.30 ppm at HAT-P-26b's 95 % limit; a spectral bin moves against
    white light by under 0.1 ppm [M, `records/reduction_checks/eccentricity/ecc_bias.log`]. For TOI-1130b it
    is 0.013 ppm.
  - The circular fit absorbs the eccentricity into a/R* and the inclination (+3.4 % and +0.17 deg for
    TOI-1130b; +10.8 % and +0.27 deg for HAT-P-26b at e = 0.124). So for these two planets the fitted a/R* is
    not the physical one [I]. Each stays inside the white-light prior of 0.6 to 1.4 times the catalogue
    value.
  - HAT-P-11b has the largest eccentricity, e = 0.218 (Yee et al. 2018): 0.12 ppm in white light for any direction of the
    orbit, and under 0.06 ppm in a bin against white light [M, the same log].
  - So no planet gets an eccentric orbit, and the rule stays one for every planet.
  - Xue et al. 2024 fix e = 0 on HD 209458b [M, the same saved text].
- The white-light priors are ours [M, `code/reduction_pipeline/targets.toml`]: a/R* uniform over 0.6-1.4 times
  the catalogue value; inclination uniform over 75-90 deg; the mid-transit time uniform over the data span, less a
  quarter of the transit duration at each end. The period is fixed to the Archive value.
- The white-light fit fails the visit when Rp/R* is more than 30 % from the catalogue value, or when a/R* or the
  mid-transit time lies within 1 % of the prior width of a bound; the pass bar refuses a channel whose ramp rate
  r1 (median) does the same [M, `code/reduction_pipeline/white_fit.py` `PRIOR_EDGE_FRAC`, `compare.py`].

- **A visit without a complete transit.** HD 209458b MIRI 2667/51 holds the ingress and 19 % of the full transit
  (Chubb et al. 2026, arXiv:2606.00177, section 2), 28 % of the time from first to fourth contact ("Notes on single visits"). Published practice, each read in
  the paper itself:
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

- The baseline is a line in time. An exponential ramp (Eureka! `expramp`, 1 + r0 exp(-r1 t)) is added only on a
  visit whose paper fits one, listed in `targets.toml` (`ramp`, `ramp_source`), as tilt events are. It is
  never chosen from our data: a BIC choice proved fragile  in three test rounds. Every MIRI visit has one, by one rule for the mode ("Where a setting comes from").
  - NIRCam keeps this rule (decided): 9 of 12 NIRCam papers fit no ramp, HD 189733b needs one in both filters (BIC better by 99 and 35), and a ramp
    on every visit fits six of the other nine worse and widens errors by up to 1.35 times [M]. Record: `records/reduction_checks/nircam_ramp_rule/`.
  - The paper of each visit, read for this (`records/planet_selection/ramp_by_paper/ramp_by_paper.csv`), states
    an answer on 31 of the 34 visits. The compared papers fit an exponential ramp on five: HD 189733b F322W2 and
    F444W (Zhang et al. 2025), WASP-39b MIRI (Powell et al. 2024), WASP-80b MIRI (Triantafillides et al. 2026)
    and WASP-107b MIRI (Dyrek et al. 2024). HD 209458b MIRI has none: the compared 1-leaf spectrum of Chubb et al.
    2026 has a linear baseline, though its text says an exponential (`errors_found.md` item 29). Each fits
    it in every channel, with its time scale free (stated in the files of Powell and Triantafillides; [I] for
    the others, which give no prior). Other reductions hold the channel time scale at the white-light value
    (Alderson et al. 2023, WASP-39b G395H, fitting pipeline 6), so a free time scale per channel is the practice
    of the compared reductions, not of every one.
  - The three visits with no stated answer: HAT-P-1b takes no ramp (the paper's other reductions fit none);
    WASP-107b G395H takes none (the paper's TEATRO reduction fits none); HAT-P-12b MIRI takes one by the MIRI rule: Heinke et al. leave
    the MIRI fit to another paper, and Wu et al.'s uniform reanalysis of this visit fits an exponential ramp
    (`records/planet_selection/ramp_by_paper/`).
  - Where it is fitted, r0 and r1 are free in the white light and in every channel; the channels start r1 at the
    white-light median. r1 is uniform over 5-100 per day, the prior of Powell et al. 2024's WASP-39b MIRI fit file
    (Zenodo 10055845, `S5_wasp39b_transit_lrs_fitpar.epf`), the compared paper. Its upper end, 100, is also the
    most common in the public files: 5 of the 11 r1 priors in the table (Powell; Welbanks et al. 2024, WASP-107b
    MIRI 15-100; three Wu et al. files), against 150 (3), 50, 300 and 500 (Triantafillides et al. 2026, WASP-80b
    MIRI, whose 5-500 is replaced by 5-100 here).
- Each light curve has a fitted error multiplier.
  - Pipeline errors hold photon and read noise (Eureka! 1.4 adds `VAR_RNOISE` to the optimal-extraction
    variance) [M, code read], and real light curves are about 1.3 times noisier.
  - The retrieval adds no further inflation.
  - Every published BOWIE-ALIGN fit file in hand has the same multiplier free [M].
- The fits of the current driver use emcee with 50 walkers, 6000 steps and 2000 burn-in steps, for the
  white-light and the channel fits [M, `code/reduction_pipeline/targets.toml`]; every visit
  in the fit has them, except MIRI (16000 steps in the channels, 36000 in white light) and the fits that stopped under the floor, which have more (`nsteps` there).
  - This is twice the length the HAT-P-30b paper states for its white-light fit. Using it for the channels is our
    choice ("Published control files", decision 3).
  - The WASP-15b baseline files have 50 walkers, 1000 steps and 500 burn-in.
  - The published files use 50 x 1000, 40 x 2500 and 450 x 20000, so our length is inside the range in use.
  - The kept gated chain is 24-127 autocorrelation times long in the white-light fits and at least 21 in the
    channels [M, each `orbit.json` and `compare.json`]. emcee advises 50 for a trusted estimate.
  - At this length a white-light median carries sampling noise of about 0.05 sigma [E].
  - The driver refuses a fit whose Rp/R* chain, or in white light whose Rp/R*, t0, a/R* or inclination chain, is
    under 20 autocorrelation times; a fixed-orbit visit holds t0, a/R* and i, so its white light gates Rp/R*
    alone. Each gated parameter must have a chain in the samples file, or the fit is refused
    [M, `code/reduction_pipeline/reduce.py` `CHAIN_GATED`].
  - Where the floor stops a visit: a white-light fit under 20 stops the visit in `white_fit.py`; a channel of the
    science grid under 20 stops that detector's spectrum before it is written, so before the pass bar; a channel
    of the published grid under 20 stops the pass bar, on the detectors whose published bins are sampled ("Accepting a
    spectrum").
  - The ramp (r0, r1), baseline (c0, c1), tilt-step and error-multiplier chains are reported, not held to 20:
    every parameter's length is written to `orbit.json` (`per_parameter`) and to `compare.json` per channel
    (`chain_over_tau_per_channel`, for each compared group and for each detector of the science grid under
    `science_chains`), with the slowest ungated one named (`slowest_ungated`) (decided). They are not exempt
    from the sanity check: a chain whose autocorrelation time is not finite and positive (a parameter that
    never moved) stops the fit, gated or not.
  - Evidence: on WASP-39b MIRI at 6000 steps the shortest r0 and r1 chains are 12.7 and 14.5 autocorrelation
    times and the whole chain 12.5 (14 of 40 channels under 20, 13 of them set by a parameter other than r0
    and r1), while every Rp/R* chain is at least 20.2. On the 16 channels rerun at 34,000 steps (8 per grid)
    the depths were stable: they moved by at most 0.10 sigma [M, `records/reduction_checks/ramp_rule/
    miri_depth_convergence.log`]. On HD 189733b F444W (128 walkers, 40,000 kept steps) the slowest chain is c0
    (142 against 231-284 for Rp/R*, t0, a/R* and i; four walkers are stranded in c0) [M,
    `records/reduction_checks/ramp_rule/hd189_ttv_chain.log`].
  - Limitation: the depth stability is shown on full transits. On a partial transit with little baseline, a
    slow ramp through ingress can trade off against the depth, and walkers held in one ramp solution can mix well
    in Rp/R* while missing a second solution with another depth; a short ramp chain there is not shown to be
    harmless [I]. The check, if wanted, is the depth across independently started ensembles at different ramp
    rates.
  - The estimate saturates on a short chain: a chain that does not mix at all (a random walk of 200 steps) still
    scores 9.5, so the floor is twice that [M, `code/reduction_pipeline/reduce.py` `MIN_CHAIN_OVER_TAU`].
- The outlier threshold in the extraction (`p7thresh`) is 60.
  - The published files disagree: 60 in both WASP-15b reductions, 5 in TrES-4b, and 10 on 45 visits of the
    white-light set.
  - We keep 60 because it is the value of the WASP-15b reduction behind the BOWIE-ALIGN summary spectra, and of
    the official template.
  - The value 5 is not tested against 60, and no test is planned.
- The bins are at R = 100.
  - Fitting every detector column and binning the depths down gives the same depths as fitting the R = 100
    light curve, on four G395 detector spectra with fixed limb darkening: means within 1.5 ppm, no slope
    (`records/reduction_checks/r100_binning/`).
  - G395H uses the published R = 100 edges of the HAT-P-30b files.
  - G395M and NIRCam use constant R = 100, or native bins where the resolution is below 100.
  - The G395M grid has edge ratio 201/199 from 2.88 um: 58 bins to 5.144 um. Its window is columns 766-2040,
    with `ignore_low` 766 and `bg_hw` 8 (the G395H NRS1 value; also Mayo et al. 2025's value on WASP-166b) [M,
    `extensive_methods.md` "Reduction settings and their sources" "G395M (NRS1 only)"].
  - A bin that is less than half covered is dropped.
- Limb darkening is fixed, from the MPS-ATLAS set 1 stellar models (decided). The driver runs this rule, and every
  visit in the fit has it ("Results so far").
  - The grid choice is quoted as a systematic per planet, not fitted (decided by the maintainer). It is the one
    reduction choice the data accept that moves a spectrum beyond its errors, and it is largest on the cool
    hosts: Stagger or Kurucz minus MPS-ATLAS set 1 gives WASP-107b -78 (NRS2), -52 (NRS1), -46 ppm/um (SOSS),
    WASP-80b -55 (F322W2), HAT-P-12b -31 (SOSS); HAT-P-30b, a hot host, +28 [M, `records/reduction_checks/robustness/`]. On the five hosts below 4700 K the sign is shared: with those grids C/O is
    lower on all of them (table below), which matters for population claims [M]. On WASP-15b a slope moves O/H and C/O by about 0.008 sigma per ppm/um, in opposite directions,
    and S/O by at most 0.09 sigma, and the radius absorbs a flat shift [M, `records/retrieval_method_checks/ld_composition/result_full.txt`]. Rejected: fitting
    several grids (doubles a planet's GPU time) and a free slope per detector (more sampler time, and it can absorb a
    real molecular slope).
  - **Size on each finished fit** [M, `records/retrieval_method_checks/ld_grid_shift/`]. The planet's orbit and every bin are
    fitted again by least squares with the limb darkening of the other grid, and the change of depth is added to the data of the finished
    fit, whose samples are then reweighted. Shift of O/H, C/O and S/O with the other grid, in the fit's own error bars:

    | Planet | Stagger | Kurucz | Our grid, strength fitted |
    |---|---|---|---|
    | WASP-80b | +0.90, -1.86, -0.94 (new fit) | +0.50, -2.80, -1.38 (1/8) | +0.06, -0.58, -0.21 (1/2) |
    | WASP-107b | +0.40, -1.00, -0.49 (1/2) | -0.08, -1.27, -0.46 (1/2) | +0.38, -0.09, -0.13 |
    | GJ 3470b | none | -0.58, -0.73, +0.04 (1/2) | +0.18, +0.28, +0.09 |
    | WASP-39b | -0.08, -0.36, +0.06 | +0.10, +0.13, +0.01 | -0.09, -0.49, -0.02 |
    | HAT-P-12b | +0.32, -0.35, +0.30 (1/2) | +0.03, -0.26, +0.16 | -0.43, +0.79, -0.24 (1/4) |
    | HD 209458b | +0.24, -0.28, -0.13 | +0.06, +0.02, +0.04 | -0.01, -0.05, -0.17 |
    | HD 189733b | -0.20, +0.16, +0.07 | -0.12, +0.25, +0.11 | +0.02, -0.03, +0.03 |
    | WASP-166b | -0.18, -0.23, +0.07 | +0.08, +0.08, -0.04 | -0.03, +0.01, +0.03 |
    | HAT-P-30b | -0.22, +0.08, -0.19 | -0.06, -0.06, +0.07 | +0.06, +0.01, +0.09 |
    | WASP-15b | -0.02, -0.13, +0.06 | -0.00, +0.03, +0.02 | +0.00, -0.08, +0.01 |
    | WASP-96b | +0.08, +0.01, -0.01 | -0.01, +0.02, +0.01 | +0.02, +0.01, +0.01 |
    | HAT-P-1b | -0.03, -0.06, +0.02 | +0.03, -0.04, -0.04 | +0.03, +0.00, -0.03 |
    | TOI-1130b | -0.01, -0.04, +0.01 | -0.03, -0.03, -0.00 | -0.06, -0.08, -0.02 |
    | NGTS-2b | +0.01, -0.03, +0.03 | -0.02, -0.01, +0.01 | +0.06, +0.06, +0.03 |
    | HAT-P-26b | +0.01, -0.01, +0.01 | +0.02, +0.03, -0.01 | +0.00, -0.03, -0.01 |

    A fraction in brackets means that the full change leaves too few samples (under 500 effective rows or 20 % of them, or a Pareto k over 0.7). The
    shift is then that of this part of the change, scaled up. Where both can be done, full and quarter changes agree to 0.06.
    - On WASP-80b only an eighth of the change can be made (for Kurucz not even that: 356 rows), so it was fitted again in full on the Stagger depths, with everything else equal (17 GPU hours) [M,
      `results/wasp80b_stagger_fit.log`]. C/O falls by a factor of 3.2 and S/O by 2.5, O/H rises by 2.3 and Kzz by 6 (+1.02 error bars). The scaled eighth had given the same C/O, S/O and Kzz to 0.15
      (-2.00, -0.97, +0.9) but too small a rise of O/H (+0.21): along this planet's fit O/H climbs faster and faster as C/O falls, which a small step does not see. Both fits describe the spectrum equally well
      (ln Z 707.0 and 706.7, chi-square 112 and 111 for 91 bins), so the spectrum does not choose between the grids; the white light prefers ours by 4.8 in chi-square, and the Stagger node is 357 K too hot.
      The fit with our grid stays the quoted one, and the Kurucz column stays a scaled estimate.
    - The prior's lower edge (C/O 0.025) cuts the Stagger fit: 30 % of it lies below C/O 0.05, against 1 % with our grid. So its C/O depends on that edge, and the fall is at least the one given.
    - 57 % of the Stagger fit lies at T(100 bar) below 1450 K, where the chemistry's bottom is not deep enough, against 7 % with our grid. C/O and S/O are the same on both sides of that line (C/O 0.067 and
      0.062). O/H is not: above it, O/H rises only by a factor of 1.4.
    - **S/C hardly depends on the grid** [M, `results/sc_shifts.csv`], because C/O and S/O move together. The WASP-80b fit gives +0.09 dex (+0.26 error bars). By reweighting it moves by at most 0.4 error bars
      on every other planet with either grid (HAT-P-12b +0.22 dex with Stagger, GJ 3470b +0.24 with Kurucz), and by about 0.45 on WASP-80b with Kurucz, scaled from an eighth. The largest shift with the fitted strengths is
      -0.26 dex (-0.47) on HAT-P-12b, scaled from a quarter.
    - Kzz moves by at most 0.4 on every other planet. The spectra of three planets are fitted worse with either grid: ln Z falls by 6 to 8 on WASP-107b, by 5 on GJ 3470b (Kurucz only) and by 15 on WASP-80b with
      Kurucz (0.7 with Stagger). It rises by 4.6 on HAT-P-12b with Stagger.
    - The white light does not choose our grid. Summed over the planets, chi-square is 102 lower with Stagger (14 planets) and 87 higher with Kurucz
      (15, GJ 3470b alone +41). With one factor for each detector on our coefficients it is 262 lower for 41 factors: most hosts want limb darkening 5 to 30 % weaker at 3-5 um,
      GJ 3470b, HAT-P-12b and HAT-P-30b stronger. The last column is the shift with those factors.
    - Our grid was chosen before this test and stays: one grid serves every planet, and Stagger has no node near GJ 3470, WASP-80 or TOI-1130.
    - Checks [M]: the coefficients made for this equal the survey's to every digit, and so do the saved log-likelihoods (to 1e-6). An independent repeat gave the same depths (WASP-80b, HAT-P-1b: 0.01 ppm
      with Kurucz, at most 6 with Stagger) and the same shifts (four planets, to 0.06). The MIRI and HD 189733b refits hold the ramp rate, which is free in the survey: freeing it changes the
      shift of depth by at most 5 ppm on average (`results/depth_checks.log`). The Gaussian process of MIRI is left out of the refits.
  - **Uncertain reaction rates: done for WASP-39b, HD 189733b, HAT-P-1b and WASP-80b.** The other planets are not started, and these sizes are not to be applied to them. Each is quoted next to the fit's own error bar and the limb-darkening shift.
    - Method: 12 random sets of rates, the same for every planet. In each, all 595 reactions of `SNCHO_photo_network_2025.txt` change independently; 1 sigma is a factor 2 for a thermal rate (forward and reverse together) and 1.5 for
      photolysis. The final fit is reweighted to each set with exact chemistry solves, with no new sampler run. A solve that fails the convergence check counts as no fit.
    - Result, rms shift over the 12 sets in dex, with the fit's own error in brackets [M]:

      | Planet | S/C | S/O | C/O | S/H | O/H |
      |---|---|---|---|---|---|
      | WASP-39b | 0.10 (0.20) | 0.08 (0.20) | 0.03 (0.11) | 0.13 (0.15) | 0.07 (0.10) |
      | HD 189733b | 0.04 (0.37) | 0.05 (0.41) | 0.02 (0.24) | 0.04 (0.41) | 0.03 (0.23) |
      | HAT-P-1b | 0.20 (0.64) | 0.21 (0.72) | 0.03 (0.26) | 0.20 (0.58) | 0.04 (0.25) |
      | WASP-80b | 0.10 (0.36) | 0.13 (0.44) | 0.05 (0.27) | 0.11 (0.52) | 0.07 (0.34) |

    - The S/C shifts mostly differ between planets: the mean product of two planets' shifts is 0.11 of their mean square (0.03 to 0.18 at 68 % over the choice of sets) [M].
    - Weak points: only 12 sets. Two of WASP-39b's sets rest on few effective draws: about 9 and 12 summed over two rounds of solves, about 4 each in one pool. On HAT-P-1b one set gives -0.58 dex and the others 0.20 or less. On WASP-80b the largest shift, +0.24, rests on about 12 effective draws.
    - With the rates unchanged, the method returns WASP-39b's S/C to +0.03 +- 0.03 dex. Sets are counted alike, not weighted by how well they fit, because the evidences needed for that are not reliable.
    - Not covered: reactions missing from the network, errors shared between reactions or that change with temperature, the star's ultraviolet spectrum, and the ultraviolet cross sections. A photolysis rate was
      changed by one factor at every height, so how hot gas changes the absorption with wavelength and depth was not varied.
    - Record: `records/retrieval_method_checks/rate_errors/four_planets/` (scripts and result). The folder above it holds the first test, on WASP-39b alone, which the table above replaces: two of its 12 sets had too few good draws.
  - Stagger has no node within 140 K of TOI-1130 or 357 K of WASP-80, and none above [M/H] 0. MPS-ATLAS sets 1
    and 2 have a node near every host [M, `records/reduction_checks/ld_grids/`].
  - The grid is interpolated to each host (decided by the maintainer). Eureka! 1.4 calls ExoTiC-LD with no
    `interpolate_type`, so it takes the nearest node; ExoTiC-LD's own `trilinear` setting does the
    interpolation [M, `exotic_ld/ld_computation.py` of the reduction environment]. `prefetch_ld.py` builds
    the host's model with that setting and writes its intensities (1221 wavelength rows, 24 angles) as a
    file beside the Stage 4 control file. Eureka! reads it through its own route for a user model
    (`exotic_ld_grid custom`, `custom_si_grid`), and ExoTiC-LD computes each bin's coefficients from it as
    from any grid. The written model equals ExoTiC-LD's public trilinear interpolation (a driver test). The
    nearest node costs WASP-80b up to 40 ppm (0.85 bin errors) and changes the other hosts by a median of
    1.2 ppm [M, `records/reduction_checks/ld_grids/`].
  - The step refuses a bin whose centre has no model row within 0.025 um (`LD_MAX_ROW_DISTANCE_UM` in
    `ld_repairs.py`): the grid has no row between 10.02 and 20 um, and its rows are at most 0.04 um apart below
    that. It also refuses a host that the grid does not bracket: ExoTiC-LD would fall back to the nearest
    node [M, `records/reduction_checks/ld_grids/coverage.py`; driver tests].
  - The model has few wavelength rows per bin. Each row is the mean intensity of one opacity interval, 0.02 um
    wide from 3.2 to 6.4 um (Kostogryz et al. 2022, 2023). ExoTiC-LD treats the rows as
    points: with two or more inside a bin it integrates between them, and with fewer it takes the row nearest
    the bin's centre. Of the 564 science bins of the ten G395 visits, 42 hold one row and none holds zero.
    - Tested against a known answer (a Stagger node, about 200 rows a bin, averaged over the MPS-ATLAS
      intervals): the depth error is 0.04 to 4.4 ppm rms per detector and at most 3.1 ppm in the SO2 band.
      The largest bin is 19.6 ppm: HAT-P-30b at 3.29 um, one row on a hydrogen line, a grazing orbit; 0.4
      of that bin's error.
    - Two other integrations were tested: rows interpolated in wavelength, and each row held over its own
      interval. They lower the largest bin to 8 ppm, and the first is worse in the SO2 band (6.0 ppm).
    - ExoTiC-LD's integration was first kept as it is, as in every published reduction that uses it; an outside
      review first preferred the interpolated rows and agreed with that choice after the test. Superseded below.
    - ExoTiC-LD 3.2.1 also cuts each band to its first and last throughput sample and model row inside it
      (`errors_found.md` item 23): the 0.850-0.859 um SOSS science bin keeps 37.4 % of its width. Against the
      host's own model integrated exactly, that costs up to 86.7 ppm, 1.42 bin errors [E], on SOSS (WASP-107b,
      0.854 um, Ca II), and at most 0.036 on MIRI LRS.
    - The driver integrates every band whole, in every mode (`ld_repairs.py` `repair_ld_integration`). Each row
      is held over its own interval, since each is the mean intensity of one Kurucz interval (Kostogryz et al.
      2022, 2023); the throughput is linear on its whole curve and zero outside it, as in ExoTiC-LD (for G395H
      and F444W the curve is Eureka!'s polynomial extension of the file, which gives the four NRS1 bins below
      2.870 um their throughput: `errors_found.md` item 19); the integral
      is then exact. The edges are built from one known edge, 9000 A, each row the centre of its interval, so they
      fall where the spacing changes (1.0, 1.455, 1.459, 1.465, 1.6, 3.2 and 6.4 um); midpoints between rows would
      miss them by up to 50 A. Source: ours, chosen by the known-answer tests that follow.
    - Against a Stagger node averaged to the model's intervals, the worst science bin is 5.5 ppm on G395 (20.0
      shipped) and 1.66 ppm in the SO2 band (2.54 shipped, 5.52 with the rows interpolated linearly); 17.0 ppm on
      SOSS, 0.48 of a bin error [E], with 35 of 859 bins over 0.1 (61 ppm and 63 shipped); 0.8 ppm on MIRI LRS
      (1.5 shipped). It moves production bins by up to -80 ppm (WASP-107b SOSS order 1, 0.854 um) and -61 ppm
      (HAT-P-12b SOSS order 1), 18 ppm on G395H and 11 ppm on NIRCam F322W2; white light 1.25 ppm or less [M,
      `records/reduction_checks/ld_band_soss_miri/step_repair/`].
    - Limitation, stated and kept: the coarse rows themselves (0.002 um apart below 1.0 um, 0.005 um to 1.6 um).
      The SOSS remainder of about 17 ppm against Stagger is what a model on those rows can carry, and no
      integration of them removes it.
  - On WASP-15b a free second coefficient moves NRS1 by a constant 18 ppm and changes neither the slope nor the
    SO2 band (-1.9 ppm), and it raises the depth error by 6 % [M, `records/reduction_checks/baseline_w15/limb_step.log`]. Published reductions use both rules. The maintainer decided
    that both coefficients stay fixed; an outside review preferred a free u2, with moderate confidence.
  - A second outside review preferred normal priors around the model values. Tested on WASP-166b with 200
    draws a channel: fixed coefficients are unbiased when the model is right; if the star differs by what its
    white light curve prefers, depths are 10 to 19 ppm high, almost all of it a constant; a prior of width
    0.10 removes the constant and keeps the same 9 ppm rise to the red, at 7 % more scatter. Coefficients free
    in 0-1 with a posterior median read 3 to 28 ppm low. Both stay fixed [M, `records/reduction_checks/baseline_w166/ld_rule_test.log`].
  - The spectra made before this rule used the Stagger 3D grid at the nearest grid point, with the same
    quadratic law and both coefficients fixed. The stellar numbers are from the Archive composite table [M,
    `extensive_methods.md` "Reduction settings and their sources"; `register/outside_choices.csv`].
  - `minmu` is 0.1: the baseline's files leave the key out, so the code default applies. The driver had 0.2,
    the Eureka! template value, before it was brought to the baseline.
  - Its size: on HAT-P-30b, with the geometry fixed, `minmu` 0.1 against 0.2 moves the bins by a median 0.46
    sigma (NRS1) and 0.30 sigma (NRS2), in units of the Rp/R* error [M, `records/reduction_checks/audit/
    a4_summary.csv`, as computed by the outside review of the G395H and G395M recipe].
  - With the paper's orbit and `minmu` 0.10, our HAT-P-30b spectrum sits +1 and +6 ppm from the published one
    [M].
- A bin more than 5 sigma from the median of its six neighbours is listed but never dropped, because no
  published reduction drops a bin this way. The helium bin is left out of the fit for what it holds, not for its value
  ("Building the fit input").
- NIRSpec PRISM is not used (decided by the maintainer).
  - It was one visit after Kepler-12b left the sample: WASP-39b 1366/4. SOSS (0.6-2.8 um), F322W2 (2.4-4.0 um)
    and G395H (2.8-5.2 um) cover its band at higher resolution.
  - It needed a rule that no other mode needs, for the partly saturated 0.63-2.06 um range (Carter, May et al.
    2024).
  - The baseline-form test on its light curves also found that a ramp left free in every channel is not
    pinned down  by least squares. The survey's rule now fits a listed ramp
    free in every channel, as the compared reductions that fit one do ("Light curves").
  - The replica of the published PRISM reduction and the baseline-form test stay as records
    (removed; `git show 442aa4b:records/reduction_checks/baseline_prism/`). The test script's counted fallback for a batman failure is
    part of that record and runs in no survey reduction.
  - HATS-72b, WASP-6b, TOI-4010c and HAT-P-65b have only PRISM. Adding one of them means bringing the mode
    back, with its saturation rule written and reviewed first.
- Where the planet crosses a spot, the affected times are masked.
  - This cleans the light curve. It is not a spot model, and no starspot correction is applied anywhere.
  - Five visits are masked: HD 189733b F322W2, HAT-P-12b SOSS, WASP-107b G395H, WASP-80b F444W and WASP-80b MIRI. The window comes from the
    paper on that visit and is listed with its source.
  - Where the paper names a crossing but gives no window, it is set from the paper's published white-light record (WASP-107b G395H; WASP-80b
    F444W from its simultaneous F210M photometry; WASP-80b MIRI) by one window rule: the residual smoothed over 190 s above 1.5 times its
    out-of-transit scatter, one refit with those runs masked, free orbit, every run inside the transit kept.
  - HD 189733b F322W2 (1633/4) is masked as in Fu et al. 2024 and Zhang et al. 2025, at the integrations of Fu et
    al.'s analysis D, 6500-7200 counted from 0: BMJD_TDB 59820.936584-59820.953207 (23.9 min) from the MAST
    white-light table of the visit, edges halfway between integrations. Fu et al.'s Zenodo white-light curve has
    the same 10,437 integrations at the same 2.0488 s cadence [M,
    `records/reduction_checks/hd189733b_spot_window/window.log`]. The window it replaces carried analysis B's
    phases to the catalogue mid-time and held integrations 6572-7271, 72 integrations (2.5 min) late.
  - WASP-107b G395H (1224/3): Sing et al. 2024 mask a crossing shortly after mid-transit in both detectors and
    give no window. It is set from their white-light record (Zenodo 10891400) by the window rule above
    (190 s smoothing, 1.5 times the out-of-transit scatter, one refit, free orbit) where both detectors are
    above it: integrations 800-836, 0.20-0.39 h after mid-transit, BMJD_TDB 60118.457165-60118.465285 [M,
    `records/reduction_checks/wasp107b_spot_window/run.log`]. Under the earlier in-transit scatter it was
    800-843.
  - WASP-80b F444W (1185/103), from the paper's simultaneous F210M white light curve (Zenodo 24953069; same 639
    integrations as the grism, times within 0.2 s), by the same rule: integrations 321-330 (-0.35 to -0.26 h)
    and 357-450 (-0.02 to +0.86 h), BMJD_TDB 60223.553942-60223.557841 and 60223.567978-60223.604626 [M,
    `records/reduction_checks/wasp80b_spot_window/window.log`]. The second runs into egress (from +0.74 h); the
    first is 5.6 min at 38 ppm and appears with the free orbit only. The grism's own runs (391-425) sit inside.
  - WASP-80b MIRI (1177/1), from the paper's MIRI white light curve (same record), by the same rule:
    integrations 2232-2326 (-0.50 to -0.37 h) and 2690-3193 (+0.11 to +0.78 h), BMJD_TDB 59846.202213-59846.207459
    and 59846.227504-59846.255334 [M, same log]. The first matches the paper's spot near -25 deg longitude.
  - The paper (arXiv:2604.13168, Sec. 3.5) reports occulted spots just before egress. It masks them in its
    broadband fit. In its spectral fits it fits a Gaussian spot, or three spots with the fleck model in its
    Eureka! fits. It gives no times.
  - The paper says the spot's effect on the NIRCam spectrum is "a wavelength-independent offset". Our free
    offset per group absorbs such an offset. The mask still removes 58.4 min of the 127.9 min transit on F444W
    (46 %, part of egress included) and 47.6 min (37 %) on MIRI, which weakens the white-light orbit that the
    channels inherit; that effect, and masking against the paper's spot model, are not measured.
  - The paper finds the spot times from the F210M short-wave photometry, whose white light curve is in Zenodo
    24953069.
  - Bell et al. 2023 report no crossing in the WASP-80b F322W2 visit.
  - A crossing is an occulted spot, so it does not make a planet fail the spot rule in "Starspots".

- **Correlated noise.** The ratio beta is the scatter of the binned residuals times the square root of the bin
  size, over the unbinned scatter, with the median over bins of 2, 5, 10, 15, 20 and 30 minutes (the
  binning test of Pont et al. 2006, astro-ph/0608597). It is listed and changes no error. The driver does not
  compute it: `records/reduction_checks/red_noise/beta.py` is run on a visit's fitted light curves.
  - Kirk et al. 2025 and Mayo et al. 2025 inspect the binning curve and inflate nothing. Bennett et al. 2025
    (arXiv:2508.10579) inflate each channel's error by it.
  - White-light values measured: 1.67 on WASP-166b, 1.19 and 1.12 on HAT-P-30b
    (`records/reduction_checks/red_noise/white_beta.log`).
  - Science bins of the nine reduced G395 visits: a detector's median is 0.95 to 1.01, the largest bin 1.34, and
    5 of 536 bins are above their shuffled 99th percentile, as chance gives (`red_noise/channel_beta.csv`).
  - The maintainer chose to list it, with no inflation and no stop.

- **Clip of binned light curves: 5 sigma for every visit (decided by the maintainer).** The published WASP-15b
  light curves mask the points of a 3 sigma clip (box of 5), which neither the paper nor the record's files state.
  That visit's published Stage 1 flagged no cosmic rays in the baseline after the transit, and the clip moves the
  mean depth by 21 to 27 ppm there. The published HAT-P-30b light curves mask 1 point of 56,425, as 5 sigma does
  [M, `records/reduction_checks/baseline_w15/mask_rule.log`, `published_mask_counts.log`].
- **Bad detector columns: one automatic rule (decided by the maintainer).** Eureka!'s column test at its default
  (7 sigma on the scatter of each column, box of 21), plus each column that holds a pixel flagged DO_NOT_USE in
  every integration within one row of the trace, and the column on each side of it. No column is masked by hand. SOSS has the column test only.
  - On MIRI only the flagged row is masked (decided by the maintainer): its bins hold 4 to 11 rows, the rows beside row
    352 are good, and masking them moved the 6.75-7.00 um bin by up to 274 ppm (`records/reduction_checks/miri_neighbour_rows/`). The setting is `static_flag_neighbours` in `targets.toml`: 1, and 0 on MIRI.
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
- WASP-39b 1366/3 has the first event. We remove three integrations, 270-272.
  - The paper says the event affects about 3 integrations. Two of its fits, one of them with Eureka!, remove
    "the three integrations during the tilt event". Another of its Eureka! fits removes only the first.
  - The paper gives no integration number. Our white light curve drops at integration 270.
  - Integrations 271 and 272 are within the noise. The first six reductions removed only 270.
- TOI-1130b SOSS 3385/4 has the second, provisional: Barat et al. 2026 date a 'kink' in the pre-transit baseline of both
  orders to about 60546.56 MJD, likely a mirror tilt or antenna move, and either trim the integrations before it or
  detrend by common mode (their published spectrum). We fit a step at integration 217 and remove that one integration;
  the count of one is our choice, as the paper removes no integration at the kink.
  - The paper gives no integration and no time system. 217 is the integration nearest 60546.56 BMJD_TDB, the time
    exoTEDRF writes; it would be 240 in UTC. The MAST order-1 white light shows no clear step within 0.01 d
    (largest score 3.1) [M, `records/reduction_checks/TOI-1130b_checks/soss_kink.log`]. In our own fits
    the step is +123 ppm (order 1) and +112 ppm (order 2), and the largest step left scores 6.1 and 4.6, under the
    limit of 7 [M, `orbit.json`]. The choice of integration is not tested further.
- WASP-96b SOSS 2734/2 has no step. Radica et al. 2023 see a tilt event about integration 200 in the trace width
  but no discontinuity in their 25-pixel box, and a jump term is disfavoured (Delta ln Z 9.2); Radica et al. 2026
  remove it with their PCA reconstruction, which our recipe does not run [I]. The event is identified, but no paper
  finds a step in the light curve, so none is fitted.
- The step time is fixed at the first removed integration, counted from the first integration kept after every
  removal (start trim, removed integrations, spot windows), as Eureka!'s step model counts it.
  - With those integrations gone, any step time inside them gives the same model.
  - The KELT-7b paper (BOWIE-ALIGN, Eureka!) fits the step time and removes nothing.
- Two screens stop a visit that has a step nobody listed. Neither fits anything
  [M, `code/reduction_pipeline/white_fit.py`].
  - The trace-width screen has a limit of 8. The WASP-39b event scores 11.6 on NRS1 but only 3.5 on NRS2. The
    largest score on a visit with no reported event is 5.7 on G395 (WASP-166b) and 7.5 on the other modes (HD 189733b
    F444W) [M, each `orbit.json` `tilt_screen`]. The width alone therefore cannot clear a visit.
  - The white-light residual screen has a limit of 7 (decided; it was 10). The WASP-39b event scored 36.8 and 22.7
    with the step left out of the model (measured with one integration removed). With the step fitted, the largest
    score left is 4.2 and 5.1 (current products); the healthy G395 visits read 3.2 to 5.3. At 7 it stops most 800
    ppm steps and 2 of 3,200 step-free surrogates; at 10 it stopped none under 600 ppm. The false-stop rate is
    measured on G395 only.
  - A step the screen stops on, once inspected and shown to be no tilt event, is kept as the compared reduction
    kept it: `screen_cleared` in `targets.toml` lists its time, the largest score allowed and the source, and the
    screen passes only a step within its 15-integration window of that time. Used once: WASP-107b SOSS, a
    -200 ppm dip at second contact (7.5 against 7), which Krishnamurthy et al. 2026 keep and do not fit
    (`records/reduction_checks/wasp107b_soss_screen/`).
  - The field's method, which this follows: a tilt event is found by looking at the white light curve and the
    trace position and width, and a step is fitted only where one shows (Alderson et al. 2023 search a running
    median of the trace width; Ahrer et al. 2025 fit a step for a KELT-7b event that the width and position did
    not show, and fit the step's time and size). None of the papers examined uses a numeric limit. Ours stops a
    visit for a look; it never fits a step by itself. The statistic is an empirical score, not a Gaussian
    significance: under red noise it reads high (an outside review's AR(1) test: 10 % above 7 at rho 0.4, 77 %
    at rho 0.6), so a stop is a look, not a verdict.
  - The screens do not see the first and last 30 integrations, a step under about 800 ppm, or a listed
    integration that is a few integrations off [M].
  - Injected steps on the 16 white light curves of the nine reduced visits: at the earlier limit of 10 the residual
    screen stopped no visit for 400 ppm or less; at 7 it stops 0 to 32 % at 400 ppm, 88 % of all positions at 800
    ppm (50 % on TOI-1130b NRS2) and nearly every one at 1200 ppm; a step that passes moves the white depth by about
    0.3 of its size (median position) and at most 0.59 [M, `records/reduction_checks/screens/`].
  - **TOI-1130b exposure boundaries.** Its white flux jumps in level at the two exposure boundaries (BMJD
    60542.515 and 60542.600), near ingress and egress, on a -9000 ppm trend over 6 h [M,
    `records/reduction_checks/ephem_check/TOI-1130b_3385_o002/result.txt`].
    - An outside review of an earlier, superseded step search found that search blind there. On the old
      reductions, a step fitted at both gaps moved the median R = 100 depths by -104 ppm (NRS1) and -3 ppm (NRS2)
      [M, outside review]. The review calls
      it a sensitivity, not evidence of real jumps.
    - The level jumps above are from the archive's quick-look spectra. On our reductions no step is significant at
      either boundary: the largest is +62 +- 28 ppm (NRS1 white, 1.3 to 2.2 sigma). The three exposures are the
      baseline before, the transit and the baseline after, so two free steps are close to a change of depth and triple
      the depth errors (`records/reduction_checks/TOI-1130b_checks/`). No paper names an event there, so by
      the rule no step is fitted. An offset between the exposures of up to about 30 ppm (60 ppm on NRS1) cannot be
      told from depth; a part of it that changes with wavelength would tilt the spectrum.
  - No paper uses an automatic rule to stop a visit. One paper locates a known event automatically: the ExoTEP
    fit of Alderson et al. 2023 searched a running median of Eureka!'s `ydriftwidth` (the trace width) for the
    largest offset [M, `arXiv:2211.10488`, Fitting pipeline 5]. We also
    look at Eureka!'s white-light figure of every visit.

### Accepting a spectrum

- Each of our spectra is compared with a published spectrum of the same visit, after one constant per group is
  fitted.
- Every visit in the fits passes or has been accepted. Every difference, its cause and what is left: `records/reduction_checks/paper_differences/all_visits/differences.csv`.
- It passes when all four of these hold:
  1. the median absolute difference is under 0.5 sigma;
  2. under 5 % of bins lie beyond 2 sigma;
  3. the error ratio is between 0.7 and 1.4;
  4. the slope of the difference against wavelength is within 3 of its error, scaled by the scatter about the
     line, because the two reductions share their photons (`SLOPE_SIGMA_LIMIT`; at least 4 bins).
- How it is computed [M, `extensive_methods.md` "Reduction settings and their sources" "Survey reductions";
  `compare.py`]:
  - sigma is the quadrature sum of both errors, and the error ratio is the median of ours over published;
  - the offset is one weighted constant per detector;
  - Stage 4 runs a second time on the published spectrum's own bin edges, and a bin less than half covered is
    dropped;
  - those bins are fitted by least squares, with Stage 5's own orbit, limb darkening, line in time and tilt steps
    (`least_squares_fit.py`; decided). They only check a spectrum and never enter a fit. A detector with an exponential ramp keeps
    the sampler: the ramp trades with the depth, and the best fit then differs from the median of the samples by up to 1.35 errors on MIRI;
  - the science bins are always sampled. Without a ramp they are also fitted by least squares, and a spectrum is refused when
    a channel differs by more than 0.25 of its error, its error by more than 10 %, or the slope of the differences by more than
    0.25 of the slope's own error (`check_science_fit`). The published bins no longer pass through the sampler, so this is what catches a
    fault of the sampler alone;
  - a failed group makes `compare.py` exit non-zero, so the visit is marked failed.
- Every choice made for one visit either follows that visit's paper, has a traced cause, or fixes a clear error in the published record that is
  the source of a disagreement (decided).
- HD 189733b is compared with the uncorrected spectrum of Zhang et al. 2025.
- WASP-80b F322W2 is compared with the Eureka! spectrum of Triantafillides et al. 2026 (Zenodo 25105532), one
  reduction like ours. Bell et al. 2023's published spectrum averages Eureka! and tshirt (tshirt moved by 161 ppm)
  with errors inflated by their difference; the two references differ by +58 ppm on average, 77 ppm rms.
- A failed comparison stops the planet with an explicit error.
  - The cause is found with a test that reproduces the difference or shows which reduction is wrong.
  - The maintainer then decides which spectrum the planet uses.
  - A visit that fails only the slope check, with its slope assigned by tests to stated choices, is used
    (decided): WASP-166b (+23.5 +- 3.9 ppm/um, +23.1 when it was traced: 15.6 the published limb darkening and its estimator, 6.8 three
    small choices; the first two in one run on the new spectrum leave +8 +- 2.7, on the limit) and HAT-P-30b NRS2 (-36.3 +- 8.6 ppm/um: -28.7 predicted from the stellar model, MPS-ATLAS
    against the published Stagger) [M, `records/reduction_checks/ld_grids/refit_change/ld_change.log`].
- Each visit has one of four statuses, which `code/retrieval_spec_builder/comparison_status.py` prints from `compare.json` and
  `data/inhouse_reductions/accepted_comparisons.csv` (decided). The four checks and their limits are the same for all:
  - "passes";
  - "differs, known explanation": the maintainer accepted it, and a test shows that every failed check passes once the stated cause is
    taken out. Its rows say `known`, with the numbers and the record, and say so where the test was run on the light curves before the full rerun;
  - "differs, accepted, cause open": accepted though the cause is unknown or only partly explained (row `open`). HAT-P-1b NRS2 (slope, unknown), LTT 9779b NRS2 (slope, unknown), HD 209458b F444W (error ratio, a factor of about 1.17
    unknown), GJ 3470b F322W2 (slope, about half explained) and WASP-166b (slope, on the limit once the causes are out);
  - "FAILS": all else. A row names the commit of the `compare.json` it accepts, so a rerun fails until it is accepted again.
- A visit with no published spectrum is accepted when all three of these hold, after a literature search. Its
  result is marked "no published comparison".
  1. The same recipe and mode passes a known-answer test on another planet: WASP-15b (the baseline) for G395H,
     WASP-166b for G395M; for the other modes, the visits in "Reduction".
  2. A spectrum injected into that visit is recovered.
  3. The visit's light-curve checks are listed: the residual scatter, how it falls with binning, the error
     multiplier and the dropped bins.

### Changes and data left out

Left out of every fit:

- MIRI outside 5.0-10.0 um, for every planet, because WASP-39b's published spectrum drops at 10 um in all three of its reductions, for no known reason
  ("MIRI LRS past 10 um").
- NIRSpec PRISM: only WASP-39b has it, other modes cover its band at higher resolution, and its saturated part needs a rule of its own ("Light curves").
- WASP-107b G395H NRS2 (below; open).
- WASP-107b NIRISS SOSS, from the new fits on (below; decided).
- The NIRISS bin near 1.083 um, which holds a line of helium escaping from the planet ("Building the fit input").

The entries below are changes that were tested or proposed. Each says whether it is in the spectra. "Earlier spectra" are those before the full rerun, which every fit before those of 2026-12-24 used. Open means the test is not finished.

- **WASP-107b G395H NRS2.** Its slope against Sing et al. 2024 is +82 ppm/um (4.5 scaled errors). No choice their paper
  states explains it; free limb darkening in every bin removes it. It returns to the fit only with a shown cause. NRS1 of the same visit is
  used. Record: `records/reduction_checks/WASP-107b_checks/g395h_slope/`. Open.
- **WASP-107b NIRISS SOSS (1201/8).** Decided by the maintainer: reduced with the other visits, since it helps to set the planet's one orbit, and not fitted. It is the one
  whole spectrum left out because the model cannot fit it. The builder leaves it out, and the run file is rebuilt without it; its fit was launched on 2026-12-24.
  - No model tried without a star term fits it: at best chi-square 265 for 80 bins from 26 random starts, and 182 on the published spectrum (Krishnamurthy et al. 2026) [M]. It
    fits (89-93 for 86 bins) only with three changes together: free limb darkening, the brightening at third contact masked, and about 5 % of the star at another temperature [M]. So the
    star is the likely cause, not proven, and the survey uses no spot term.
  - In the best saved model NIRISS carries 382 of the misfit of 656 (177 bins). Without it the best saved model has 175 for 91 bins, still not a good fit [M]. The saved models are
    from an unfinished search led by NIRISS, so a new fit should do better [I].
  - No SO2 band is lost: NIRCam F444W covers 4.0 um and MIRI 7-9 um. The fit then covers 2.45-10 um (bin centres 2.46-9.88; 1.02-9.88 in the earlier runs), with offsets measured from NIRCam F322W2. What is lost is the water bands at
    1.02-2.43 um and most of the hold on the cloud slope [I].
  - Caveat: the composition depends on this. Over the 30 best saved models (not a posterior) O/H goes from 13 to 86 x solar and S/O from 0.60 to 0.19 x solar when NIRISS is left out [M].
  - Record: `records/retrieval_method_checks/wasp107b_niriss/`.
- **Noise shared between wavelength bins.** On HD 189733b the slope error with the shared part is 35 (F322W2) and 47
  ppm/um (F444W), against 12 and 18 quoted [M], the slow-drift part uncertain by about 2 [E]. The earlier fit's posterior reweighted to that error matrix moves C/O by
  +0.7, O/H by -0.2, S/H by -0.7 and S/O by -0.6 of its sigma and widens them by 1.2 to 1.4. That matrix added a drift and a 20 ppm term of our own.
  - Decided for the new fits: the published matrix (Holmberg & Madhusudhan 2023, section 6.3), one rule for every planet and detector. Bins i and j get C_ij = R_ij s_i s_j, with s the quoted errors and R the correlation of the
    light-curve residuals, smoothed as a + b exp(-|i-j|/L) with 1 on the diagonal. There is no matrix between detectors, orders or visits. Errors added to the fit's go on the diagonal only, except the two that all bins of a MIRI visit share
    ("Errors added to the fit's"). `shared_noise.py`
    measures R, run by hand on each visit once its comparison is done, and the spec builder writes the whole case's matrix beside its spectra. On MIRI the residuals are those left after the Gaussian process; the process's noise stays in each bin's own error and is hardly shared
    between bins. In a test on known answers the error over the quoted error falls from 1.19 to 1.08 on the ten planets
    with NIRCam or SOSS and stays 0.99 on NIRSpec. Going back to independent errors moves S/O and S/C on the final fits by at most 0.31 sigma on the twelve planets where enough samples are left (HAT-P-12b; HD 189733b S/O +0.27).
    On HD 209458b, WASP-80b and WASP-107b too few are left (88 to 212): not settled [M, `records/retrieval_method_checks/final_fit_repeats/`]. The earlier runs lack it.
    On the spectra of the full rerun, the part shared at any distance is 0.03-0.16 on NIRCam and at most 0.03 elsewhere; neighbouring bins share up to 0.30 more on NIRCam. The matrix makes a
    detector's slope error 1.01-1.56 times as large on NIRCam, 1.27-1.34 on SOSS order 1, 1.01-1.06 on NIRSpec and 1.02-1.04 on MIRI [M]. It is in the run file of every planet.
  - Record: `records/retrieval_method_checks/shared_noise/`.
- **Column errors on NIRCam.** Each detector column's depth is off by about 0.4 % of the depth, from the pixels' response and not
  from the planet. In an R = 100 bin this is 3 to 27 ppm of independent error that the quoted errors lack (medians 4 on GJ 3470b to 21 on
  WASP-80b F322W2). Alone it moves HD 189733b's abundances by at most 0.18 sigma and widens them by 13-23 %. Record: `records/retrieval_method_checks/shared_noise/column_excess/`.
  Adopted: the new fits use it; the earlier runs lack it.
- **Row-by-row 1/f noise on NIRCam.** In the spectra since the full rerun; the earlier ones have no such step. On HD 189733b F444W a row median lowers
  the bootstrap error of the offset from 26 to 22 ppm, of the slope from 34 to 31 ppm/um and of the SO2 band from 18 to 16
  ppm, and leaves that of the CO2 band at 10 ppm [M]; on HD 209458b F444W the slope error falls from 32 to 26 ppm/um. That is quoted as 9-17 % on the two visits. It takes no transit
  signal on either; Eureka!'s own version failed the injection test. The driver does it by default (`nircam_rows.py`, `stage3_revision` 2), and the
  spec builder stops a full rerun that lacks it ("Building the fit input").
- **SOSS background, two scales.** The earlier spectra scale the background model once per visit, before its step in brightness. Since the full rerun: one scale on each side of the step, at the group and the
  integration level (exoTEDRF 2.0.0 `BackgroundStep: differential: True`, its default boxes: columns 350-550, rows 230-250, and columns 715-750, rows 235-250), as 14 of the 21 SUBSTRIP256 papers that state a method do. WASP-166b
  (SUBSTRIP96) keeps one scale: starlight fills the area past the step, and exoTEDRF refuses two there. It changes no bin by more than 0.33 of its error on the two visits run both ways. Record: `records/reduction_checks/soss_two_part_background/`.
- **Neighbouring stars on SOSS.** A star whose dispersed trace falls in the extraction box adds light that makes the transit look shallower. In the spectra since the full rerun, by one rule for every
  visit: each Gaia DR3 star that can reach the box is modelled as the target's own trace, moved and scaled by a PHOENIX flux ratio (after Holmberg & Madhusudhan 2023, arXiv:2306.04676), its place and
  brightness are fitted in the deep frame, and its light is subtracted, before the 1/f step, where it could move any fitted parameter by more than 0.25 sigma. That is WASP-39b (up to about 200 ppm) and WASP-96b (up to about 105 ppm). TOI-1130b's stars
  move no parameter by more than 0.08 sigma, and those of WASP-166b, WASP-107b and HAT-P-12b change no bin by more than 4 ppm, so they are left. Code: `soss_field_stars.py`; settings: `field_stars` below. Record: `records/reduction_checks/soss_field_stars/`.
- **Wider MIRI errors.** Single detector rows drift slowly and the light-curve fit absorbs the drift, so the quoted bin
  errors are too small by about 1.1 (HAT-P-12b), 1.2 (HD 209458b and WASP-39b), 1.7-1.8 (WASP-80b) and 1.7-1.8 (WASP-107b)
  [M, ramp rate free, two codes], more below 7.5 um than above. One published Gaussian process setup for all five visits
  brings them to 0.8-1.1 when averaged over small shifts of the bin edges [M]. In the spectra since the full rerun, with the same settings on all five: a Matern-3/2 process on time in
  each light curve, ln variance -22 to -8 and ln length in days -8 to 0 (Triantafillides et al. 2026, Zenodo 25105532). About 5 of 14 MIRI LRS transit papers use a process. The earlier spectra lack it, and the factors above are theirs. Record: `records/reduction_checks/miri_neighbour_rows/`.
- **Sky light under the MIRI trace.** The sky under the trace is about 1 % brighter than in the side columns, so the
  depths are too small: by 40 ppm at 5-6 um to 279 at 9-10 um on WASP-39b, up to 164 on HAT-P-12b, 51 on WASP-107b and
  39 on WASP-80b; on HD 209458b they are 9 to 26 too large (predictions of the adopted fit) [M]. The correction ("Errors added to the
  fit's") is in the code and in all five spectra; the earlier runs lack it. Record: `records/reduction_checks/miri_sky_shape/`.
- **Gas overlap in the spectrum code.** Every run started before vulcan-forward 0.42.0 used a mixing step that loses opacity where
  gases overlap, 3 to 8 ppm on average and up to 77 ppm in one bin [M]. A finished run is corrected by reweighting its rows and is
  fitted again only if it fails the rule: at least 500 effective rows and 20 % of what they had before, a Pareto k of at most 0.7,
  and no shift above 1 sigma. Record: `records/retrieval_method_checks/reweighting/`.
- **SOSS wavelengths.** The wavelength correction had the wrong sign in the first SOSS spectra ("Reduction settings and their sources"). The spectra are
  corrected; finished fits are corrected by the same reweighting as for the gas overlap.
- **MIRI: first and last groups, RSCD step, extraction window and 390 Hz signal.** In the spectra since the full rerun: the first and last groups are dropped, the RSCD step is off,
  the half-width stays 5 rows, no outlier cleaning is added, and a spot crossing is masked only where the visit's paper reports one. The earlier spectra keep the first group.
  - Why the first group is dropped: 14 of 15 MIRI transit papers drop it (Bouwman et al. 2023 keep it), the first groups after a reset do not rise in a straight line, and Welbanks et al. 2024 and Chubb et al. 2026 got
    their best fits without the first and last. The STScI and Eureka! defaults keep it, so this is a deliberate choice. Cost: errors 16 % larger on HD 209458b, 4 % or less on the others [M].
  - The 390 Hz signal is removed (decided), by jwst's `emicorr` step with its `joint` algorithm, which STScI's settings for MIRI time series also run; the earlier spectra keep it. Eureka!'s own `remove_390hz` does the same job
    and stays off, since only one of the two may run. 7 of 14 papers remove the signal, most of them with `emicorr`; of those that say, only Bouwman et al. 2023 leave it. It changes the depth of a 0.5 um band by 3 ppm at most on all five visits [M, `records/reduction_checks/miri_settling/emi_step.log`]. Record: `records/reduction_checks/miri_settling/one_rule/`.
- **NIRSpec NRS1 depth and the readings used.** All groups are kept and nothing is corrected (decided); the effect is stated as an uncertainty. The first half of the groups gives deeper NRS1 transits than the second, by 168 +- 14 ppm (0.8 %)
  on WASP-107b (groups 1-10 against 11-20) and 101 +- 18 ppm (0.7 %) on HAT-P-1b; all groups together lie halfway on WASP-107b. NRS2 has no mean difference on either planet, but a tilt [M]; that does not make its depth right (below). The likely cause is given below, no paper found
  corrects it, and the one independent test that can tell (NIRCam F444W on WASP-107b) favours the full ramp on NRS2; on NRS1 no test can tell. G395M loses light the same way (below).
  - **WASP-39b shows it too** (published visit, groups 1-35 against 36-70): 101 +- 26 ppm deeper in the first half, 0.5 % of the depth. The marks were set beforehand. The two halves are centred 30 s apart in time, which the fit includes; without that
    term the difference is 126 +- 29 ppm (up to +- 54 with noise shared over time) [M]. A blind repeat with other code found 112 ppm, and 88 with the time term.
  - **Its size against brightness is not settled.** In units of the line (1.2 % of the depth per 1e5 electrons per column and integration), the growth of the difference with the light in a column is 0.91 +- 0.59 on WASP-39b, 1.37 +- 0.69 on HAT-P-1b
    and 0.73 +- 0.37 on WASP-107b: together 0.88 +- 0.29. That excludes no growth at 3.1 sigma but not half the line (1.3 sigma), and without the two faintest bins of each planet it is 0.36 +- 0.47 [M].
    This compares the two halves only. It does not say which half has the right depth, so no correction follows from it.
  - A constant shift goes into the detector's free offset. On the final fits, if half of the effect held and were corrected, HAT-P-1b would move by -0.46 dex in S/C (-0.72 sigma), -0.74 sigma in S/O, -0.27 in C/O and +0.43 in O/H (728 of 1,314 samples left).
    WASP-39b would move by -0.29 sigma in S/C and -0.50 in S/O, and at three quarters of the effect by -0.44 and -0.78 (657 of 1,713 left). At full size too few samples are left on both (149 and 245): not settled.
    Four of the six other planets move by at most 0.26 sigma at full size and NGTS-2b by 0.24; WASP-15b (0.16 at half) is not settled at full size [M, `records/retrieval_method_checks/final_fit_repeats/`].
    These shifts are for the line. The row test below excludes the line as the cause, so they are not the best estimate of the error. That the depth at no charge is the right one was an assumption. The two causes tried on the raw ramps would put the true depth 0.1 to 0.4 % below the measured one. Each holds only if it is the cause, and the single reading pairs are too noisy to show whether the difference grows with the light in a column (under 2 sigma), so they do not test the full size. Stated as a caveat for HAT-P-1b.
  - **Row by row the counts depend on the charge collected** (WASP-107b and HAT-P-1b; marks set beforehand). At the trace's centre the first half reads 2 to 6 % deeper; in the rows beside it, 0.5 to 6 % shallower. A loss set by the charge collected, mostly charge moving from
    the centre to its neighbours, predicts this from the light outside transit with nothing fitted: chi-square 33.5 for 18 gaps (p = 0.014, short of the 0.05 set for a clean pass; 28.0 and p = 0.06 in a blind repeat that left out four bad pixels, chosen after seeing the data). Early counts that go missing whatever the star does give 6,254.
    The line gives 1,402 (tied to the pixel's charge) and 2,257 (tied to the column's light), both for 17 [M]. Summed over the rows, the first two cannot be told apart.
    Moving charge cancels once the rows are summed, so it is not what shifts our spectra.
  - **Summed over the box, light is still short at low charge, on both detectors.** With the trace summed in each reading at half-widths of 2.5 to 8.5 rows, the gap stays at 0.7 to 0.8 % on both planets (7 and 3.3 sigma at 8.5 rows), and outside transit the first reading pair is 1.3 to 1.5 % below the last ones on NRS1 and 0.7 to 0.8 % on NRS2.
    Between columns of different brightness the shortfall follows the charge, not the reading number: exponent 0.95 +- 0.08 on NRS1 and 1.05 +- 0.08 on NRS2 (1 is charge, 0 time; on NRS1's columns above 1000 alone it is 1.3 to 1.55). If the counts depend on light x time only, this predicts the gap: strength 1.03 to 1.25 +- 0.11 to 0.16 over the widths and smoothings, 1 expected (marks set beforehand: 0.7 to 1.3). It also predicts almost none on NRS2, as measured.
    Counts missing whatever the star does give a gap 1.5 times too small (3 sigma). Two blind repeats with other code agree [M]. The cause is not known; it is a tenth to a fifth of the linearity correction, so a leftover of that step fits [I].
    Under this law our depths are too deep by 0.28 % (WASP-107b), 0.48 % (HAT-P-1b) and 0.45 % (WASP-39b) on NRS1 and by 0.37 and 0.41 % (WASP-107b, HAT-P-1b) on NRS2, each +- 15 %. It is most at the blue end of NRS1 and least at the red end of NRS2. The pipeline's own weights give the same as a plain sum.
    WASP-39b's NIRCam spectrum cannot test it: the overlap with NRS2 is too short (+- 80 ppm).
    On the final fits, both detectors corrected (WASP-107b: NRS1, the only one it uses): HAT-P-1b -0.21 dex in S/C (-0.33 sigma; 366 effective samples with 608 new chemistry solves, 500 needed: not settled; -0.27 from the finished run's rows alone); WASP-107b -0.96 sigma in S/O and -1.33 in C/O (74 of 1,179: not settled); WASP-39b, with NRS2's loss taken from the other two, -0.02 to -0.08 dex in S/C and -0.25 to -0.68 sigma in S/O (893 or more of 1,713) [M].
    The other nine planets on this grating are not measured. With the mean loss of the three, S/C moves by at most 0.23 sigma and O/H by at most 0.54 (HAT-P-30b both) [E].
  - **G395M loses light the same way; NIRCam gains it** (HAT-P-12b and WASP-166b; WASP-107b F322W2 and F444W, WASP-80b F444W; HD 209458b as a check). Marks set beforehand; a blind repeat with other code gives the same depth errors within 0.1 % of the depth.
    One curve of rate against charge fits the four NRS1 sets of both gratings, within 0.2 % of the rate. Fitted to the two G395H visits alone, it predicts G395M's first reading pair (-1.49 % against -1.39 % seen on HAT-P-12b, -0.33 against -0.35 on WASP-166b). So G395M's depths are too deep by about 0.44 % (HAT-P-12b) and 0.6 % (WASP-166b) [M for the ramp, E for the depth].
    HAT-P-12b's own early-late gap has the right sign (+0.93 +- 0.18 % of the depth, +0.56 +- 0.34 in the repeat, 0.4 predicted) but is too noisy to measure the size. The loss follows the detector and its charge, not the target or grating, as an error in the shared linearity file would; that is not proven.
    On NIRCam the first pairs are 0.4 to 1.2 % too bright, so depths are too shallow: about 0.2 %, between 0.1 and 0.4 %. The excess follows neither charge nor time alone (exponent 0.25 to 0.8) and differs between visits at equal charge, so it is not a linearity error. No early-late gap is seen (errors 0.4 to 0.7 % of the depth).
    On the final fits, every mode corrected (NIRCam at 0.55 of the charge law, 0.25 to 1 tried; NIRISS and MIRI unchanged) [E]: HAT-P-12b -0.51 sigma in S/O and -1.32 in C/O (54 of 1,369 samples: not settled); WASP-166b -0.41 in C/O; HD 209458b and HD 189733b +0.90 in C/O each (353 of 1,463 and 406 of 1,950: not settled; +0.39 and +0.41 at the low end);
    WASP-80b +0.26 in C/O; GJ 3470b at most 0.07 in any ratio. S/C moves by at most 0.16 sigma on these six. WASP-39b and WASP-107b change little from NIRSpec alone. C/O falls on most NIRSpec planets and rises on NIRCam ones, so correcting one mode alone would skew the comparison. HD 189733b and GJ 3470b have no measured curve and take the mean of the others.
    We do not correct the spectra: the effect is stated as an uncertainty, with its size on each planet (decided; "Limitations to state in the paper").
  - Record: `records/reduction_checks/unexplained_features/nirspec_ramp/`, the rows in its `row_test/`, the sums and the charge test in `sum_test/`, G395M and NIRCam in `mode_test/`, HAT-P-1b's new solves in `new_solves/`.
- **NIRCam F322W2: jumps where the amplifiers meet.** At 2.893 um a jump is seen on WASP-39b and WASP-107b, not on HD 189733b and HD 209458b, and unclear on GJ 3470b. WASP-80b's comes from its low bins at 2.45-2.58 um: without them it is +2 +- 28 ppm (`records/reduction_checks/unexplained_features/nircam_blue/`). At 3.391 um only WASP-107b has a clear one [M]. The
  cause is not known. Proposed: a caveat for these planets, with no mask and no jump term. Taking the jump out moves GJ 3470b on its final fit by +0.47 sigma in S/O and +0.38 in S/C (jumps of 32 and -23 ppm), or +0.58 and +0.48 with the jumps that fit measures (40 and -28 ppm, each +- 23).
  It moves HD 189733b by at most 0.23 sigma. On WASP-80b half of its jump moves S/C by +0.48 sigma, and the full one is not settled (107 of 1,340 samples left) [M, `records/retrieval_method_checks/final_fit_repeats/`]. A noise step
  per amplifier on every raw reading, tried on WASP-107b, moves the 2.893 um jump by -2 +- 6 ppm, so the noise steps stay as they are [M]. Record: `records/reduction_checks/mode_and_detector_agreement/`.
- **Free or drifting limb darkening.** Uniform rules were tested on WASP-80b and WASP-107b against limits set beforehand,
  and none passed. The fixed values are probably slightly off for cool hosts: 0.2-0.45 sigma in C/O and O/H [E]. Record:
  `records/reduction_checks/ld_drift_rule/`. Settled: fixed.
- **Tuning for one planet.** Some papers mask, detrend or model a drift or a spot by hand for their planet. Here such a
  step enters only by a rule that holds for every visit ("Light curves", "Tilt events"). Settled.

### Errors added to the fit's

Errors that a light-curve fit cannot see are added in quadrature to each bin by `extra_errors.py`, which writes
`<mode>_<DET>_R100_total_err.csv` beside the science spectrum. The spec builder reads that file for NIRCam and MIRI, and refuses
a planet that lacks it. Each bin has a lower and an upper error there; the fit uses their mean. The NIRCam and the MIRI sky error came first, decided for all 11 NIRCam and all five MIRI visits. All 15 run files read
both where they apply, with the spectra of the full rerun. The MIRI count error was adopted later, for all five MIRI planets. The run files of HD 209458b, WASP-80b and WASP-107b hold it,
and all three have been fitted again with it. Those of WASP-39b and HAT-P-12b do not. The fits of WASP-39b and HAT-P-12b pass the reweighting check (no parameter moves by more than 0.08 sigma). Of the earlier runs, only those of HD 189733b and GJ 3470b had the NIRCam error and none had the MIRI one.

- **NIRCam:** 0.39 % of the depth over the square root of the bin's detector columns, from the scatter between columns ("Changes and data left
  out"). Measured again on the spectra with the row-by-row noise step it is the same (0.400 +- 0.011 % on the four HD spectra, 0.389 +- 0.010 % on all 11 visits). A direct estimate on WASP-80b F322W2 gives 14.5 ppm against the 21 applied [M, an outside review].
- **MIRI sky** (`miri_sky.py`, subtracted in Stage 3; `stage3_revision` 3). This correction is our own: no MIRI paper on our planets makes it (`records/reduction_checks/miri_sky_shape/`). Per pixel, the sky under the trace over the mean of the two side
  regions, less 1, is measured on 26 blank-sky exposures (`data/miri_blank_skies/`), reduced with the visits' own Stage 1 settings. A line in 1/groups through the blanks within a factor 2 of
  the visit's groups gives the excess at its own ramp length, and that times each integration's background is subtracted.
  - Error added: the prediction error of that line, and 15 % of the correction for its scale, in quadrature. At 5-10 um it raises a
    bin's error by a median of 0.3 % (HD 209458b) to 2.0 % (WASP-39b), and by at most 8.5 % (one WASP-107b bin) [M].
  - Limits: this error is mostly shared between bins but is treated as independent, so WASP-39b's MIRI slope error is about 13 % too
    small [E]. A few percent of the side regions' level is star light, so the correction is too large by that share of itself, inside its
    error. How the excess settles under a bright star is not measured. About 24 short background exposures in the archive are not used.

- **MIRI counts that depend on brightness** (`records/reduction_checks/miri_count_rate/`). A row's counts do not follow its light exactly, for two reasons, so a transit reads too shallow by an amount that changes
  with wavelength. Both sizes come from starlight alone, never from a transit, and one rule holds for every visit:
  - *After a reset*, the charge a row held at the end of the last integration, D, adds E_j(D) DN to reading step j. A depth d then changes by -d sum(c_j E_j (1 - dlnE_j/dlnD)) / R, with R the row's rate and c_j the weight of
    step j in the fitted slope (stcal's |reading - middle|^10). E_j is one curve per step, measured outside transit on WASP-107b, WASP-80b, WASP-39b and HAT-P-12b.
  - *At a high count rate* a row loses 1.3 % of its counts per 20,000 DN per reading, so d changes by -d k R with k = 6.5e-7, the mean of two separate fits (7.0e-7 and 6.2e-7) to 13 exposures of nine calibration stars.
  - Neither is corrected. For each visit the two changes, s and r over its bins, enter the error matrix at full size as s s^T + r r^T: two shifts that all bins share, each of unknown strength with its measured size as one sigma.
    `extra_errors.py` writes them to `<mode>_<DET>_R100_shared_err.csv`, and the spec builder adds them off the diagonal too.
  - Size at 5.1, 7.4 and 9.9 um, ppm [M]: after a reset HD 209458b 51, 38, -16; WASP-80b 105, 76, -61; WASP-107b 65, 52, -37; WASP-39b 47, 9, -42; HAT-P-12b 30, 23, -21. Count rate HD 209458b 222, 68, 19; WASP-80b 74, 24, 7;
    WASP-107b 39, 13, 3; at most 9 on the other two.
  - Why not corrected: the loss at a high rate is known to about 40 % and its form is open (a power of the rate between 0.75 and 2.5 fits as well), and no paper makes either correction, so the spectra stay comparable to published
    ones. With the terms in, each fit sets the strength from its own data. An outside review would rather correct the depths and add the calibration's error; the shift that makes is given beside each fit.

### Building the fit input

- Each visit and detector is its own offset group. The fit integrates over a shift of +-600 ppm per group, with
  the bluest group as the reference. WASP-107b's MIRI shift, -527 [-575, -463] ppm, reaches the limit; no other does. With +-1200 ppm it is -550 [-624, -475], O/H moves by -0.30 of its width
  and the mineral by +0.25, the rest by at most 0.09, and the other 14 fits stay as they are [M, `records/retrieval_method_checks/reweighting/results/offset_limits.log`].
- Where two modes overlap, the one with smaller errors over the overlap is kept and the other is cut there. We
  do not keep both, because mode-to-mode offsets can depend on wavelength. The maintainer decided the two rules
  below: the error per unit wavelength picks the winner, and a partly overlapping bin of the loser is cut whole.
  - Two bins overlap when they share wavelength, by their edges. Bins that only touch do not overlap.
  - A pair of modes has one winner. Its error is the median of sigma times the square root of the bin width,
    over its bins that overlap the other mode, pooled over the mode's visits. This is the error per unit
    wavelength, so a mode is not favoured for having wider bins.
  - Every bin of the loser that overlaps a bin of the winner is cut, also when the overlap is partial. A bin
    in a gap of the winner's coverage stays.
  - This choice of error changes a winner: on the published WASP-39b spectra NRS2 wins its overlap with MIRI
    (27 against 53 in these units), while MIRI has the smaller error per bin (106 against 122 ppm) [I, from an
    outside review, not re-measured].
  - A product left with one bin is refused, because the retrieval reads two or more.
- An in-house spectrum enters a case only when its `compare.json` lists it as a science file, records a passed
  comparison (or each failed check has a row of `data/inhouse_reductions/accepted_comparisons.csv` naming the commit of
  that same `compare.json`), and records the reduction driver's current Stage 1-3 revision, or an older one the mode still
  holds in use (`held_stage3_revisions` in `targets.toml`: NIRCam 1, SOSS 2, MIRI 3, those of the spectra before the full rerun). If not, the case is refused
  by name, none of its files is written, and the builder exits non-zero.
- Building every case sets up a full rerun of the survey. It stops before writing anything, and names the visits, when a
  spectrum is not at its mode's current revision. Cases built by name may use the held ones.
- A case is also refused when a file it would write is a published reference of the pass bar (`targets.toml`).
- A case with a Mie cloud keeps it only when a MIRI bin is fitted.
- The blue edge is 1.02 um for every fit. An edge at 1.6 um would lose the 1.15 and 1.4 um water bands and the
  haze slope.
- Every spectrum is ours, at R = 100, or on the baseline paper's bins for MIRI LRS.
  - A common grid is used for plots only.
- A published file that one of our spectra replaces moves to `superseded_published/` in its data folder. No spec
  points to one.
- An outlier bin is listed in the spec header and never dropped (the maintainer decided). The builder lists a
  bin more than 5 of its errors from the median of its six neighbours.
- The bin that holds the metastable helium triplet (He I, 1.0833 um in vacuum) is left out of every fit (the
  maintainer decided). Gas escaping from the planet makes this line, and the model has no such gas.
  - On our R = 100 grid it is the NIRISS bin at 1.0806-1.0914 um. It touches the six planets with NIRISS data: WASP-39b,
    WASP-96b, WASP-166b, TOI-1130b, HAT-P-12b and WASP-107b, whose whole NIRISS spectrum leaves the new fit ("Changes and data left out"). The builder leaves it out and says so in the spec header.
    The reduced spectra and the pass bar keep it.
  - Size: the bin sits 7.1 of its errors above the fit on WASP-107b and at most 2.5 on the others. Without it no parameter of
    the others moves by more than 0.14 sigma (`records/retrieval_method_checks/reweighting/scripts/helium.py`) [M].
  - Published fits differ, and most of the ones checked do not say. Two leave it out: HAT-P-18b (Fu et al. 2022, Figure 4:
    "The escaping helium part of the spectrum was excluded and modeled separately") and WASP-107b on the visit we reduce
    (Krishnamurthy et al. 2026, section 2.6: "We removed the wavelengths and flux corresponding to the helium lines when
    running the retrievals"). One keeps it: HAT-P-18b again (Fournier-Tondreau et al. 2023, section 4.3: "We verified that
    removing this data point does not alter the retrieval results"). No statement was found for WASP-39b (Feinstein et al.
    2023), WASP-96b (Radica et al. 2023; Taylor et al. 2023), WASP-52b (Fournier-Tondreau et al. 2024) or LTT 9779b (Radica et
    al. 2024) [M, the papers' texts].
- Host parameters are from the Archive composite table.
  - Two exceptions: TrES-4b and HAT-P-11b. TrES-4b takes a star radius of 1.81 R_Sun and not the composite's 1.66 (`STAR_RADII` in `planets.py`). 1.81 is the radius of Sozzetti
    et al. 2015 that Bonomo et al. 2017 use with the mass we take (0.498 MJ, star 1.45 M_Sun), and the one of the JWST paper (Meech et al. 2025).
    1.66 +- 0.19 is from Stassun et al. (2017 and 2019), and Stassun et al. 2017 put the star at 1.08 M_Sun and the planet at 0.780 MJ.
  - Its size: the gravity that the transit and the star's velocity give with no star radius (Southworth et al. 2007) is 376 cm/s2. The run gets 475 with
    1.66, 3.6 sigma of its mass prior too high, and 399 with 1.81 [M]. For the 15 planets the same ratio is 0.89 to 1.06, at most 3.0 sigma of the
    mass prior (HD 209458b, 6 % low, whose prior is 2.1 % wide), so they keep the composite radius [M]. It moves no abundance of theirs by more than 0.35 of its width, and
    HD 209458b's by at most 0.17 [M].
  - HAT-P-11b takes 0.76 R_Sun and not the composite's 0.683 (Yee et al. 2018). 0.76 +- 0.01 is the radius of Basilicata et al. 2024, the paper of the mass
    we take (0.0787 MJ, star 0.86 M_Sun), and the one in the retrieval of the JWST paper (Alderson et al. 2026).
  - Its size: the run gets 1300 cm/s2 with 0.683 and 1050 with 0.76. The transit and the star's velocity give 1063 with the orbit of Basilicata et al.
    (e = 0.258), and 1024, 927 and 1077 with those of Yee et al. 2018, An et al. 2025 and Knutson et al. 2014. The orbits of Bakos et al. 2010 and Bourrier
    et al. 2023, whose closest approach points elsewhere, give 1370 and 1546 [M]. Our a/R* of 16.64 comes from a circular fit, so it is first multiplied by
    sqrt(1 - e^2) / (1 + e sin w), w being the argument of periastron of the star's orbit. The choice was made before any fit of this planet.
- The planet mass and a/R* are the single most precise Archive measurement.
  - That a/R* sets Teq, the irradiation and the stellar flux in the fit.
  - HAT-P-11b's distance is the exception, for future fits: 0.0526 AU (`ORBIT_DISTANCES` in `planets.py`), from Kepler's third law with the period
    (4.888 days) and the composite's star mass (0.811 M_Sun). The most precise a/R* (16.72, the Kepler DR24 table) comes from a circular fit and this
    orbit is eccentric; times 0.76 R_Sun it gives 0.0591 AU. The finished fit used 0.0591 AU, so it had 0.79 of the right stellar flux and a Teq of 805 K
    in place of 853 K, which sets its temperature prior. It was not repeated, and its input files in vulcan-retrieval are kept as it used them: run
    `build_survey.py hatp11b` before a new fit [M].
  - The white-light a/R* is used only inside the reduction.

### Results so far

- Of the first ten G395 visits through the driver at Stage 1-3 revision 4 with the MPS-ATLAS limb darkening, nine
  are accepted: seven pass the bar, and WASP-166b (G395M) and HAT-P-30b NRS2 fail only the slope check, each slope
  assigned to stated choices and accepted (`data/inhouse_reductions/accepted_comparisons.csv`). WASP-94Ab, out
  of the sample, stopped at the chain floor [M, each `data/inhouse_reductions/<Planet>/compare.json`].
- NIRCam visits accepted with a failed check (each reason in `accepted_comparisons.csv`): WASP-80b F322W2 (slope 6.3 scaled errors against the paper's Eureka! table; 0.3 with their limb darkening),
  HD 189733b F322W2 (median 0.84 sigma, slope 6.6 scaled errors; running the SPARTA pipeline of Zhang et al. 2025 reproduces their slope; ours minus Fu
  et al. 2024 passes), GJ 3470b F322W2 and F444W (their Kurucz limb darkening, which on F322W2 explains only about half: +36 of +74 ppm/um has no single
  cause), WASP-107b F322W2 (their limb darkening and quadratic trend) and HD 209458b F322W2 (error ratio 0.62; the row-by-row noise step lowers our errors by 13 %).
  HD 209458b F444W (error ratio 0.58) is accepted with the cause unknown. WASP-80b F444W and HD 189733b F444W pass since the full rerun [M, `accepted_comparisons.csv`;
  `records/reduction_checks/WASP-80b_checks/`, `records/reduction_checks/HD189733b_checks/f322w2_slope/`].
- The WASP-15b baseline passes on both detectors from raw data ("Where a setting comes from").
- TOI-1130b passes only against the published errors times the paper's own inflation of 1.38 (medians 0.39 and
  0.49 sigma). WASP-96b passes against the paper's own Eureka! reduction (medians 0.10 and 0.11 sigma), not its
  exoTEDRF table; the weighted offsets against that reduction are +91 ppm (NRS1) and +119 ppm (NRS2), absorbed
  by the free offset [M, `compare.json`].
- The driver handles G395H, G395M, F322W2, F444W, MIRI_LRS and SOSS (Stages 1-3 in exoTEDRF, `soss_stage123.py`).
- HAT-P-1b's published G395H reduction is the Eureka! table of the journal's data behind Figure 2, AJ 172, 275 (106
  bins, 2.88-5.14 um) [M], `targets.toml` `[HAT-P-1b]`'s pass-bar reference; its system numbers are the archive
  composite's (`records/planet_parameters/reduction_params.csv`), as for every target.
- The numbers behind each line are in each visit's `compare.json` and in `records/reduction_checks/`.

## Atmospheric model and retrieval

Every planet is fitted with the same model. Its parameters and priors are:

1. **Metallicity:** 0.1-300 x solar, log-uniform. This leaves room for Neptune-mass planets. It scales O and N together (N/O fixed), since NH3 and
   HCN barely constrain N.
2. **C/O:** 0.025-1.20, uniform. The prior shape is from Ahrer et al. 2026, and the edges are ours. Above 1 the
   chemistry is gas-phase only, with no graphite.
3. **S/O:** 0.01-100 x solar, log-uniform. With C/O it gives S/C, the main result.
4. **Kzz:** constant with height, 1e7-1e12 cm^2/s, log-uniform. It is poorly known, and a profile adds parameters the data cannot constrain.
5. **Guillot Tirr:** 0.4-1.4 x sqrt(2) Teq, because 1D limb fits run cooler than Teq. There is no reweighting.
6. **Guillot log10 kappa_IR (cm^2/g):** -4 to 1. The -4 floor is from Line et al. 2013.
7. **Guillot log10 gamma:** -3 to log10 2, which allows mild inversions.
8. **Guillot Tint:** 100-700 K. The top is from Thorngren et al. 2019. The interim runs used a 200 K floor, the
   grid floor of Welbanks et al. 2024. The reasons for 100 K are under "The Tint floor" below.
9. **Radius at 1 mbar:** +-20 %, as in Ahrer et al. 2026.
10. **Power-law cloud** (every planet): log10 kappa from -7 to 1 at 3.5 um, slope 0-12.
    - The runs before the full rerun had a slope limit of 6, which only WASP-96b's posterior presses. A limit of 12 moves its O/H by
      +0.29 +- 0.06 and its S/O by -0.25 +- 0.05 sigma, and Tirr by -0.25; C/O and Kzz move by under 0.1 [M, by reweighting, on its
      old NIRISS spectrum; `records/retrieval_method_checks/reweighting/scripts/cloud_grid.py`].
    - Decided by the maintainer: every planet has the same cloud priors, at 12 in the full rerun. A result at 12 is never put beside
      results at 6. All 18 run files hold it, and vulcan-retrieval's `tools/submit.py` refuses a survey launch while the cloud
      settings of any of them differ.
11. **Mie cloud** (fits with MIRI): log10 mass fraction -11 to 0, log10 radius -3 to 1 (um), width 0.5.
12. **Offsets:** +-600 ppm per group, integrated out. Measured JWST offsets reach 282-482 ppm.
13. **Mass:** sampled, with a normal prior in the mass at the most precise published value and its error, cut at zero. It sets the gravity of the chemistry
    and of the spectrum.

The sampled temperature profile is the four Guillot numbers (5 to 8), each with a uniform prior.

### Chemistry, radiative transfer, temperature

- The chemistry is VULCAN 3 with the 2025 SNCHO network, from 100 bar to 1e-8 bar, with rtol 0.2 and a step
  limit of 10000 (`count_max`).
  - Why 10000: at 5000, 45-56 % of the lowest-Kzz bin's in-window draws were rejected on three planets, a cut on
    Kzz. On `wasp39b_all`, 7.1 % of warm draws ran to the 10000 cap [M].
- The UV cross sections are the room-temperature files of VULCAN 2 for every gas and layer (`T_cross_sp` empty; decided by the maintainer).
  - Reason: the simplest defensible rule, with the better data for SO2. Its room file has about 2000 points at 160-360 nm (Manatt & Lane 1993;
    Becker et al. 1995; within 30 %, Heays et al. 2017). Its only hot file has 12 points, all at 800 K (Hippler et al. 1988).
  - Practice: Tsai et al. 2023 and Powell et al. 2024 leave the hot files out of their WASP-39b models "for simplicity", and Baeyens et al. 2022
    (arXiv:2203.11233) and Agundez 2025 (arXiv:2506.11658) use room temperature too. Venot et al. 2016 (arXiv:1607.08147) use CO2 and NH3 at 500 K.
  - What it costs: "Limitations to state in the paper".
- The radiative transfer has 100 layers from 10 bar to 1e-8 bar. It uses correlated-k opacity on ExoMolOP
  tables for 18 molecules: H2O, CO2, CO, CH4, SO2, HCN, C2H2, C2H4, H2S, NH3, OCS, SH, SO, H2CO, CS, CS2, CN and
  C2 [M,
  `code/retrieval_spec_builder/spec_template.yaml`; all 18 specs in vulcan-retrieval `runs/survey/`].
  - H2CO and CS were added for every planet after a leave-one-out screen on six planets (the gate then was
    min(5 ppm, 0.1 sigma) per bin): H2CO reached 6.39 ppm on WASP-107b and CS 3.18 ppm on HD 189733b [M, `records/retrieval_method_checks/opacity/absorber_screen/`].
  - The gate is now a flat 10 ppm per bin (decided by the maintainer). On the 15 final specs no left-out species
    reaches it: the largest are NS 5.46 ppm on HAT-P-12b and CN 4.66 ppm on WASP-107b, one bin each [M]. That screen drew C/O up to 0.70, before the prior was
    widened to 1.20.
  - C2H4, CN and C2 were added for the wider prior (decided by the maintainer). On hot, clear-sky columns at C/O 1.05
    and 1.20, picked as the worst cases on WASP-39b, WASP-15b and HD 209458b, CN reaches 334 ppm at 1.10 um (6.6 bin
    errors, WASP-39b) and C2 115 ppm at 2.78 um (1.6 bin errors, WASP-15b). CH3 (27 ppm, 0.15 bin errors) and CH
    (15 ppm, 0.3) are over the gate there and stay out. No screen has run above C/O 0.70 on the other 12 planets [M, `records/retrieval_method_checks/opacity/absorber_screen/`].
  - CS2 is in every fit (decided by the maintainer), because the WASP-80b paper detects it at 4.6 and 6.5 um
    (ln B 17.89, arXiv:2604.13168) and one absorber list serves every planet. Its table (vulcan-retrieval
    `data/exomolop/CS2.ktable.h5`) is built from HITRAN lines, the same source the paper used; no hot line list
    exists [I, outside review]. A spec with CS2 loads and validates [M].
- The model has one column at 83 deg at the terminator, with `f_diurnal` 1.0, for every planet (decided by the
  maintainer; no 58 deg or 60 deg run is planned).
  - Sources: Tsai et al. 2023 (arXiv:2211.10490) used 83 deg and no diurnal factor in all four of its WASP-39b
    photochemical models, as an effective angle for the terminator's mean actinic flux; upstream VULCAN's WASP-39b
    example config carries the same pair. Crossfield 2023 (arXiv:2303.17622) and Crossfield et al. 2025
    (arXiv:2509.14318) used one fixed 83 deg in VULCAN grids over many gas giants. Moses et al. 2011
    (arXiv:1102.0063) used 48 deg for the dayside, the projected-area mean for secondary eclipse, and about
    84-86 deg for its terminator models [I, a literature review; the angles were read through summaries of the
    papers, not checked against each PDF].
  - The angle sets how deep the direct beam reaches (slant optical depth tau / cos theta), not the photolysis rate at
    the top: the slant tau = 1 level sits about 1.7 scale heights higher at 83 deg than at 48 deg [I, VULCAN
    `op.py`]. Global-mean setups (PICASO 4.0: 60 deg with a factor 0.5) are the fast-mixing limit; the 83 deg
    column is closer to the evening limb, and no 1D angle represents the morning limb [I].
- The model has no H-, which is far too rare to matter below about 1800 K [E, Saha].
- The temperature profile is the Guillot form, because Kzz is read where the chemistry freezes out.
  - A profile that leaves the opacity tables is rejected, never clipped: on the RT grid (10 bar to 1e-8 bar) the
    window is [220, 2980] K, and the chemistry grid allows up to 6000 K [M].
  - Deep columns at 4432-4637 K, at Tint 700 K and Kzz 1e9, fail the element-budget certificate. These draws are
    rejected and counted [M, same entry].
  - Between 47 % and 73 % of prior draws survive [M], and each run reports its fraction.
- The chemistry bottom is 100 bar and Tint is at least 100 K.
  - A 10 bar bottom moved the WASP-39b spectrum by up to 583 ppm.
  - At Tint of 300 K and above, a 1000 bar bottom changes it by at most 10 ppm, except in the coldest corner of
    the prior (log10 kappa -4 with Kzz 1e12), where it is 398-628 ppm wrong at 300 K (listed below).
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
      below it, and one is 2.63 above it. These are the two steady states of one column already recorded for about 11 % of the posterior.
    - The check's worst shift, the 16th percentile of S/O, is -0.54 in units of the 200 rows' spread. It rests on
      the one row that fits better cold: after the weighting that row carries 9 % of the weight. Without it the
      shift is 0.00. The loss of the 48 rows alone moves it by -0.02.
    - A bootstrap over the rows gives this shift a sampling error of 0.22. That is above the check's limit of 0.1,
      so at 200 rows the check can fail on one row [M, `shift_noise.py`].
    - The same weighting at the four lower values gives -0.21, -0.14, -0.02 and -0.02. This mixes the Tint change
      with the warm-cold difference, so it is a hint and not a prediction for a run with a 100 K floor.
    - The 100 K floor does not change this. The check now solves a full batch ("Sampler and warm starts"). Whether
      that is quiet enough on WASP-39b is open.
  - An earlier WASP-39b fit with a 100 K floor had Tint 180 [127, 243] K.
- The network has the H2CS (CH2S) path that makes CS2 [M, network file]. This covers sulfur chemistry on cool
  planets with methane.
- An unphysical start at high C/O is rejected and counted, so it is never silently wrong.
  - With the corrected start these are 1.7-5 % of draws [M].
  - A fallback restart from equilibrium rescued 2 of 11 cases and made the likelihood depend on the route, so
    it was dropped.

### Stellar UV

- Most MUSCLES files used are not all measured. Below about 175-250 nm they hold a proxy star scaled to the
  near-UV data [M, Behr et al. 2023, `arXiv:2306.05322`; the files'
  INSTRUMENT column]. SO2 is broken up only below 219 nm, so its photolysis rests on that part.
  - The proxy ends at 252 nm for HAT-P-26 (HD 40307), 238 nm for HAT-P-12, 232 nm for WASP-43, 227 nm for
    HD 149026 (the quiet Sun), 218 nm for TOI-193 (the quiet Sun), 195 nm for WASP-77A and 174 nm for WASP-17
    (Procyon).
  - HD 85512 is measured there with COS, but its errors are 8 x its flux at 170-209 nm.
  - GJ 15A's file jumps 27 x where the STIS G230LB data start (171 nm) and then falls toward the red, and it is 28-180 x
    brighter at 170-200 nm than six other M dwarfs scaled the same way. That is most likely light scattered in the
    spectrograph [I]. GJ 3470b's spec uses it. GJ 649 or GJ 176 in its place moves S/O by +0.13 or +0.21 sigma and Kzz by
    -0.23 or -0.42 (unfinished run) [M], so the run is not repeated for it.
  - HD 149026 and WASP-17 are a near tie for WASP-15 and HAT-P-30, and differ by 24 x at 170-200 nm.
- A host with its own MUSCLES spectrum uses it.
- Any other host uses the MUSCLES star nearest in Teff, scaled to sigma Teff^4 with a blackbody tail.
- The published composites are not used, because they are proxies too: Tsai et al. 2023 for WASP-39, and Moses
  et al. 2011 for HD 189733 (eps Eri's UV with solar/10 above). Our file over the composite: WASP-39 0.58-0.64 at 122-219 nm;
  HD 189733 0.20-0.37 at 122-200 nm and 0.72 at 200-219 nm [M, the run's UV files against vulcan3's `sflux-W39b_Tsai2023.txt` and `sflux-HD189_Moses11.txt`].
- All 15 hosts checked (the 13 of the sample, WASP-94A and Kepler-12) obey the rule, and the 15 UV files
  built are identical to the rule's output
  [M, `records/planet_parameters/uv_check.log`].
- The proxies are within 220 K of the host. The largest gaps are HAT-P-30 (220 K) and WASP-15 (216 K), which use
  HD 149026.
- Some choices are near ties with the runner-up star [M, `records/planet_parameters/uv_assignment.csv`]:
  Kepler-12 takes WASP-127 (-119 K) over HD 149026 (+137 K), a margin of 18 K; the margin is 24 K for HAT-P-30
  and 32 K for WASP-15 and WASP-96.
- HAT-P-1 takes HD 149026 (+104 K) and WASP-80 takes WASP-43 (-19 K) [M, `uv_assignment.csv`].

### Clouds

- Every planet has a power-law cloud.
- A fit that includes MIRI adds one Mie condensate (`powerlaw_mie`), amorphous MgSiO3 (enstatite) on all five planets: WASP-39b, HD 209458b, HAT-P-12b,
  WASP-80b and WASP-107b (the maintainer decided). It replaces the rule "the material the MIRI paper names, else MgSiO3", which gave HD 209458b Mg2SiO4.
  - Why one mineral: one method for every planet. Taking each paper's mineral would need a paper that is confident of one, and none is ("What the papers on each
    planet did"): no feature on WASP-39b, HAT-P-12b and WASP-80b, no material singled out on WASP-107b, Mg2SiO4 or its mix with MgSiO3 on HD 209458b.
  - Why MgSiO3: Calamari et al. 2024 predict MgSiO3 with SiO2 below a bulk Mg/Si of about 0.9 and MgSiO3 with Mg2SiO4 above it, so it is in both cases
    [M, `arXiv:2401.11038`].
  - WASP-107b: Dyrek et al. 2024 prefer every silicate cloud they tried over a parametrised cloud: SiO alone at 7.8 sigma, MgSiO3 at 6.6, SiO2 at 5.1
    (their SI Table 3; arXiv:2311.12515). So the silicate is detected and the mineral is not.
  - Against it: on HD 209458b, Chubb et al. 2026 prefer Mg2SiO4 over MgSiO3 alone by 18.7 in ln Z once NIRCam and HST data join MIRI (1.4 on MIRI alone).
  - What the choice does, on 400 saved models per planet of the earlier fits, at fixed chemistry, temperature and power-law cloud. Shifts are in sigma, from Mg2SiO4 to MgSiO3; a positive
    ln B favours MgSiO3 [M, `records/retrieval_method_checks/cloud_mineral/`]:

    | Planet | ln B | Best chi-square, MgSiO3 / Mg2SiO4 (bins) | O/H | C/O | S/O | Kzz | Tirr |
    | --- | --- | --- | --- | --- | --- | --- | --- |
    | HD 209458b (unfinished run) | +4.9 | 154.4 / 165.2 (91) | +0.19 | -0.56 | -0.50 | -0.03 | -0.55 |
    | HD 209458b, published MIRI spectrum | +4.0 | 123.1 / 132.8 (99) | +0.16 | -0.47 | -0.33 | -0.03 | -0.48 |
    | WASP-80b | -2.4 | 117.9 / 112.9 (91) | +0.01 | +0.02 | -0.05 | -0.18 | -0.27 |
    | WASP-39b (unfinished run) | -0.1 | 231.7 / 231.8 (180) | 0.00 | 0.00 | 0.00 | 0.00 | -0.01 |
    | HAT-P-12b (unfinished run) | -0.1 | 186.7 / 186.3 (178) | +0.01 | 0.00 | +0.01 | +0.01 | 0.00 |
    | WASP-107b | no answer | 704.6 / 728.0 (178) | | | | | |

    WASP-107b's saved models are not a settled posterior.
  - The priors on the cloud's amount and grain size follow Dubey et al. 2026 and Mullens et al. 2024.
- Cloud freedom moves S/O. On WASP-39b, changing only the cloud law from a deck to the power law moved S/O from
  0.17 to 2.70 x solar [M, earlier fits].

### Sampler and warm starts

- The final runs stop at 3000 effective samples (the maintainer decided). It is the lowest value inside the
  range of published retrievals: 142 published MultiNest posteriors hold 2671-17157 equal-weight samples,
  median 3526 for equilibrium chemistry and 7364 for free chemistry [M]. The
  sampling error on a 1 sigma bound is then about 0.03 sigma and on a 2 sigma bound about 0.05 sigma [E].
- The sampler is nautilus with 1000 live points (its default is 2000). There are no repeat seeds.
  - In 40 known-answer runs, a separate peak narrower than about 1 % of a prior's width was missed at 1000,
    2000 and 3000 live points alike [M]. The paper states this limit.
  - The other settings: nautilus 1.0.6, 4 ReLU networks, `n_update` n_live/2, `f_live` 0.03, `enlarge_per_dim`
    1.3, `n_batch` 3 times the lanes (1584 at 528 lanes), `discard_exploration` True [M, vulcan-retrieval `runs/survey/wasp39b_all.yaml`].
- A chemistry solve starts warm, from the nearest certified column, so the likelihood can depend on the order
  of the solves.
  - Two certified steady states, 39-69 ppm apart, appeared in 4 of 41 WASP-39b exploration draws [M].
  - In cool deep columns the start also matters. On two TOI-1130b draws with T(100 bar) of 963 and 1071 K, the
    two-stage and cold routes differ by 1.7 and 9.9 ppm (NH3 and HCN by 0.03 and 0.14 dex). Above 1506 K they
    agree to 0.4 ppm [M, `records/retrieval_method_checks/starts/start_dependence/s100_drift.txt`]. The maintainer accepted this, with
    no new rejection rule.
- Each run ends with a cold check: one full batch of weighted posterior rows (about 1484 on a production run,
  never fewer than 200) is solved again from a cold start. The run ends with an error, after its files are
  written, when the reweighted mean of the metallicity, C/O, Kzz or S/O shifts by more than 0.125 sigma.
  - The statistic was the largest shift of a 16th, 50th or 84th percentile of any parameter, at 0.1 sigma. It
    was replaced (decided by the maintainer, on an outside review) because it is mostly noise: on the WASP-39b
    posterior with its measured cold-warm differences, it fails 72 % of trials that have no bias. The mean
    shift at 0.125 sigma fails 1.0 % of them and finds 95 to 100 % of a 0.2 sigma tilt in S/O [M,
    `records/retrieval_method_checks/pre_final_review/mean_shift_sim.out`; the review's own simulation gave
    0.9 % and 94 %]. The percentile shift is still recorded. The final fits of all 18 planets passed it, with
    mean shifts of at most 0.041 sigma (LTT 9779b's Kzz; then 0.037, WASP-39b's C/O).
  - It also fails when the reweighting's effective sample size is under 10 % of the certified rows, so that a
    few rows cannot carry the comparison (the maintainer approved it). On the WASP-39b posterior the share is
    0.45 at the median and 0.31 at the 1 % point [M, same file].
  - What it finds: a 0.2 sigma bias in S/O in 95 to 100 % of trials, a 0.1 sigma bias in 15 to 33 % [M, same
    file]. A 0.1 sigma bias moves the lower S/O bound by about 9 % (the outside review's number).
  - It also fails when more than 15 % of the posterior weight does not certify cold. The shift is taken over the
    rows that do certify, with the same weights on both sides (the maintainer decided) [vulcan-retrieval `docs/method.md` "Warm starts"].
  - Why 15 %: the first campaign's cold re-solves lost 4.3-8.6 % of the rows, and 15 % is about 3 sigma of
    200-draw binomial noise above the worst [E, same entry].
  - On the saved WASP-39b posterior (200 K Tint floor), two full cold batches give a worst mean shift of +0.077
    and +0.091 sigma (Kzz), under the limit, and lose 21.3 % and 19.2 % of the rows, over the 15 % limit [M,
    `records/retrieval_method_checks/starts/cold_check/`]. The lost rows sit low in Kzz, and the same row is
    lost in both batches. The maintainer decided: the 15 % limit stays, and a row counts as lost only after a
    second cold solve of the lost rows at a higher step cap (30,000). It ran in the final fits of all 18 planets, which lost
    at most 0.8 % of the weight (HAT-P-1b). HD 209458b's unfinished run failed with it (19.3 %).
  - In the new fits that second solve also takes the solver's absolute error floor (`atol`) at 1e4 cm-3 in place of 0.1 (the
    maintainer decided). At Kzz near 1e7 cm2/s trace gases hold a cold start at tiny steps, so it met the step cap before it was steady.
    At the looser floor 156 of 158 rows of HD 209458b, HAT-P-1b and WASP-15b that the first solve had lost certify, within 0.9 in ln L of
    the run's own columns and 0.09 or less on average [M, `records/retrieval_method_checks/starts/hd209458b_end_check/`]. The final
    fits of all 18 planets ran with it. The run and the check's first solve keep 0.1.
  - A guard counts warm rows with no physical start. A guard past its limit, or a check that crashes or is
    skipped, also ends the run with an error once its files are written [same entry].
  - This is the only per-planet evidence against bias from the starting state.
  - On HD 189733b the cold check cost 2.2 % of the wall time (1187 s of 14.4 h), 197 of 200 rows certified
    cold, and the worst shift was 0.009 sigma [M].
  - With 200 rows the check scattered by 0.07 to 0.22 sigma itself (WASP-107b rechecks; WASP-39b), which is why
    it now fills a batch. The eleven finished survey runs used the
    larger check (1484 rows each).
  - There is no launch gate for the whole campaign.

## Starspots

- No fit has a spot term or a cloud fraction, and no planet gets a second fit with a spot term (decided by the maintainer: one
  model for every planet).
  - The free offsets absorb the grey part of an unocculted-spot signal.
  - No JWST population study fits one either (Dubey et al. 2026; Ahrer et al. 2026) [M].
- A sensitivity test stands beside the spot-free fit: each posterior is reweighted to the spots and faculae typical of the
  host's spectral type, with the cloud free and no new fit (table in `records/retrieval_method_checks/reweighting/results/`).
  - Ten giants, final fits [M, `spots_sc.txt` in that folder]. Typical spots move S/O by at most 0.1 sigma on seven of them, and by -0.16 on HD 189733b, -0.31 on WASP-39b and +0.33 on WASP-80b.
    They move C/O by at most 0.04 on seven, and by +0.71 on HD 189733b, +0.73 on HAT-P-12b and +1.25 on WASP-80b. With the covers of its own paper, HD 189733b moves by -0.87 in C/O and -0.52 in S/O.
  - The small planets, final fits [M, `records/retrieval_method_checks/final_fit_repeats/`]. Typical spots move S/O by +0.10 sigma on GJ 3470b and by at most 0.05 on HAT-P-26b, TOI-1130b and WASP-166b, S/C by at most 0.05, and C/O and O/H by at most 0.13. With spots one sigma above typical, S/O moves by at most 0.27, S/C by 0.16 and C/O by 0.37.
  - TrES-4b, HAT-P-11b and LTT 9779b, on 114 to 118 posterior draws each [M, `results/shifts_added_planets.csv` in the same folder]. Typical spots move S/C by at most 0.01 sigma, S/O by at most 0.07 and C/O by at most 0.17 (HAT-P-11b both).
    With spots one sigma above typical, HAT-P-11b's C/O moves by +0.44 and its S/O by +0.12 (53 effective samples); the other two move by at most 0.05 in any of the three ratios.
  - It was not made for WASP-107b: too few rows of its stopped run fit the corrected spectra, and it was not repeated on the final fit. HD 189733b's was made with new
    samples, since its saved rows do not reach the spotted solution.
  - S/C, on the ten finished giant fits (six with new cold solves) [M, `records/retrieval_method_checks/reweighting/results/spots_sc.txt`]. Typical spots lower it on HD 189733b by 0.22 +- 0.04 dex
    (0.6 sigma; C/O +0.7, S/O -0.2). A spot cover left unknown (half-normal, one sigma 4.6 % a visit) lowers it by the same 0.21 dex and raises C/H by 0.16 dex, with C/H's 84 % limit going from 2.9 to 10 times solar (392 effective rows). Typical spots move it by -0.19 +- 0.06 on WASP-80b (0.5 sigma), -0.09 +- 0.08 on WASP-39b, -0.08 +- 0.04 on HAT-P-12b, and by 0.02 or less on HAT-P-30b, NGTS-2b, WASP-15b, HAT-P-1b, HD 209458b and WASP-96b.
    A spot prior in place of the typical cover gives -0.10 +- 0.05 on WASP-80b and -0.21 +- 0.05 on HAT-P-12b. It is not measured on WASP-39b and WASP-96b (too few rows).
  - An outside review had advised such a test beside a spot-free main fit, and against one spot parameter in every main fit:
    the G395-only planets cannot constrain it, the 1.02 um blue cut removes most of the leverage, and the prior would set
    the answer.
  - The drop rule below is unchanged: a planet whose own paper prefers spots does not return on this test.
- **Caveat: WASP-107b may need a spot term.** It is the one planet of the sample whose own paper prefers unocculted
  spots in a model comparison.
  - Krishnamurthy et al. 2026 (arXiv:2505.20588, section 1) fit the NIRISS visit 1201/8: "ΔlnZ=11.62 in favor of the model with
    heterogeneity, or 5.2σ". Without it "the water abundance is overestimated by about a factor of 40", because the muted water
    bands and the blueward slope "are fitted with a haze slope and a higher-metallicity atmosphere". Adding faculae is
    "strongly disfavored (ΔlnZ=−5.55)" (section 2.6.1).
  - That preference comes from the NIRISS spectrum, which is left out of the new fit ("Changes and data left out"). The caveat stays: the same star is behind the other spectra, and
    whether they need a spot term is not known.
  - So our O/H for WASP-107b may be too high, and its cloud slope too steep [I]. The factor of 40 is for NIRISS alone. Its size in our
    fit, which adds NIRSpec, NIRCam and MIRI, is not known, nor is the effect on S/O and C/O.
  - Our own data ask for a star term too, but for bright regions more than for dark ones. Least squares from the best rows of our stopped
    run gives chi-square 616 for 177 bins without one, 482 with cool spots and 352 with bright regions [M, one iteration, not converged; `records/retrieval_method_checks/reweighting/results/wasp107b_bestfit.txt`]. Most of the misfit is on NIRISS (389 for 86 bins). So the plain fit misses the NIRISS
    spectrum, which is why it is left out. The chi-square by instrument is reported beside the abundances.
  - The planet stays in by the sulfur rule. The paper states this caveat wherever it quotes a WASP-107b abundance, and gives every
    result with and without the planet.
- A planet is dropped when its own JWST analysis prefers unocculted spots at about 3 sigma or more on the data
  we fit.
- Three planets fail this rule. Two are out, and WASP-107b is back in by the sulfur rule:
  - WASP-107b (5.2 sigma; confirmed on recheck, with a log-evidence difference of 11.62 for NIRISS alone,
    arXiv:2505.20588);
  - WASP-52b (ln B 5.7, 3.8 sigma on G395H);
  - HAT-P-18b (5.8 sigma on NIRISS).
- For the 13 planets that had specs then (11 of the sample, and WASP-94Ab and Kepler-12b, since removed),
  and the reserve WASP-127b, each paper's passage on stellar
  contamination was read, or two full-text searches found none. None shows a preference at 3 sigma or more, and
  none was dropped [M, `records/retrieval_method_checks/spots/starspots/results.csv`].
- What each paper found:

  - HAT-P-26b: ln B 0.28. Passed.
  - HAT-P-30b: Bayes factor 1.65. Passed.
  - WASP-94Ab: a TESS bound of 6 ppm or less. Passed.
  - Kepler-12b: ln B -1.6 on the two-visit mean. Spots that vary between visits have ln B 2.2-3.3 (about
    2.6-3.1 sigma), and varying clouds give 5.7-6.5. Passed.
  - WASP-96b: no statistic. The paper says 5 % spots at 3900 K "cannot be ruled out".
  - WASP-39b, TOI-1130b, NGTS-2b, WASP-15b and HD 209458b: the paper did not test for spots. Nor did the
    paper on the reserve WASP-127b.
  - HAT-P-12b: unocculted spots were not tested. The paper prefers a spot crossed by the planet in the NIRISS
    light curve (log-evidence difference 8.85). Kept.
  - WASP-166b: discussed, not tested.
- What the papers found on the two added planets (HAT-P-1b, WASP-80b) and the five that could still be added
  [M, `records/retrieval_method_checks/spots/starspots/added_planets_literature.csv`]:
  - WASP-80b: tested on the NIRCam visits we fit (arXiv:2604.13168), with "virtually no impact" and a spot
    fraction of 0.01 +-0.01. No statistic. Kept.
  - WASP-69b: no paper on the G395H visit. On NIRISS SOSS, Wang et al. 2026 favour no contamination by delta
    BIC 10.3 and 8.2 for the two limbs. Kept.
  - HAT-P-1b: Ashtari et al. 2026 fit no stellar term. Not tested.
  - WASP-131b, WASP-63b and HATS-72b: no JWST paper. Not tested.
  - WASP-6b: no paper on the spectrum. The host is active (log R'HK = -4.741, arXiv:2609.00263). Not tested;
    flagged.
  - GJ 3470b (sulfur rule): Beatty et al. 2024 fit stellar heterogeneity in their grid retrieval and the
    spot-covering fraction goes to the lower prior bound of zero. No statistic is given. Passed.

### Residual estimate

- We estimated the spot signal left after one free constant per group
  [E, `records/retrieval_method_checks/spots/starspots/tls_residual.py`].
  - It uses PHOENIX spectra and the mean spot coverage for the spectral type from Rackham et al. 2019, and it is
    repeated at twice that coverage.
  - It is an upper bound, because the free cloud slope can absorb a smooth signal.
  - It has not been made for HAT-P-1b, WASP-80b or the five that could still be added.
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
  analysis prefers unocculted spots or faculae at 3 sigma or more on the data we fit (WASP-52b, HAT-P-18b).
  WASP-107b fails this rule and is kept for its SO2 detection. Its NIRISS spectrum, which we do not fit, prefers unocculted spots at 5.2 sigma,
  and leaving them out raised the water abundance by about a factor of 40 (Krishnamurthy et al. 2026), so a spot term may be
  needed for this planet and our metallicity for it may be too high. For the remaining hosts, a spot signal at the Rackham et al. (2019) coverage for the spectral type,
  computed with PHOENIX spectra and one free constant per instrument group, shifts the 4.0-4.1 um SO2 band by
  under half its band-mean error."

## Checks

- The scripts, logs and results are in `records/retrieval_method_checks/`: `grid/` (model top and bottom, C/O
  bound), `starts/`, `spots/`, `opacity/` (absorber screen, H-, Mie), `sampler/` (resolution ladders, error pass,
  priors, the HD 189733b run) and `model/` (host UV, S/O contrast, the GPU end-to-end check).
- **HD 189733b: sulfur and temperature** [M].
  - Final fit: S/H is 11.4 [5.0, 25.2] x solar.
  - Final fit: S/O follows Tirr (correlation of ln S/O 0.66): its median is 1.3 x solar in the coolest quarter of Tirr and 5.5 x in the hottest.
  - Final fit: the sulfur signal is mainly H2S. Over 64 samples, leaving H2S out changes the depth by 85 [56, 128] ppm at 3.79 um (2.6 bin errors), and
    leaving SO2 out changes it by 16 [5, 39] ppm at 4.03 um (0.7) [`records/retrieval_method_checks/final_fit_repeats/`].
- **Host UV** [M, `model/uv_sensitivity/`], on earlier fits except for WASP-80b.
  - 200 weighted posterior rows of HD 189733b were solved cold with the UV file of Moses et al. 2011, and 197
    certified.
  - Reweighting (n_eff 112) moved `s_o` by -0.01 sigma, the log metallicity (`lnZ`) by -0.06, lnKzz by +0.12,
    Tirr by +0.03 and the cloud parameters by -0.07.
  - The binned depth changed by at most 0.36 sigma.
  - Repeated on the survey runs with other MUSCLES stars, the published composites and a raised or lowered UV (10 x
    below 122 nm, 3 x to 170 nm, 2.5 x to 230 nm, 1.5 x to 320 nm) [M, `records/retrieval_method_checks/reweighting/`]. S/O moves by at most 0.16 sigma on ten planets and 0.2 on
    GJ 3470b. On WASP-39b (older run, 28 to 61 effective rows) it moves by +0.29 +- 0.10 with another star, +0.28 +- 0.13 with the
    composite, -0.01 +- 0.09 with the UV raised and -0.85 +- 0.08 with it lowered (ln B -1.9). HAT-P-12b was tested on an unfinished run only (S/O about +0.25); WASP-107b is not tested.
  - WASP-80b's final fit, 48 random samples solved again from a cold start [M, `records/retrieval_method_checks/final_fit_repeats/`]. With the UV lowered as above, S/C moves by -0.06 +- 0.04 dex (-0.17 sigma), S/O by -0.05 sigma, C/O by +0.14 and O/H by -0.41
    (17.4 effective samples; 6 of the 48 did not converge, all with weak mixing, and S/C moves by -0.03 to -0.08 dex however they are counted). With GJ 676A's light S/C moves by -0.03 +- 0.02 dex and nothing by more than 0.12 sigma (38 effective samples).
- **S/O contrast** [M, `model/so_recovery/`].
  - One state per planet was solved cold three times, at S/O of 0.1, 1 and 10 x.
  - The chi-square difference depends strongly on the state: for WASP-39b, 0.1 against 1 x gave 16.4 at one
    state and 2.6 at another.
  - HAT-P-26b, Kepler-12b and WASP-127b did not certify at the prior midpoint.
  - This test is therefore not a condition for running a planet.
- **Published spectra in place of ours, all 18 planets** [M]. Tests how much the fitted ratios depend on the reduction. No published spectrum enters a final fit.
  - The model, priors and free offsets between detectors are those of the final fits; only the depths and their errors change. Published bins are kept where they
    lie in the range we fit, and their errors are taken as independent. A second version adds a free slope on each detector.
  - An emulator, trained on cold solves, only proposes samples. The results come from the exact solves, weighted by their likelihood. The same procedure on our own spectra gives back the
    final fits' O/H and S/C (within 0.11 dex on 17 planets; WASP-107b was a separate, earlier run). The giants' results rest on 40 (WASP-80b) to 796 (TrES-4b) effective samples.
  - Spectra used. NIRSpec: Ashtari et al. 2026 (HAT-P-1b), Claringbold et al. 2026 (HAT-P-30b), Fairman et al. 2026 (NGTS-2b), Kirk et al. 2025 (WASP-15b), Meech et al. 2025 (TrES-4b),
    Gressier et al. 2025 (HAT-P-26b), Alderson et al. 2026 (HAT-P-11b), Crouzet et al. 2025 (HAT-P-12b), Carter et al. 2024 (WASP-39b), Radica et al. 2026 (WASP-96b), Barat et al. 2026 (TOI-1130b),
    Mayo et al. 2025 (WASP-166b), Stamer et al. 2026 (LTT 9779b).
    NIRISS: Carter et al. 2024, Heinke et al. 2026 (HAT-P-12b), Radica et al. 2026, Barat et al. 2026, Mayo et al. 2025, Stamer et al. 2026.
    NIRCam: Zhang et al. 2025 (HD 189733b), Xue et al. 2024 (HD 209458b), Triantafillides et al. 2026 (WASP-80b), Carter et al. 2024, Beatty et al. 2024 (GJ 3470b).
    MIRI: Chubb et al. 2026 (HD 209458b), Triantafillides et al. 2026, Powell et al. 2024 (WASP-39b), Heinke et al. 2026.
    WASP-107b: Welbanks et al. 2024, with the Hubble data that paper fits.
  - Second papers, as a further test: Fu et al. 2024 (HD 189733b), Radica et al. 2024 (LTT 9779b, NIRISS), Sing et al. 2024 (WASP-107b, NIRSpec).
  - Result for single planets: S/C can move a lot with the reduction. It moves most on HAT-P-1b (down), GJ 3470b (up), LTT 9779b (down) and HAT-P-12b (up), and by more than a factor of 2 also on
    HD 189733b (up), HAT-P-30b (down), TrES-4b (down), WASP-107b (up) and WASP-166b (up). On HAT-P-1b most of it comes from NRS2. LTT 9779b's move goes away with the second paper's NIRISS spectrum.
  - Limits: the model is the same, and the papers used the same raw data, so this tests the reduction and not the observation.
- **Constant gases in place of the chemistry, all 18 planets** [M]. Shows what a model without chemistry reads from these spectra.
  - Each planet's final spectrum is fitted again with one amount at every height for H2O, CO2, CO, CH4, NH3, HCN, SO2 and H2S (log10 -12 to -0.5, uniform), and CS2 on WASP-80b, HAT-P-12b and WASP-107b.
    The temperature profile, clouds, mass, radius, offsets, bins and errors are those of the final fit.
  - **Test on fake planets.** For each planet, one atmosphere solved with the full chemistry, near the final fit's O/H and among its best matches, gives a noiseless fake spectrum. The constant-gas model then fits it
    with the real errors. 17 of the 18 fakes are fitted (not HAT-P-30b), with 300 to 600 live points, fewer than on the real spectra, and about 500 effective samples or more, except HD 189733b (377) and NGTS-2b (132).
  - **Oxygen reads high.** O/H of the fake and as read, x solar: HD 209458b 5.3 and 88 [65, 116], WASP-80b 1.8 and 155 [118, 201], WASP-39b 6.2 and 59 [41, 84]. The real spectra of the three read 80, 156 and 47 with constant gases.
    The cause is a gas that thins out with height: water on HD 209458b, methane on WASP-80b, CO2 on WASP-39b. A constant gas cannot do that, and the fit makes up for it with more oxygen. Giving only that
    gas its height profile brings back most of the fit quality at low oxygen. NGTS-2b is different: its spectrum fits low and high oxygen equally well.
  - **S/C reads low on most planets, and poorly on nearly all.** In solved atmospheres of eight giants the gases this model counts hold 98 to 100 % of the carbon but only 22 to 65 % of the sulfur at 0.1 to 10 mbar. The chemistry puts the rest mainly in S2, S, HSO and SO.
    WASP-80b is the exception and reads high. On 12 of the 17 fakes the S/C range spans a factor of 100 or more.
  - **The reverse holds too.** Fakes made with constant gases are read too low in oxygen by the chemistry on most giants (HD 209458b: 79 read as 4.8). So these tests do not show from the spectra alone which model is right.
  - **Is the constant-gas answer possible once its gases react?** Two samples of each of three planets were put through the chemistry at three strengths of mixing, and clouds, temperature, mass and radius refitted. WASP-80b's fail at every mixing.
    WASP-39b's fit worse than the final fit at every mixing, least so at the strongest. One of HD 209458b's two still fits as well as the final fit ("Limitations to state in the paper").
  - So the constant-gas fits are not an independent check of O/H or S/C: where they differ from the final fits, they neither contradict nor confirm them.
- **Fake spectra: what was made and how each set was fitted** [M]. No fake had a full retrieval with the chemistry, that is, a sampler run that solves the chemistry at every point.
  - *Read by the survey's model through an emulator.* Each planet's emulator of the spectrum is trained on cold solves of the full chemistry, and the model, priors, errors and offsets are the survey's. Every fake has one draw of noise at the real errors. An earlier version, which only
    reweighted saved solves, left too few effective samples and is not used.
    - Ten giants (all but TrES-4b), 60 fakes each: 24 made with the full chemistry at solar S/C, 12 with it at 4 x solar, and 24 with constant gases at solar S/C. WASP-80b's emulator just missed the accuracy set beforehand.
    - WASP-107b and WASP-166b, 60 fakes each, all made with the full chemistry: 24 at S/C 3.6 x solar, 12 at solar S/C and 24 at O/H near 12.6 x solar.
    - WASP-39b, HD 189733b and HAT-P-1b: full-chemistry fakes with unlike morning and evening sides, fitted with one column ("Reporting").
    - HD 189733b: further full-chemistry fakes of its transit and its dayside, to compare its two sides.
  - *Fitted with constant gases.* 17 planets, one noiseless full-chemistry fake each (the entry above).
  - *Fitted with equilibrium gases.* One fake at solar S/C for each of ten giants; the search was too thin and the result is not used. Fakes made with equilibrium gases served the limb cut, for WASP-94Ab and Kepler-12b ("Cuts").
- **Numerics.**
  - Every likelihood entry comes from a chemistry solve that VULCAN certifies as converged at the stated rtol
    and step cap.
  - Every run ends with the cold check.
  - The CS2 table is on both compute machines with matching md5 sums [M]. The final specs list it, and the
    eleven finished survey runs used it.
  - The RT resolution ladders pass the 25 ppm gate on all 14 interim cases and on the four planets they left out, on the current grid [M, `records/retrieval_method_checks/sampler/survey_ladder/`]. 100 against 150 layers moves the binned depth by at most 8.94 ppm
    (HAT-P-26b). A model top one decade higher moves it by at most 19.44 ppm (WASP-39b).
  - The leave-one-out absorber screen ran on six planets and added H2CO and CS, then on all 15 final specs over
    the full band at C/O up to 0.70: all pass the 10 ppm gate. Above C/O 1 it failed on hot columns, and CN and C2
    were added ("Chemistry, radiative transfer, temperature").
  - The RT test to 12 um has not been run. No fake spectrum had a full retrieval with the chemistry ("Fake spectra", above).

## Reporting

- **S/C is the main result and S/O the second** (decided by the maintainer, 2026-12-28; before that S/O was the main one). S/O stays the fitted parameter, and S/C is S/O divided by C/O, both against solar.
  - Formation models predict it: about stellar C/S when a planet grows from planetesimals, more often above stellar when it grows from pebbles (Crossfield 2023, arXiv:2303.17622). They predict O/S too.
  - It is less sensitive than S/O to unlike morning and evening sides. In noise-free fakes with two very different edges, fitted with one, both ratios read low, S/O by far more: C/O reads low as well, and that
    cancels most of the error in S/C [M]. These fakes have equilibrium gases and stand for two planets that the limb cut leaves out, so they show the direction, not the size for the sample.
  - With the full chemistry the test is undecided by the marks set beforehand (fakes of WASP-39b, HD 189733b and HAT-P-1b with solar S/C). Only HD 189733b with 200 K between its sides was read well enough to count, and its S/C did not
    shift. With 500 K and the cool side overcast, S/C read 1.6 times too high on HD 189733b and 1.9 on HAT-P-1b: too few usable fakes to count, but a hint that uneven sides can also raise it. S/O was not clearly worse than S/C there.
  - It is not safer against starspots: typical spots lower S/C more than they move S/O on HD 189733b and WASP-80b ("Starspots").
  - Its limits, stated beside it wherever it is quoted: it is an average over the eleven planets above 0.2 MJ and not a claim about each planet; that group was chosen after the results were seen; and it depends on
    the gases following the photochemistry.
- Each planet's report gives the metallicity, C/O, S/O, Kzz, S/H, the correlation of S/O with Tirr, the
  cold-check numbers, and chi-square by instrument.
- Chi-square is descriptive, and offsets count as fitted freedom.
- Each MIRI fit also shows `s_o` against `log10X_mie`, the log of the Mie mass fraction.
- Each MIRI fit also gives S/O from the posterior rows where the Mie cloud is negligible, with the posterior
  weight of those rows. The power-law-only model is the Mie model with the Mie mass fraction at its floor, so
  this replaces the power-law-only fit that the outside review asked for, at no run cost (decided by the
  maintainer).
  - The mass fraction below which the Mie cloud is negligible is set per planet by a forward-model check: the
    largest value at which the cloud changes no bin by more than a small part of its error.
  - When few rows lie there, the number is noisy, and the report says so with the weight. HD 209458b has none: its
    data need the Mie cloud in every row (`records/retrieval_method_checks/reweighting/results/nomie.txt`).
- S/O is reported as its posterior; no class is assigned (decided by the maintainer).
- Each planet's Kzz and S/O are reported beside the share of the prior its chemistry rejected, by fifth of the Kzz, S/O, metallicity and C/O priors
  (the certificate's `prior_batch` block, from the run's first batch). A deficit of posterior weight at low Kzz, where that share is largest, is not
  read as a measurement.
- Each planet runs as its own NAS job on one GPU, and all 15 run at the same time (decided; launched 2026-12-24, all finished, with the three new fits for the shared MIRI errors). A run that reaches its time limit before
  3000 effective samples is resumed from its checkpoint automatically, at most twice (decided); HAT-P-12b and WASP-107b are not covered, and a run that crashes or fails its end check
  is looked into first. There are no
  S/O classes and no separate pilots (decided by the maintainer), and no fake spectrum had a full retrieval with the chemistry. The fakes that were fitted are under "Checks", "Fake spectra".
- Two checks follow the main runs (approved by the maintainer). So far they ran only on earlier fits: the first for SO2 on HAT-P-26b, the second on
  HAT-P-26b and HD 189733b (`records/retrieval_method_checks/sulfur_gas/` and `second_retrieval/`). Neither needs NAS time.
  - **Is H2S needed?** Every planet, one rule. The run keeps the chemistry of every certified sample. The spectra of all of them are
    computed again without H2S, with nothing else changed, and the samples are reweighted with the new likelihood. The report
    gives the ln Bayes factor, how much the best chi-square worsens and how far O/H, C/O, S/O and Kzz move. The gas is left out of the spectrum
    only, so its sulfur stays in the chemistry. About one hour of the daw GPU per planet [E]. For SO2, "Detection significance of SO2" below replaces this check. The runs are one seed with
    warm starts, so these numbers are a check and not an evidence claim (vulcan-retrieval `oracle.md`).
  - **Does a simpler model agree?** WASP-39b (every instrument), HAT-P-26b (SO2) and HD 189733b (H2S). petitRADTRANS 3.4, the same bins, errors
    and offsets, one temperature, one power-law cloud, and H2O, CO, CO2, CH4, NH3, HCN, SO2 and H2S each at one free abundance (log10 -12 to -0.5).
    The k-tables and CIA are the main fit's own, so the test covers the chemistry, the temperature profile, the code and the sampler run, not the
    line lists. What is compared: the mixing ratios of H2O, CO2, SO2 and H2S, the main fit's averaged over 0.1-10 mbar. It is not a second
    measurement of S/O: it sees only the sulfur in SO2 and H2S. The fit is repeated without the sulfur gas the planet shows. For H2S (HD 189733b)
    this full refit tests the check above; for SO2 (HAT-P-26b) it stands beside "Detection significance of SO2". About 40 minutes on 20 daw cores per fit, 1-2.5 hours for WASP-39b [E].
- The figure of our values against published ones draws each as measured, a 95 % limit or unconstrained, by one rule for
  every planet (decided by the maintainer).
  - An end of the prior is open when the posterior density in its last twentieth is over a quarter of the peak.
  - No open end: the median and 16-84 % range. One open end: the one-sided 95 % limit, if it rules out at least a third
    of the prior range. Otherwise: the 16-84 % range, dashed, with no median.
- Population trends reweight each posterior over its sampling prior.
- Abundances describe the gas in the photosphere, so oxygen locked in deeper clouds is not in them.
- Population claims apply to this sample.
- There is no spin-orbit comparison, because the UV proxy confounds it among the hot hosts.

### Detection significance of SO2

Code: `code/so2_significance/`. Results: `data/so2_significance/`.

- **Source of the method.** Tsai et al. 2023 quote "2.7 sigma detection with NIRSpec PRISM and 4.8 sigma with G395H" for WASP-39b. The two numbers are from Rustamkulov et al. 2023
  (arXiv:2211.10487) and Alderson et al. 2023 (arXiv:2211.10488). Both add SO2 at one mixing ratio to equilibrium models, leave the gas out of the spectrum, sample again and compare the
  evidences.
- **Two chemistries (decided by the maintainer).** Every planet gets the test with equilibrium gases and again with free gases, and both numbers are quoted. Reason: on WASP-166b the quick estimate
  is 3.0 sigma with the first and 1.2 with the second, so one number would hide what the chemistry assumes.
- **Two fits.** For each chemistry, the same nested sampling (nautilus, 1000 live points, at least 1000 effective samples, exploration samples discarded) with log10 SO2 uniform from -12 to -2, and with
  no SO2. The top of that prior is about all the sulfur of a gas at 300 x solar. A wider prior lowers ln B by the log of the added width, so the range was set before any result.
- **ln B to sigma.** B = -1 / (e p ln p) (Sellke et al. 2001; Trotta 2008), with p the two-sided p-value of that sigma. `sigma_from_ln_b` gives the values printed in both papers. If the
  fit without SO2 has the larger evidence, no sigma is given.
- **Taken from the planet's retrieval.** Its bins, errors, noise shared between bins, detector offsets, planet and star numbers, Mie material and priors, read from the run's own folder.
  The offsets are integrated in closed form over their prior.
- **Model** (`atmosphere.py`). petitRADTRANS 3.4 with the main fit's k-tables and CIA, 80 layers from 1e-8 to 10 bar (bins within 5 ppm of 160 layers [M]). Guillot profile, power-law
  cloud and Mie cloud as in the main fit. H2O, CO, CO2, CH4, NH3, HCN, H2S, C2H2 and OCS come from a table of equilibrium abundances made with VULCAN 3's equilibrium solver
  (`chemistry_table.py`): 0.1-316 x solar, C/O 0.025-1.2, 200-3000 K. S/O and Kzz are not in the model.
- **The free-gas model.** H2O, CO, CO2, CH4, NH3, HCN and H2S each at one amount (log10 -12 to -0.5, as in "Does a simpler model agree?" above), one temperature (220-2980 K, the limits of the
  opacity tables), and H2 and He in solar proportion for the rest. SO2, cloud, radius, mass, offsets, bins and errors as in the equilibrium fit.
- **What differs from the main fit.** No photochemistry and no mixing. With equilibrium gases, on a planet whose CH4 or NH3 is set by mixing (the warm Neptunes), the equilibrium gases may fit badly, and
  a bad fit makes the sigma less trustworthy. So each sigma is given beside the best chi-square of both fits and the number of bins.
- **Check on the published WASP-39b spectra: not passed.** With equilibrium gases we get 6.1 sigma on G395H (published 4.8) and 5.2 on PRISM (2.7), outside the limits set before. Likely causes, inferred: the G395H paper's stiffer model,
  and too strong H2S in the PRISM paper's. With free gases G395H gives 5.4 sigma (ln B 12.6); PRISM was not run.
- **The free gases' upper limit.** Some posteriors run against 10^-0.5. Cutting the samples of both fits at a lower limit gives ln B for a narrower prior: with every heavy gas under 10 % it moves by less than 0.5 on
  every planet but WASP-80b, which keeps too few samples there [M].
- **When it runs.** The user timer `so2-significance` starts `run_survey.py` every 15 minutes. The fits begin once the retrievals of all 15 planets are finished and their end checks gave no warning.
  A retrieval counts only if its bins, errors and correlations are the ones its run files hold now, so changed errors hold everything until the new fit is in. It
  takes a planet again only if the spectrum, the run's settings, the table or the method changes. It uses the threads that are free under this account's cap.

## Limitations to state in the paper

- The model is one 1D limb column at 83 deg. On WASP-39b, dayside geometry moves the SO2 band by -122 ppm
  (3.8 sigma), and two limbs at +-150 K move it by -98 ppm (3.7 sigma) [M, fixed-parameter checks]. Only the planets with a strong
  measured limb difference are left out ("Cuts"). Only four planets have that measurement, and a one-column bias does not follow it: on
  HD 209458b (about 40 K) Maguire et al. 2026 get C/O 0.12 from one column and 0.39 from two limbs.
- The 700 K floor is above the cool edge of SO2, which models put near 600 K (Crossfield et al. 2025), so the sample does not test where SO2
  disappears with temperature. On the warm side the predicted edge is a metallicity limit ("Literature across planets").
- The chemistry is gas-phase and holds no graphite. At a bulk C/O of 1.2, equilibrium with graphite keeps the gas at C/O 1.00-1.08 at 1 mbar
  and 1000-1400 K (Tsai et al. 2017; Moses et al. 2013). So the C/O above 1 is a gas-phase ratio, and a posterior above 1 is reported only as
  carbon-rich, never as a value (decided by the maintainer).
- The level of a spectrum can differ between instruments: NIRSpec reads 0.4-0.7 % of the depth above NIRCam on both planets that have both, and MIRI 0 to 1 % below the near infrared (up to 2 % against the survey's own models). Known parts at
  MIRI's blue end (5-5.5 um): the two count effects, 0.2-1.8 % and in the errors, and optimal extraction with a fixed profile, which reads 0.2-0.35 % too shallow because the star's image narrows in transit. The last is neither corrected nor in the errors:
  it can move no parameter of the five MIRI fits by more than 0.8 of its width. The free offset of each visit and detector (+-600 ppm) takes a constant step. A MIRI step and a mineral cloud look alike [M, `records/reduction_checks/miri_count_rate/`].
- **Light lost or gained along the ramp, not corrected: stated as an uncertainty (decided).** The first readings of an integration record slightly too little light on NIRSpec and too much on NIRCam, which shifts the depths. The cause is not proven. Tests and sources: "NIRSpec NRS1 depth and the readings used", `records/reduction_checks/unexplained_features/nirspec_ramp/`.

  | Mode | Depth error, % of the depth | Basis |
  |---|---|---|
  | NIRSpec G395H | 0.3 to 0.5 too deep | measured on WASP-107b, HAT-P-1b and WASP-39b (NRS2 on the first two), each +- 15 % of itself; the other nine planets take their mean |
  | NIRSpec G395M | about 0.44 (HAT-P-12b) and 0.6 (WASP-166b) too deep | from the raw ramps; the direct early-late check is too noisy to confirm the size |
  | NIRCam | about 0.2 too shallow (0.1 to 0.4) | direction clear, size to a factor of 2; HD 189733b and GJ 3470b, WASP-80b F322W2 and WASP-39b take the mean of other visits |
  | NIRISS, MIRI | not tested | |

  What the final fits would do if every tested mode were corrected (NIRCam at 0.55 of the charge law), in dex, with the shift over the fit's own error in brackets. By reweighting [E]; a row marked * keeps too few samples (under 500 effective, or a poor weight tail) and is not settled. HAT-P-1b's row includes 608 new chemistry solves.

  | Planet | S/C | S/O | C/O | Effective samples |
  |---|---|---|---|---|
  | WASP-39b | -0.02 (-0.08) | -0.05 (-0.26) | -0.04 (-0.34) | 899 |
  | WASP-107b* | +0.01 (+0.04) | -0.14 (-0.78) | -0.15 (-1.31) | 66 |
  | HAT-P-1b* | -0.21 (-0.33) | -0.17 (-0.24) | +0.04 (+0.14) | 366 |
  | HAT-P-30b | -0.25 (-0.23) | -0.25 (-0.25) | -0.00 (-0.01) | 1032 |
  | NGTS-2b | -0.15 (-0.15) | -0.17 (-0.17) | -0.01 (-0.04) | 1136 |
  | WASP-15b | -0.06 (-0.09) | -0.10 (-0.14) | -0.04 (-0.17) | 616 |
  | WASP-96b | -0.02 (-0.03) | -0.04 (-0.05) | -0.02 (-0.09) | 1585 |
  | HAT-P-26b | +0.09 (+0.22) | +0.06 (+0.13) | -0.03 (-0.14) | 1016 |
  | TOI-1130b | -0.03 (-0.03) | -0.05 (-0.05) | -0.02 (-0.05) | 1663 |
  | HAT-P-12b* | -0.07 (-0.13) | -0.28 (-0.51) | -0.21 (-1.32) | 54 |
  | WASP-166b | +0.07 (+0.16) | -0.02 (-0.04) | -0.09 (-0.41) | 912 |
  | WASP-80b | +0.02 (+0.06) | +0.09 (+0.22) | +0.07 (+0.26) | 745 |
  | HD 209458b* | -0.09 (-0.11) | +0.17 (+0.23) | +0.26 (+0.90) | 353 |
  | HD 189733b* | -0.04 (-0.10) | +0.18 (+0.43) | +0.22 (+0.90) | 406 |
  | GJ 3470b | +0.01 (+0.02) | +0.03 (+0.04) | +0.02 (+0.07) | 1815 |
  | TrES-4b* | +0.02 (+0.02) | +0.02 (+0.03) | +0.00 (+0.01) | 87 |
  | HAT-P-11b* | -0.13 (-0.13) | -0.15 (-0.16) | -0.02 (-0.05) | 96 |
  | LTT 9779b* | -0.06 (-0.05) | -0.06 (-0.05) | +0.00 (+0.01) | 113 |

  The last three rows rest on 114 to 118 posterior draws each, solved again from a cold start, and not on every row of the fit; the draws alone leave
  an error of 0.03, 0.05 and 0.01 dex on S/C [E, `records/retrieval_method_checks/final_fit_repeats/results/shifts_added_planets.csv`].

  S/C moves by at most 0.33 of its error. C/O moves most, down on most NIRSpec planets and up on NIRCam ones, so comparing C/O between the two groups carries this uncertainty.
- Near C/O 1.2 about a quarter of the prior draws that solve at solar C/O do not converge within the step cap and are rejected, mostly at low
  Kzz, so the prior is thinner there than its stated uniform shape [M, 52 of 70 draws on four planets].
- C6H6 and C2H6 reach mixing ratios of 1e-3 and 3e-4 at C/O above 0.9 in some draws and have no opacity table. C2H4, CN and C2 were added for
  the wider prior (at most 268, 334 and 115 ppm); CH3 and CH (27 and 15) stay out [M].
- Tint is a deep-temperature parameter, not a measurement of interior heat. For a cold deep column with strong mixing the 100 bar chemistry
  bottom is wrong: by 60-150 ppm for the column tested, and by more in the coldest corner of the prior ("The Tint floor"). Each result is
  reported with its posterior weight at T(100 bar) below 1450 K.
- The UV proxies are matched in Teff and ignore activity. WASP-107 is active. GJ 3470b's is GJ 15A, whose file has a likely artefact (S/O 0.2
  sigma, "Stellar UV").
  - The HD 189733 proxy (HAT-P-26) has 0.15-0.26 x the published flux below 200 nm.
  - The WASP-39 proxy (TOI-193) has 2.4 x at 10-121 nm and about 0.65 x at Lyman alpha and 122-200 nm [M].
- HSO has no line list. It reached 2.4e-4 in a withdrawn WASP-39b fit.
- CS2 is in every fit, but its table uses 296 K HITRAN lines with air broadening and has no hot bands. Its
  opacity at 800-2000 K is therefore incomplete, and a CS2 abundance is less certain than the others.
  - The run report's 1e-4 check for unmodelled species is too loose for CS2: a mixing ratio of 1e-5 adds about
    420 ppm at 4.5-4.7 um [M, vulcan-forward].
- The network has few reactions that destroy HSO (decided: unchanged for these runs, since the survey uses a published upstream network and no self-made one).
  - In `SNCHO_photo_network_2025.txt` HSO is a reactant in one listed reaction, HSO + M -> SO + H + M. Four others make it (HO2 + SH, HO2 + H2S, SH + O2, SH + NO2), and their
    reverses destroy it with OH, H2O, O and NO [M, the file]. Only the one with O is fast: about 1e-10 cm3/s at 600-1200 K, against 1e-16 or less for the others [M, from the network's
    rates and vulcan3's NASA9 data], and it needs free O. Reactions with H, SH and S, the channels OH + HSO -> H2O + SO and O + HSO -> OH + SO, and photolysis are missing.
  - WASP-39b, one model of its evening limb at 10 x solar and no fit, on the survey's wavelength grid (`dbin_12trans` 360) [M, `paper_figures/_build/so2_missing_reactions.json`]. Of the 134 reactions
    that photochem's `zahnle_earth` network has and ours lacks, seven stand out, all with HSO: H + HSO (three sets of products), S + HSO, SH + HSO, OH + HSO, and H2S + O -> H + HSO. Any one of them raises
    mean SO2 at 0.01-10 mbar by 11.3 to 11.9 %, all seven together by 11.6 %, and the other 127 together by 0.3 %.
  - An earlier test of three planets used VULCAN 3's stock wavelength grid, with nine added HSO reactions [reported, not rerun here]. HD 189733b and HD 209458b have not been redone on the survey's grid.

    | Planet | Largest share of the sulfur in HSO, before | Mean SO2 at 0.01-10 mbar, after |
    |---|---|---|
    | WASP-39b (evening limb) | 40 %, near 0.2 mbar | +11 % (+40 % at 0.2 mbar) |
    | HD 189733b | 11 %, near 0.45 mbar | +4 % |
    | HD 209458b (about 1540 K at 1 mbar) | not given | no effect |

  - **Effect on the fitted sulfur, all 15 planets** [M, `records/retrieval_method_checks/hso_reactions/`; an independent reading of the same solves agrees]. 24 random posterior
    draws a planet (48 on WASP-166b) were solved again from a cold start with eight HSO reactions added (photochem's seven and O + HSO -> OH + SO), and reweighted by the change in likelihood.
    - Largest shifts: WASP-166b S/O -0.13 +- 0.05 dex (0.29 sigma), S/C -0.09 +- 0.03 and S/H -0.11 +- 0.05 (0.34 sigma); WASP-96b about -0.07 +- 0.03 in all three (0.11 sigma). NGTS-2b and HAT-P-30b
      move by up to 0.14 dex, within their errors and 0.13 sigma. WASP-15b's S/O goes up, by 0.08 +- 0.05 (0.11 sigma). WASP-39b: S/O +0.01 +- 0.03, S/H +0.02 +- 0.02 (0.16 sigma).
    - Single draws do change: ln L falls by up to 9 on HAT-P-1b and 7 on WASP-39b, and the same draws solved cold on the fit's own network do not. The fits hold enough other draws
      that keep their likelihood at the same S/O.
    - A first-order reading of the same draws (the covariance with the change in ln L) gives up to 0.6 sigma: WASP-39b S/H +0.08 dex, WASP-166b S/O -0.20. It holds only while ln L changes by less than about 1;
      where a draw falls by 4 to 7 it counts more weight than the draw had, so the reweighted values are the ones to use. On 24 draws WASP-166b's S/O read -0.30 this way, two thirds of it from one draw.
    - That draw (S/O 0.6 x solar, almost no mixing) falls by 4.6 because the added reactions raise its CH4 at 1-10 mbar by 57 %, not because of a sulfur gas: the new CH4 alone costs 5.5. In the next two it is SO2.
      With the added reactions this draw has two steady states, each unchanged over ten restarts, and falls by 2.1 or 4.6 depending on the start; on the fit's own network it has one. The other state moves WASP-166b's reweighted shifts by under 0.01 dex.
    - 14 of the first 360 solves were not certified; 11 of those fail from a cold start on the fit's own network too.
    - Limits: a reweighting sees only compositions the finished fit already holds, on 24 draws, and HSO's own absorption stays out. No fit was run with the added reactions.
- The UV cross sections are for room temperature in every layer (decided; reason under "Chemistry, radiative transfer, temperature").
  - The hot tables are worse for SO2 and doubtful for NH3 (the ExoMol 2020 paper lists its "562 K" data at 289 and 296 K). For CO2, H2O, SH, H2S, COS and
    CS2 they are better than the room ones for hot layers: CO2 absorbs 100 times or more as much above 195 nm at 600 K. So this is a known error, not only a noise term.
  - Effect of all eight hot tables at each layer's temperature, in posterior sigma [M, with errors; all from earlier fits, HD 209458b and HAT-P-12b from unfinished runs]:

    | Planet | O/H | C/O | S/O | Kzz |
    |---|---|---|---|---|
    | HAT-P-12b | -0.14 | -0.07 | -0.58 | -0.34 |
    | WASP-166b | -0.08 | +0.33 | +0.04 | -0.08 |
    | WASP-15b | -0.02 | +0.16 | +0.12 | -0.07 |
    | HAT-P-30b | +0.17 | -0.14 | -0.03 | +0.09 |
    | NGTS-2b | +0.11 | -0.12 | +0.24 | -0.06 |
    | WASP-96b | -0.06 | +0.12 | +0.18 | -0.05 |
    | HD 209458b | -0.21 | +0.11 | +0.20 | -0.06 |
    | HAT-P-26b | -0.19 | -0.08 | -0.04 | +0.17 |
    | WASP-80b | +0.11 | -0.05 | -0.07 | +0.15 |
    | HD 189733b | -0.02 | 0.00 | -0.07 | +0.09 |
    | GJ 3470b | +0.04 | 0.00 | -0.01 | 0.00 |
    | TOI-1130b | +0.02 | -0.02 | -0.04 | 0.00 |

    WASP-39b, WASP-107b and HAT-P-1b change too much to reweight, so their shifts are not known without a fit that uses the hot tables. WASP-39b's mean spectrum moves by -104 to
    +56 ppm. At the most affected wavelength its spectrum moves by about 125 ppm, nearly all of it from the six better tables (SO2 alone: 16 ppm) [M]. The 5 ppm of Venot et al. 2018 (CO2 on warm Neptunes, no sulfur) is not a guide to it.
  - SO2 alone against the six better tables: largest change of a row's spectrum in ppm, median of 15 or 16 posterior rows [M]:

    | Planet | Only SO2 hot | Other six hot | Median bin error |
    |---|---|---|---|
    | WASP-39b | 16 | 136 | 74 |
    | WASP-107b | 20 | 11 | 42 |
    | HAT-P-26b | 24 | 11 | 54 |
    | HAT-P-12b | 7 | 29 | 75 |

    Only WASP-39b has rows where the change passes the error of its own bin; there the CO2 band at 4.3 um falls by 121 ppm (error 82 ppm).
- Every ratio is quoted against solar values (Lodders 2020), not the host star's (the maintainer decided).
  - The fit is in absolute abundances, so the reference is a division after the run [M, code].
  - Of 46 saved papers that report a composition, 23 quote solar only and 11 use a measured host C/O or C and O.
    None normalises sulfur to a measured host sulfur [I].
  - Host sulfur is measured for about 9 of the 15 hosts checked (the sample and the two planets
    removed). Sources differ by up to 0.55 dex in [S/H] - [O/H],
    against a 0.20 dex error on WASP-39b's S/O [M]. One homogeneous source for every host would be needed.
  - Record: `extensive_methods.md` "What the papers on each planet did".
- The likelihood of the earlier runs is diagonal; the run files now name an error matrix ("Noise shared between wavelength bins").
- NIRCam bin errors are partly shared across wavelength. The channel residuals of every NIRCam visit correlate
  across wavelength (mean r 0.18-0.41, neighbours 0.24-0.54; NIRSpec, SOSS and MIRI 0.01-0.04) and the white
  light scatter is 2.6-6.7 times the pipeline error: leftover 1/f noise along the dispersion direction, which no
  Stage 1 or Stage 3 step behind the earlier spectra removes [M]; since the full rerun a row median is subtracted, and these numbers are from before it. The free offset per group takes only the flat
  part. The diagonal errors understate the error of a NIRCam slope, by a factor of 1.2 to 2 in three separate
  estimates that disagree on F322W2, and that of a feature 5 bins wide by about 10-25 % [E]. A common-mode term on GJ 3470b
  F322W2 moves no depth (at most 3.9 ppm, 0.07 of an error) and shrinks the bin errors to 0.76 and 0.85 of ours [M, `records/reduction_checks/nircam_common_mode/analyse.log`]. The term is not used;
  the error matrix of the new fits takes its place (`records/retrieval_method_checks/shared_noise/`).
- A kept bin can be mostly masked: the static-flag and published masks remove columns inside a bin, and the 50 %
  coverage rule counts only the extracted spectrum's ends. The worst are WASP-107b SOSS near 1.10 um (91 % of its
  columns masked), WASP-39b SOSS near 2.54 um (80 %) and order 2 near 0.72 um (69-76 %); the depth is labelled at
  the bin's centre but samples part of it [M, `records/reduction_checks/masked_columns/check_masks.log`]. Every
  masked visit's products lack exactly their masked columns, no more [M, same].
- Our F322W2 spectra lean the same way against the published ones: all six slopes of ours minus theirs are
  positive (+10 to +74 ppm/um, mean +45, about 70 ppm across the band) [M, each `compare.json`].
  The slope traces, made on the light curves before the full rerun, put most of it on the reference's limb darkening, except on HD 189733b (the published pipeline itself), so the shared element is probably our fixed MPS-ATLAS
  rule [I]. Our light curves prefer our coefficients over
  the references' where tested, but want a small drift from them on cool hosts (`records/reduction_checks/ld_drift_rule/`) [M]. F444W is mixed; near the SO2 band at 4.05 um
  its tilts are at most 13 ppm across 0.1 um [M].
- The mass is sampled, with a normal prior at the most precise published value and its error (decided). A mass 1 sigma
  higher in the radiative transfer, with the chemistry held, moves the model's CO2 band by 131 ppm (3.9 sigma) and SO2 by
  15 ppm (0.5 sigma) on WASP-39b [M]. Cutting the 15 final posteriors to the published mass moves S/C by at most 0.28 sigma and S/O by at most 0.21 on the eleven planets with 500 or more samples left (both WASP-39b).
  HAT-P-12b (125 left), HD 209458b, NGTS-2b and WASP-15b are not settled (`records/retrieval_method_checks/final_fit_repeats/`).
  - What published retrievals do: of 43 JWST papers with a free retrieval, 22 fix the mass in every code (10
    say so; for 12 it is implied by a prior table with no mass or gravity), 14 sample the mass or gravity in
    at least one code, and 7 do not say [M, `records/retrieval_method_checks/mass_treatment/`:
    `mass_treatment.csv`, `make_mass_treatment.log`]. Of the 14: a Gaussian prior on log g in 6, a Gaussian
    prior on the mass in 3 (among them Tada et al. 2025, with the same radiative-transfer code), a uniform
    prior of +-5 % on the mass in 2, a wide uniform prior on log g in 4 (one paper is in two groups).
  - Papers on the sample's own planets that sample it: Kirk et al. 2025 (WASP-15b), Claringbold et al. 2026
    (HAT-P-30b), Mayo et al. 2025 (WASP-166b), Fairman et al. 2026 (NGTS-2b), Tada et al. 2025 (WASP-39b).
    Kirk et al. report that a Gaussian mass prior "made no difference" to their posteriors.
  - The retrieval code samples the mass (`infer_lnM`) with a normal prior in the mass itself, cut at zero,
    and one sampled value sets the gravity of the chemistry and of the radiative transfer [M, vulcan-retrieval
    `7b01b78`, `docs/method.md` "Parameters"]. No paper on disk samples gravity inside a kinetics retrieval [I].
    - The temperature profile keeps the published mass. Gravity enters it only with the sampled opacity, so a
      mass ratio m is the same profile at an opacity m times larger: at most 0.08 dex for NGTS-2b's 16.9 %
      error, the largest of the sample [I].
    - The chemistry holds its radius near 1 bar and the radiative transfer holds the sampled reference
      radius, so the two gravities agree in GM, not at every pressure. The size of this is not measured.
    - All 18 specs sample the mass.
  - The fit mass against other sources: the Archive composite differs by 4.1 of our sigma for HAT-P-30b, 3.1
    for HD 209458b and 2.7 for WASP-15b, and by at most 1.1 when both errors are combined [M,
    `mass_sources.csv`].
- S/O may be only a limit for the three planets above 1500 K: HAT-P-30b, NGTS-2b and WASP-15b. In the final fits it
  reaches the low end of its prior ("Reporting") on seven planets. 95 % of it lies below 0.39 x solar on WASP-166b, 3.2 on HD 209458b, 3.7 on WASP-15b, 3.8 on WASP-96b, 24 on TOI-1130b and 28 on NGTS-2b.
  On HAT-P-30b it reaches both ends [M].
- Kzz is one constant, for every height and every species. Circulation models give a Kzz that rises with height (as P^-0.5 for HD 209458b;
  Parmentier et al. 2013) and with temperature, and that differs by species (Komacek et al. 2019; "Literature across planets"). A profile that
  varies with pressure is not tested.
- WASP-107b may need a spot term, which no fit has: its O/H may be too high ("Starspots"). Its composition also depends on leaving its NIRISS spectrum out ("Changes and data left out").
  Its O/H also depends strongly on which reductions are fitted: published spectra give lower values with the same model. NIRCam and NIRSpec disagree in shape at 2.8-3.7 um, where the fit uses NIRSpec alone. The quoted error does not include this. GJ 3470b breaks the host, mass and temperature cuts.
  Every result is given with and without both.
- GJ 3470b's sulfur depends on the reduction. The published spectrum has a larger bump at 3.9-4.15 um than ours and gives an S/C about ten times higher with the same model. The cause is not known, and the quoted error does not include it.
- HAT-P-1b's NRS2 spectrum tilts by about 70 ppm from end to end against the published Eureka! one, for no known cause. The same paper's Tswift spectrum agrees with ours. Its fitted ratios depend strongly on it: with the published Eureka! spectrum S/C is much lower and O/H higher ("Checks").
- A single planet's S/C can move a lot with the reduction, and the quoted error does not include this. HAT-P-1b, GJ 3470b, HAT-P-12b and HD 189733b move out of their quoted 68 % range, and LTT 9779b moves far inside a wide one ("Checks", published spectra in place of ours).
- How the sulfur is shared among its gases is a prediction of the chemistry. Much of it sits in S2, S and HSO, which our spectra do not measure, so S/C rests on the model for that part. Fits with constant gases do not test it ("Checks", constant gases in place of the chemistry).
- HD 209458b's O/H depends on the lower limit of C/O, 0.025. In the final fit 35 % of the weight lies below C/O 0.05, and O/H is higher there (6.9 against 3.7 x solar). A solved atmosphere below the limit, with C/O 0.003 and O/H 28 x solar, fits as well as the best
  sample of the final fit (best ln L 818.5 against 818.2) [M]. The quoted error does not include such atmospheres.
- HAT-P-11b's light curves have a small ramp in the first 20 minutes on NRS1 that our model does not hold. Leaving that part out makes the depths about 7 and 4 ppm larger on the two visits, equally at all wavelengths and at most 0.4 of a bin's error [M, eight channels, one test]. The detector's free offset takes a flat shift.
- LTT 9779b's irradiation temperature sits against the lower limit of its prior (1106 K), with 44 % of the weight in the lowest 5 % of the range [M]. A lower limit might change its composition; no such fit was made.
- Sixteen of the 18 fits ran with numpy 2.2.6, HAT-P-11b and LTT 9779b with 1.26.4 [M, the certificate of each run]. No effect on a result is known; the two versions were not compared on one fit.
- HD 209458b's MIRI visit holds a partial transit, fitted with the planet's orbit held fixed; its mid-transit comes from our own full NIRCam transits of the planet.
- WASP-96b's cloud slope pressed its prior limit of 6 in the earlier fit: up to 12, the limit of the new fits, O/H moves by +0.29 and S/O by -0.25 sigma.
- The HD 189733b H2S band can shift by -20 ppm at typical spot coverage [E]. The paper names the planets whose
  papers never tested for unocculted spots ("Starspots").
- A free offset per group absorbs a constant difference between modes only.
- The sampler can miss a separate posterior peak narrower than about 1 % of a prior's width.
- The survey keeps vulcan3's `N + CS -> S + CN` row over upstream's reverse. On 528 cold prior draws the worst bin
  moved 2.69 sigma (WASP-39b) and 10.3 sigma (WASP-107b), with most draws unchanged [M]. An HCN uncertainty is stated beside any result that rests on HCN (the
  maintainer decided).

## Decided, not reopened

- These choices are settled:
  - the sampled mass, with the published error as its prior;
  - no error inflation in the retrieval;
  - no cloud fraction and no spot term, with a caveat on WASP-107b ("Starspots");
  - solar reference abundances;
  - one reduction framework (a second one is not planned for now);
  - the Guillot profile;
  - the 2025 SNCHO network;
  - 100 RT layers from 10 bar to 1e-8 bar;
  - `count_max` 10000 and rtol 0.2;
  - warm starts;
  - offsets of +-600 ppm;
  - the wide Tirr prior;
  - the host UV and cloud rules;
  - one 83 deg column.
- Proposals that were not adopted and runs that were decided against are not listed here.
- The earlier drafts, the decisions log, the referee review (17 points) and the outside reviews are in git
  history (`git show 3d73562:methods/drafts/<file>`). The long version of this file is at commit `67deb8c`.

## Reduction settings and their sources

Every setting of the in-house reductions (Eureka! 1.4, jwst 2.0.1, CRDS pmap 1535) with its source. This
section must match the code in `code/reduction_pipeline/`: a changed setting is changed here in the same
commit.

The tables below are the HAT-P-30b known-answer reduction; the survey targets (`run_queue.py`) use the same
settings for G395H with the changes in "Survey reductions" at the end, which also holds the G395M table. Each
other mode gets its own table of every setting below "Survey reductions", written when its templates are
committed: NIRCam F322W2 and F444W, MIRI LRS and NIRISS SOSS each have one. The settings shared by every
mode (orbit, error term, ramp, start trim, spot windows, limb darkening, bins, pass bar) are in "Survey
reductions".

Paths in this section: a bare file name is in `code/reduction_pipeline/`; other paths start at the folder's
top.

Source key: R = the BOWIE-ALIGN HAT-P-30b paper, section 3.1,
D = Eureka! demo template default
(the template in `templates/` is the Eureka! demo file with only the listed keys changed),
C = our choice where that paper and the demo give no value, P = per-target table (`targets.toml`).
U = a fix that Eureka! made after release 1.4, applied here to 1.4 by `reduce.py`,
F = a value on which every published BOWIE-ALIGN control file agrees (HAT-P-30b, WASP-15b, TrES-4b),
B = the control files of the baseline reduction (WASP-15b, Zenodo record 14779026); where its NRS1 and NRS2 files
differ, the NRS1 value, used for both detectors,
T = our value, kept where a test shows the baseline's value defective; the test is named.
W = the WASP-80b NIRCam control files, the NIRCam baseline (Triantafillides et al. 2026, Zenodo 25105532, the
long-wave files in `F322W2_ECFs/` and `F444W_ECFs/`),
E = the ERS WASP-39b F322W2 files (Ahrer et al. 2023, `records/reduction_recipe_notes/public_control_files/
ERS_NIRCam/`) as the NIRCam pilot ran them: Stages 1-3 those files with the changes `NEEDED` in
`records/reduction_checks/baseline_nircam/pilot_f322w2/scripts/run_stage.py`, Stage 4 the R100 file of Zenodo
10161743; the pilot ran no Eureka! Stage 5 (`records/reduction_checks/baseline_nircam/pilot_f322w2/`),
L = a rule of `methods.md` for every visit,
1.4 default = the value Eureka! 1.4 takes for a key the file leaves out (its `s1_meta.py` to `s5_meta.py`).
The tests are in `records/reduction_checks/baseline_w15/setting_steps_compare.log` unless another record is named.
`records/reduction_checks/baseline_w15/resolved_settings.log` lists the Stage 1-4 settings that still differ from
the baseline after Eureka!'s defaults. It does not compare the stellar parameters, the wavelength limits or the
column list (`stellar_step.log` beside it measures the first: a constant 7 ppm on WASP-15b).

### Stage 1 (per detector, start from uncal)

| Setting | Value | Source |
|---|---|---|
| jump_rejection_threshold | 6.0 | T. The baseline's NRS1 file has 15 and its NRS2 file 10; its images lack cosmic-ray flags in the last 165 integrations ("WASP-15b baseline", `errors_found.md`) |
| bias_correction / bias_group / bias_smooth_length | smooth / 1 / 30 | R "group 1, smooth, window length of 30 pixels" (Eureka! applies it across integrations) |
| grouplevel_bg, bg_deg | True, 0 | R "group-level column-by-column background subtraction"; zero-order from sibling BOWIE-ALIGN papers |
| p3thresh, bg_method | 3, median | B (the NRS2 file has 5: 21 ppm rms on NRS2 bins) |
| masktrace, expand_mask | True, 8 | B. 10 moves NRS2 bins by 26 ppm rms and raises the scatter by 1 % |
| bg_y1, bg_y2 | 16, 16 | B. Eureka! ignores both when the trace is masked |
| window_len | 11 | D |
| ignore_low | 600 (NRS1), none (NRS2) | B for NRS1; T for NRS2: 600 holds the trace mask at its column-600 position over columns that hold light there ("The four settings adopted from the published control files", arm `ignlow`) |
| maximum_cores | `ncpu` of `targets.toml` (16; 18 or 32 in some of the runs) | machine limit; it can change cosmic-ray flags |
| everything else (saturation, refpix, linearity, dark, ramp fit OLS_C, gain scale) | | D |
| jwst and CRDS | jwst 2.0.1, context pmap 1535 (current at run time) | installed environment; the paper used jwst 1.12.2, pmap 1253 |

### Stage 2

| Setting | Value | Source |
|---|---|---|
| skip_photom | True | R "we skip the photom_step" |
| skip_flat_field, skip_extract_1d | True | D (the paper does not state the flat field) |
| skip_wavecorr | False | F. It changes no bit of the HAT-P-30b spectrum |
| slit_y_low, slit_y_high | None, None | B. The cut-out is the whole 32-row subarray |

### Stage 3

| Setting | Value | Source |
|---|---|---|
| Extraction | optimal (Horne), curvature correct | R, D |
| spec_hw | 4 | R "aperture half-width of 4 pixels" |
| bg_hw | 8 | B (the HAT-P-30b NRS2 file has 10) |
| bg_deg | 0 | B (the NRS2 file has -1, which returns NaN in Eureka! 1.4; 0 lowers the NRS2 scatter by 3 %) |
| bg_thresh, p3thresh | [5,5], 5 | R "5-sigma threshold ... along both the time and spatial axes" |
| bg_method | median | C (R says "5-sigma"; demo is mean; sibling papers say "x median") |
| xwindow | [600, 2040] NRS1, [5, 2040] NRS2 | B for NRS2 and the end column. NRS1 starts at 600, as in the HAT-P-30b file: the baseline's [5, 2040] adds columns with no light |
| ywindow | [1, 30] | B |
| src_pos_type, fittype, median_thresh, window_len, p5thresh, p7thresh, ff_outlier | gaussian, meddata, 5, 20, 10, 60, False | B. Eureka! does not use `p5thresh` with `meddata` |
| Gain map | cut at `SUBSTRT_science - SUBSTRT_gain`: `reduce.py` repairs Eureka! 1.4's cut when Stage 3 starts (`repair_gain_map_cut`) | U. Eureka! 1.4 adds 1 to both starts, so the map lands one row and one column off and a good pixel gets its neighbour's gain. Eureka! removed the `+ 1` after 1.4 (its issue 901), and jwst's `reffile_utils.get_subarray_model` uses the plain difference. Evidence: `records/reduction_checks/outlier_bins/` |
| Median-frame outlier test (`median_thresh` 5, `window_len` 20, five passes) | runs on every row: `reduce.py` repairs Eureka!'s clip call when Stage 3 starts (`repair_median_frame_clip`) | C. As shipped (Eureka! 0.10 to 1.4 and its main branch) the call clips each row with `np.ma.median` and `np.ma.std`; astropy hands them NaN at masked pixels, every NIRSpec row holds a masked pixel, so the test changes no pixel and an unflagged hot pixel stays in the extraction profile. Eureka!'s issue 903 reports the same and proposes this change; its developers keep the shipped statistics as their default. Crouzet et al. 2025 find bad pixels the same way (a running median along rows). Evidence: the same record |

### Stage 4

| Setting | Value | Source |
|---|---|---|
| Bins | the 30 (NRS1) and 31 (NRS2) published R=100 bin edges, via `wave_input`; the last NRS2 bin (5.154-5.205 um) is under half covered and is dropped, which leaves 30 | task |
| White-light band | 2.763-3.724 um (NRS1), 3.824-5.154 um (NRS2) = extreme edges of the kept bins | C (the paper gives no band) |
| clip_binned, sigma, box_width | True, 5, 5 | sigma: T (the baseline's products show 3 sigma, which patches its missing cosmic-ray flags); box: B, as in its products |
| maxiters, boundary, fill_value | 10, fill, mask | B |
| mad_sigma, mad_box_width | 7, 21 | T, the column rule: Eureka! 1.4's defaults. The baseline's Eureka! has no column test ("Bad detector columns") |
| mask_columns | each column with a pixel flagged DO_NOT_USE in every integration within one row of the trace, and the column on each side (`static_flag_neighbours` 1); `reduce.py` lists them from the Stage 2 files when Stage 3 ends (`static_dq_columns`) and saves the list in the Stage 3 record. The trace row of a column is its brightest row, smoothed by a running median over 21 columns (mirrored at the window edges) | T, the column rule. No column is masked by hand |
| Limb darkening | ExoTiC-LD, MPS-ATLAS set 1, quadratic (`exotic_ld_grid custom`, `custom_si_grid` the host's model file from `prefetch_ld.py`) | T, decided: `records/reduction_checks/ld_grids/`. The paper uses the Stagger 3D grid |
| Teff, logg, [Fe/H] | 6304 K, 4.36, 0.13 | P (pscomppars; equals paper Table 1) |
| minmu | 0.1 | B (its files leave the key out; the code default). With 0.1 the HAT-P-30b spectrum sits +1 and +6 ppm from the published one |
| ExoTiC-LD grid point | interpolated to the host's Teff, logg and [M/H] (ExoTiC-LD `trilinear`) | T, decided: `records/reduction_checks/ld_grids/`. Eureka! 1.4 alone takes the nearest node |
| Band integration | Each bin's own band, integrated whole: `ld_repairs.py` `repair_ld_bands` computes each bin as a one-bin grid, because Eureka! 1.4 runs a band to the next bin's lower edge; on a contiguous grid this gives the shipped bands, and a gapped grid is allowed. `repair_ld_integration` then integrates each band whole, each model row held over its own interval (edges built from 9000 A) and the throughput linear on its whole file, because ExoTiC-LD 3.2.1 cuts a band to its first and last throughput sample and model row (`errors_found.md` item 23). Every mode. A bin with no model row within 0.025 um of its centre is refused (`LD_MAX_ROW_DISTANCE_UM`). Limitation: the model's coarse rows leave up to 17 ppm (0.48 bin errors) on SOSS against Stagger | T: `records/reduction_checks/ld_band_soss_miri/step_repair/`; Kostogryz et al. 2022, 2023 (the rows are interval means) |

### Stage 5

| Setting | Value | Source |
|---|---|---|
| Fit | emcee, `lsq_first True`, batman_tr + polynomial | R |
| Systematics | c0 (offset) + c1 (slope in time), Normal priors N(1, 0.05) and N(0, 0.01) | R for form; F for the priors |
| lsq_tol | 1e-6 | F |
| White-light free | rp, t0, a/R*, inc, c0, c1 | R |
| Fixed | period 2.8106 d, e = 0, omega = 90 deg | R |
| Spectroscopic | a/R*, inc, t0 fixed to that detector's white-light median (`white_fixed`); rp, c0, c1 free | R |
| Limb darkening | both u1, u2 fixed to the Stage 4 values per bin | R |
| Error term | none (no scatter_mult) in the HAT-P-30b run | R "three free parameters"; the survey adds one (see "Survey reductions") |
| Prior on Rp/R*, white and spectroscopic fits | Normal, N(catalogue Rp/R*, 0.01) | F for the form and width; C for the centre (the files hold a rounded catalogue value) |
| Priors on the orbit in the white-light fit | uniform; bounds in "Survey reductions" | C |
| Starting values | pscomppars: P, T0, a/R*, inc, Rp/Rs | P |
| Walkers, steps, burn-in | 50, 6000, 2000, for white and spectroscopic fits: the paper's walkers, twice its steps so every kept Rp/R* and orbit chain is over 20 autocorrelation times (WASP-94Ab NRS2 was 15 at 2000 kept); products made before this change used 3000 and 1000. HAT-P-11b's two visits take 12000 steps in white light (`white_nsteps`): the NRS2 inclination chain of visit 1 was 19 at 6000 [M] | R (walkers), ours (steps) |
| ncpu (emcee) | 1 | C (a 32-process pool ran at the same speed, about 30 steps/s) |

### Wall time and disk

Two detectors, CPUs 24-55. Stage 1 and 2 are the jwst pipeline with 32 worker processes. Stage 5 of the two detectors
ran at the same time (one process each). Disk is the size of the target folder, sampled every 20 s (the stage-end value
is in `data/inhouse_reductions/HAT-P-30b/stage_log.jsonl`); it includes the 5.9 GB of uncal files. Not in it: CRDS cache
168 MB (/scratch), ExoTiC-LD data 17 MB.

| Stage | NRS1 wall | NRS2 wall | Peak disk (target folder) |
|---|---|---|---|
| Download (6.3 GB, MAST) | about 12 min (13:58-14:06) | | 6.3 GB |
| 1 | 9.7 min | 8.7 min | 10.0 GB (NRS2) |
| 2 | 0.3 min | 0.3 min | 11.2 GB |
| 3 | 0.7 min | 0.9 min | 11.3 GB |
| 4 | 0.6 min | 0.5 min | 11.5 GB |
| 5 (white + 30 or 31 bins) | 66 min | 67 min | 11.8 GB (overall peak) |

One NRS1 Stage 5 start with a 32-process pool was stopped after 6 channels (about 17 min) and restarted with one
process. Its log is `data/inhouse_reductions/HAT-P-30b/run_nrs1_s5_pool32_aborted.log`.

### Survey reductions (run_queue.py)

Sources as above, plus M = maintainer decision. Changes from the HAT-P-30b run, for G395H and G395M alike:

| Setting | Value | Source |
|---|---|---|
| Visits | one transit each: WASP-39b 1366/3, HAT-P-26b 1312/3, TOI-1130b 3385/2, WASP-96b 4082/1, HAT-P-30b 3838/5, WASP-15b 3838/4, WASP-94Ab 3154/1, NGTS-2b 3838/3, HAT-P-1b 5924/8 (G395H); HAT-P-12b 1281/2, WASP-166b 2062/3 (G395M, NRS1 only). WASP-107b 1224/3 (G395H). WASP-127b 2437/1, a reserve, is listed under `[[excluded]]` (manifest `reduce = no`); its target table is kept for a later addition and gives the excluded row its ephemeris | M; `manifest.csv` holds the phase check and the visits refused |
| System and stellar parameters | pscomppars (P, T0, a/R*, i, Rp/R*, Teff, log g, [Fe/H]); T14 from the archive pl_trandur | P |
| CRDS context | pinned to jwst_1535.pmap | C (same as HAT-P-30b) |
| Error term | `scatter_mult` free per light curve, Normal N(1.1, 1), start 1.1 (F), in the white and every spectroscopic fit | M; as records/reduction_checks/HAT-P-30b_checks/test1_error_multiplier (0.25/0.32 sigma from the published spectrum). The published WASP-15b and TrES-4b fit files also have it free (`records/reduction_recipe_notes/public_control_files/bowie_align_settings.log`) |
| Orbit | each detector fitted alone, as BOWIE-ALIGN's Eureka! fits, then one a/R* and i per planet from all its detectors ("Orbit"): Eureka!'s own white-light fit (`white_fixed` on t0, a/R*, i) on the Stage 4 science light curve, run by `white_fit.py` with every channel skipped; Rp/R*, c0, c1, scatter_mult free; LD fixed to the Stage 4 white values; `lsq_first`, then emcee 50 walkers, 6000 steps, 2000 burn-in (`targets.toml` `[defaults]`) | M (per detector, per visit); R (fit and chain) |
| Tilt events | listed per visit in `targets.toml` (`tilt_events`: the first affected integration, the number of integrations removed, and the source). So far WASP-39b 1366/3: Alderson et al. 2023 report the event and their Eureka! fit removes "the three integrations during the tilt event"; they give no integration number, and 270 is where this reduction's white light curve drops, so integrations 270-272 are removed (`manual_clip`); and TOI-1130b SOSS 3385/4, integration 217, provisional (Barat et al. 2026 date a kink to about 60546.56 MJD; "Tilt events"). Each event is a flux step from its first integration on (`step`, free, uniform +-0.1). `steptime` is fixed there: with the event's integrations removed, any step time inside them gives the same model, so fitting it (as the KELT-7b paper does, without a clip) would change nothing. Before the fit, the Stage 3 trace width (`centroid_sy`) of each detector is screened: with M_k the median of the k-th block of 15 integrations from a candidate (M_-1 ends there), step = 1.5 (M_0 - M_-1) - 0.5 (M_1 - M_-2), significance = abs(step) / (sigma_pt sqrt(5/15)). A step above 8 that is not listed stops the target (WASP-39b NRS1: 11.6; largest on a visit with no reported event: 5.7 on G395, WASP-166b, and 7.5 on the other modes, HD 189733b F444W) [M, each `orbit.json` `tilt_screen`]. The width does not see every event: the listed WASP-39b event scores 3.5 on NRS2. So after the fit the same statistic is run on the white-light residuals (data less model), and a step above 7 stops the target for a look (WASP-39b with its step fitted: 4.2 and 5.1 on the current products; with the step left out of the model: 36.8 and 22.7)  The screens only stop a visit and do not show that it has no event: they do not see the first and last 30 integrations, a step under about 800 ppm, or a listed integration that is a few integrations off. Eureka!'s white-light figures of every visit are looked at as well | M (follow the paper); C (the two screens, their limits, the +-0.1 step prior) |
| Tilt events in spectroscopic fits | `run_myfuncs [batman_tr,polynomial,step]`, `steptimeN` fixed at the first listed integration, `stepN` free per channel, uniform +-0.1, the same integrations removed | M |
| Spectroscopic fits | a/R* and i `fixed` to the planet's shared orbit, t0 to that detector's own (`orbit.json`); rp, c0, c1, scatter_mult free; LD fixed | R |
| Ramp | `expramp` (1 + r0 exp(-r1 t)) only on the visits listed with `ramp = true` and a `ramp_source` in `targets.toml` (`load_settings` refuses a ramp with no source): HD 189733b F322W2 and F444W, and all five MIRI visits by one rule for the mode ("Light curves"). One white-light fit per detector, with the ramp where listed; r0 uniform +-0.05 (start 1e-4), r1 uniform 5-100 per day (start 30), both free in the white light and in every channel, the channels starting r1 at the white-light median. The chain, radius and prior-edge checks apply to the white-light fit, with r1 refused within 1 % of the prior width from either bound, as a/R* is, and the pass bar refuses a channel whose median r1 does the same (`compare.py`) | the visit's paper; the r1 bound Powell et al. 2024's WASP-39b MIRI file; r0's uniform +-0.05 is ours (Powell's file has N(0, 0.1), the WASP-80b MIRI file N(0, 0.05)); the fitted r0 is 0.004 (WASP-39b) and 0.002 (WASP-80b), far inside either; the MIRI rule from Triantafillides et al. 2026 (`ramp_source`); the form as Eureka!'s `expramp` |
| Start trim | `start_trim_s` per mode, elapsed time from the first integration: G395 0, NIRCam and MIRI 1800 s (see "Where a setting comes from"). With a tilt event as well, the step time counts from the first kept integration, as Eureka!'s `StepModel` does after `manual_clip`; an event that starts before it is refused | C, B |
| Spot-crossing windows | `spot_windows` per visit in `targets.toml` (BMJD_TDB start and end, with the source), removed with `manual_clip`; WASP-107b 1224/3: 60118.457165-60118.465285, integrations 800-836 of the Sing et al. 2024 record; WASP-80b F444W and MIRI from the Triantafillides et al. records ("Light curves") | ours; the windows from the papers' records |
| Integrations a paper removed for another reason | `removed_integrations` per visit in `targets.toml` (first integration counted from 0, number removed, source), removed with `manual_clip`, no step fitted. WASP-107b F444W 1185/9: 475-489, the noise spike Welbanks et al. 2024 remove (their Stage 5 file clips [[475,490]]) | the visit's paper |
| Integrations with a near-zero error | removed from the white fit and both grids: any integration whose Stage 4 error, in any channel or the white light, is under `LOW_ERROR_FRAC` = 0.5 of that channel's median over time (`reduce.py` `low_error_integrations`); more than `MAX_LOW_ERROR_INTEGRATIONS` = 3 stop the visit; listed in `orbit.json`. A whole-frame jump that leaves one group gives a near-zero error and, in Eureka! 1.4, an enormous weight: WASP-107b SOSS integration 443. Every other integration of every visit on disk is at least 0.908 of its channel's median (`records/reduction_checks/WASP-107b_checks/soss_bar/`) | ours (measured) |
| Orbit priors | a/R* uniform 0.6-1.4 x catalogue; i uniform 75-90 deg; t0 uniform over the data span less T14/4 at each end (about +-2.5 h or more around the visit centre: wide enough for TOI-1130b's TTVs) | C |
| t0 start | catalogue ephemeris; TOI-1130b from its MAST x1dints (2460543.0656 BJD_TDB; `ephem_check/`), because the catalogue ephemeris misses this visit by 44 h | C |
| Guards on the white-light fit | Rp/R* within 30 % of the catalogue, a/R* and t0 off their prior bounds, kept chains of Rp/R*, t0, a/R* and i (Rp/R* alone on a fixed orbit) at least 20 integrated autocorrelation times long by emcee's estimate, else the target fails (the estimate saturates: a chain that does not mix at all still scores 9.5, so the floor is twice that; measured: 24-127 for white-light fits, at least 21 for channels). `compare.py` applies the floor to the Rp/R* chain of every sampled channel. Ramp, baseline, step and error-multiplier chains are recorded per parameter in `orbit.json` and `compare.json`, not gated (`reduce.py` `CHAIN_GATED`); any chain with no finite positive autocorrelation time stops the fit | C |
| Bins, G395H | the HAT-P-30b published R100 edges (30 NRS1, 31 NRS2) for every planet; the last NRS2 bin is dropped by the coverage rule | M |
| Bins, G395M | constant R = 100 (edge ratio 201/199) from 2.88 um: 58 bins to 5.144 um | M (R = 100), C (range) |
| Pass-bar grid | Stage 4 runs a second time on the published spectrum's own bin edges; bins less than half covered are dropped; the bins are fitted by least squares, or by the sampler on a detector with a ramp ("Accepting a spectrum") | C (exact bin match) |
| Pass bar | per detector after one weighted constant depth offset: median abs(diff)/sigma < 0.5, under 5 % of bins beyond 2 sigma, median error ratio (ours/published) in [0.7, 1.4]; sigma = quadrature sum of both errors; the weighted straight-line slope of the residual against wavelength within 3 of its error, that error being the fit's error times sqrt(chi-square per degree of freedom about the line) (numpy `polyfit(cov=True)`), since the two reductions share photons and the quadrature errors overstate the scatter (chi-square per degree of freedom 0.02-0.40 on the ten visits). Fewer than 4 compared bins, a non-finite depth, a non-positive error or a zero scatter is refused. A failed group makes compare.py exit non-zero, so the target is marked failed, not done. A detector with a `not_compared` reason in `targets.toml` gets no published-grid Stage 4-5, is written and not judged, and the spec builder refuses its file (TOI-1130b SOSS order 2 and WASP-107b G395H NRS2); a target needs one compared detector | M |
| First visits as the test | WASP-39b's four visits, one per mode, are fitted first. Until `trial_check.py` passes them the others only go through the download and Stages 1-3. Against the spectrum expected of each detector: weighted mean shift at most 0.5 of a bin's error, median shift 0.5 and largest 2 errors, slope shift 1 of its error, median error ratio 0.8-1.25. Every new step must also have left its trace in the saved files, every fit must hold the planet's one orbit, and sharing that orbit must not raise chi-square beyond a probability of 1e-3 | C (decided). Expected spectra (`records/reduction_checks/trial_expected/`): the earlier light curves fitted by least squares at the shared orbit, on SOSS with the simulated effect of the neighbouring star added; on MIRI a separate copy fitted with the whole recipe |
| Stage 5 parallel | channels dealt round-robin to 32 single-CPU processes on the lane's CPUs, each a Eureka! run with `skip_channels`, numpy seed 1000 + process | C |
| Clean-up | the raw files (uncal) are kept; Stage 1 and Stage 2 output deleted once the next stage succeeded | M |
| Resume at Stage 4 | only when the newest Stage 3 run of every detector holds the `STAGE3_COMPLETE` file reduce.py writes when Stage 3 finishes, made at the mode's current `stage3_revision` (`stage3_is_current`); Stage 4 also refuses a newest Stage 3 run without it or of another revision. Earlier Stage 4-5, orbit and compare products move to `superseded_<time>/`; a failed move fails the target. Stage 5 refuses to run over an existing Stage 5 folder, and compare.py refuses Stage 5 files older than orbit.json | C |

#### G395M (NRS1 only)

Detector columns from the jwst 2.0.1 WCS of 1281 obs 2: the S1600A1 box starts at column 750 (2.85 um);
2.88 um falls on column 766 and 5.17 um on column 2040.

| Setting | Value | Source |
|---|---|---|
| Stage 1: jump threshold, bias (smooth, group 1, 30), group-level background (deg 0, median, 3 sigma), trace mask 8 px | as G395H | B, T |
| Stage 1: ignore_low | 766 (first column with light) | C |
| Stage 1: window_len, ramp fit and other steps | as G395H | D |
| Stage 2: skip_photom | True | R |
| Stage 2: skip_flat_field True, skip_wavecorr False | as G395H | D; F |
| Stage 3: optimal extraction, curvature correct, spec_hw 4, bg_deg 0, bg_thresh [5,5], p3thresh 5 | as G395H | R |
| Stage 3: bg_hw | 8 (the G395H NRS1 value) | C; also published for G395M: Mayo et al. 2025 (WASP-166b) chose 8 from trials of 6, 8 and 9 (Table 11 of `arXiv:2501.00609`), and the R = 100 and constant-width control files of Zenodo 14503925 have 8 |
| Stage 3: xwindow | [766, 2040] | C (start); the G395H end column |
| Stage 3: ywindow | [1, 30] | B (as G395H) |
| Stage 3: bg_method median; src_pos_type, fittype, median_thresh, window_len, p5thresh, p7thresh | as G395H | C; D |
| Stage 4: bins | constant R = 100, 2.88-5.144 um, 58 bins | M, C (range) |
| Stage 4: white-light band | 2.88-5.144 um (the grid's outer edges) | C |
| Stage 4: clip_binned 5 sigma, box 5; mad_sigma 7, box 21; mask_columns | as G395H | B, T |
| Stage 4: LD | ExoTiC-LD, MPS-ATLAS set 1 interpolated to the host, quadratic, minmu 0.1, mode JWST_NIRSpec_G395M | as G395H; B (minmu) |
| Stage 5 | as G395H (above) | R, M, C |

C choices for G395M: ignore_low 766, bg_hw 8, the window start at column 766, bg_method median, the
2.88-5.144 um range of the R = 100 grid, the white-light band.

#### NIRCam F322W2 and F444W (NRCALONG)

Templates `templates/nircam/`; mode tables `[defaults.F322W2]`, `[defaults.F444W]` and their `.nrcalong` tables in
`targets.toml` (`template_set nircam`, `stage3_revision` 2, `held_stage3_revisions` [1], `eureka_repairs = false`, `gain_from_stage1 = false`,
`start_trim_s = 1800`). Where the two filters differ, the value gives F322W2 first. The Stage 4 template is the NIRSpec
one with `maxiters` 20, the Stage 5 templates are the NIRSpec ones, unchanged. A pilot step is the pilot's arm minus its
replica of the record, as mean, rms and largest bin in ppm
(`records/reduction_checks/baseline_nircam/pilot_f322w2/logs/steps_*.log`); every arm passed the bar's statistics. The
WASP-39b F322W2 known-answer visit (1366/2) passed all four checks with these Stage 1-4 files: offset -61.8 ppm, median
0.23 sigma, no bin beyond 2 sigma, error ratio 1.02, slope 1.4 scaled errors [M,
`data/inhouse_reductions/WASP-39b_F322W2/compare.json`; its control files in `ecf/` match the templates]. Its fits ran
6000 steps with 2000 burned. F444W passed on WASP-107b (1185/9) [M,
`data/inhouse_reductions/WASP-107b_F444W/compare.json`].

| Stage | Setting | Value | Source; where it differs from W, E or G395H |
|---|---|---|---|
| 1 | jump_rejection_threshold | 6.0 | W, E (both filters); as G395H |
| 1 | minimum_sigclip_groups (left out) | 100 | 1.4 default (an established default, accepted); W F322W2 leaves it out too, W F444W has 10. On F322W2, 10 against 100 (clipping against the two-point method on files of 91-92 integrations): 0.0, 2.5, +9.6. Unmeasured on F444W. Two-point method: WASP-39b F322W2 (91-92 a file) and at least one file of WASP-107b F444W (625 integrations in 7 files); WASP-80b F444W averages 106.5 a file. jwst's 5 and 6 thresholds for 3 and 2 usable differences apply there only to pixels left with that few (these visits have 12 and 15 groups); every other visit clips across integrations at `jump_rejection_threshold` [M, stcal `twopoint_difference.py`; I for the per-file split, from the means in `visits.csv`] |
| 1 | grouplevel_bg | False: no group-level background or 1/f step | W, E; G395H has True (R). Pilot: column by column -9.2, 15.4, -39.1; with row by row -28.1, 19.5, -70.6 (0.87 sigma) |
| 1 | bg_y1, bg_y2, bg_deg, bg_method, p3thresh, bg_row_by_row, bg_x1, bg_x2, masktrace, window_len, expand_mask, ignore_low, ignore_hi, ncpu | 6, 26, 0, median, 5, False, None, None, False, 11, 8, None, None, `ncpu` | not read by Eureka! 1.4 with `grouplevel_bg` and `masktrace` False (`s1_meta.py`); copied from the W F444W file, except `ignore_low` (W 600) and `bg_method`, `bg_row_by_row`, `bg_x1`, `bg_x2` (not in W). Stage 3 sets its own `bg_row_by_row` |
| 1 | bias_correction, custom_bias, custom_linearity, custom_mask, update_sat_flags, refpix_corr | None, False, False, False, False, False | W F444W (it lacks `custom_mask`); also the 1.4 defaults. So `bias_group` 1, `bias_smooth_length` 201, `expand_prev_group`, `dq_sat_mode`, `dq_sat_percentile`, `dq_sat_columns`, `npix_top` and `npix_bot` (W F444W's values) are not read. G395H uses the smooth bias (R) |
| 1 | skip_saturation, skip_superbias, skip_refpix, skip_linearity, skip_dark_current, skip_jump, skip_ramp_fitting, skip_gain_scale | all False | W, E; as G395H (D) |
| 1 | skip_group_scale, skip_dq_init, skip_ipc, skip_persistence, skip_clean_flicker_noise, ramp_fit_algorithm, default_ramp_fit_weighting (left out) | False, False, True, True, True, OLS_C, default | 1.4 default; W and E set the same (their `default` algorithm is OLS_C in 1.4); neither file has the flicker-noise key |
| 1 | maximum_cores | `ncpu` of `targets.toml` (16) | machine limit, as G395H; W F444W `'all'`, W F322W2 leaves it out (1.4: `'half'`) |
| 1 | min_file_integrations | 0: no short-file guard | `[defaults]`; MIRI LRS has 100. The two-point method on short files is the `minimum_sigclip_groups` row |
| 2 | skip_flat_field | False | W, E; the 1.4 default and G395H skip the flat (D). Pilot, no flat: +2.9, 4.0, +14.2 |
| 2 | skip_photom, skip_extract_1d | True, True | W, E; as G395H |
| 2 | skip_srctype; skip_bkg_subtract (left out) | True; True | W and E for `skip_srctype` (all three files; Stage 2 arrays and Stage 3 output are identical either way, only header entries change [M]); 1.4 default for `skip_bkg_subtract` (jwst skips the step with no background exposures, so it is inert [M]). W: True, False (F322W2) and True, True (F444W); E: True, False |
| 2 | tsgrism_extract_height; extract_2d run; wavecorr, straylight, fringe, pathloss, barshadow, resample, cube_build and the other NIRSpec and MIRI steps skipped | None | 1.4 defaults for NIRCam; W and E set the same steps |
| 3 | xwindow, ywindow | [15, 1709], [5, 64]; [738, 2000], [5, 64] | W, under the baseline rule ("Where a setting comes from": the baseline supplies the windows). E: [4, 1704], [4, 64]; the pilot ran columns [4, 1724], the record's spectra |
| 3 | spec_hw | 9; 5 | W, decided ("Where a setting comes from"); E's file has 9 but its record ran 5 (`errors_found.md` item 11). Pilot, 5 against 9: -2.9, 15.2, +34.3. G395H 4 (R) |
| 3 | bg_hw | 14; 15 | W; E 14. Pilot, 13: +1.8, 3.9, +12.3. G395H 8 (B) |
| 3 | bg_deg, p3thresh | 1, 7 | W, E. G395H 0, 5 (B, R) |
| 3 | bg_thresh | [5,5] | W; as G395H (R). E [7,7]; unmeasured |
| 3 | bg_method | median | M, decided by the maintainer: the NIRSpec value, and the most common one in the public control files (37 of the 55 .ecf files under `records/reduction_recipe_notes/public_control_files/` that set the key have median, 18 mean). W and E leave the key out, so Eureka! 1.4 would run mean for W (`set_spectral_defaults`); the pilot ran std, as its record's Eureka! did [I]. Pilot, mean against std: +0.3, 0.7, +2.4. Median passed the WASP-39b F322W2 visit |
| 3 | Extraction: optimal; fittype, src_pos_type, curvature, median_thresh, p7thresh | meddata, gaussian, correct, 5, 10 | W, E. G395H has `p7thresh` 60, which the median-frame repair needs ("Two repairs of Eureka! 1.4"); the repair is off here |
| 3 | window_len | 13 | W; E 7, G395H 20 (B); unmeasured |
| 3 | p5thresh, prof_deg | 10, 3 | not read with `meddata` (`s3_meta.py`); W. E has `p5thresh` 7 |
| 3 | poly_wavelength | True | decided ("Where a setting comes from"): W, the Eureka! template; E's file lacks it and the pilot set it. 1.4 NIRCam default False. Pilot, pipeline wavelengths: -1.9, 32.9, -63.1. The F444W check is owed |
| 3 | nfiles | 1000: a ceiling; Eureka! 1.4 takes the smaller of it and RAM x `max_memory` / file size (`s3_reduce.py`). Every Stage 3 log kept on disk shows one batch (WASP-39b F322W2, HD 189733b F444W) [M] | decided ("Where a setting comes from"); the 1.4 default. W 4 and 100, E 4. Pilot, 1 against 4: -24.7, 5.7, -31.4 |
| 3 | unlit_columns (`targets.toml`; `nircam_rows.py`) | F322W2 1894-2043, F444W 4-599 | the columns Zhang et al. (2025, section 2) take their row medians from. Each row's median there, per integration and without DO_NOT_USE pixels, is subtracted from the whole row as Stage 3 reads the frame, before the column background. Not in W or E ("Changes and data left out"). Since `stage3_revision` 2 |
| 3 | bg_row_by_row, bg_x1, bg_x2 | False, None, None | decided ("Where a setting comes from"); the 1.4 defaults, which W and E leave in place |
| 3 | dqmask | True | the 1.4 default (W leaves it out); E False. Pilot: 0.0 (jwst 2.0.1 already sets DO_NOT_USE pixels to NaN) |
| 3 | record_ypos | True | W, the 1.4 default; E False. It records the trace position and width (`centroid_sy`), which the tilt screen of `white_fit.py` reads; no fit uses them |
| 3 | ncpu, ff_outlier, expand, max_memory, indep_batches, calibrated_spectra, save_output, save_fluxdata; use_estsig (left out) | `ncpu`, False, 1, 0.5, False, False, True, False; False | W F322W2, or the 1.4 defaults (W F444W saves the flux data); E sets `use_estsig` False |
| 3 | Gain map | Eureka! 1.4's own CRDS lookup and cut, one row and one column off (no repair) | decided ("Where a setting comes from"): the gain-map repair changes nothing on the pilot (0.0; the gain file is uniform on this detector). G395H repairs it (U). Its size elsewhere is not measured |
| 3 | Median-frame outlier test | as Eureka! 1.4 ships it (no pixel changed in a row that holds a masked pixel) | decided ("Where a setting comes from"): both repairs together give -1.9, 11.6, -81.1 (-1.03 sigma at 3.206 um, one unflagged pixel). G395H repairs it (C) |
| 4 | Bins | constant R = 100 (`sci_bins`): 2.45-3.920 um, 47 bins; 3.89-4.995 um, 25 bins. Fit band (`fit_band_um`): none on F322W2; F444W [3.89, 4.998], so a published bin past the last throughput row is neither fitted nor compared (WASP-80b and WASP-107b references run to 5.045 um, 4 bins cut; HD 189733b (Zhang et al. 2025) to 5.000 um, 1 bin cut, 21 of 22 kept; HD 209458b's re-placed Xue grid ends at 4.971 um, all 25 kept) | L (R = 100); ranges of the W paper (section 3.2.1, its Pegasus reduction: 2.45-3.95 and 3.89-5.06 um), F444W cut at 4.998 um, the last row of the ExoTiC-LD F444 throughput file. W's own files: 100 bins over 2.45-3.95 um and 77 over 3.89-5.045 um |
| 4 | White-light band | the outer edges of each grid's kept bins (science grid 2.45-3.920 um; 3.89-4.995 um) | C, as G395H. W 2.45-3.95 and 3.89-5.045 um |
| 4 | clip_binned, sigma | True, 5 | L ("Light curves": 5 sigma for every visit); W 4, E 5 |
| 4 | nspecchan, compute_white, s4_order, allapers | None (the bins come from `wave_input`), True, None, False | as G395H. W: 100 and 77 channels (its bins), True, -, False; E: 3, False, -, True |
| 4 | box_width, maxiters | 5, 20 | `maxiters`: W and the 1.4 default (no NIRCam log reached 10 passes; WASP-39b light curves identical [M]). `box_width`: B, as G395H, kept against W's 20: on WASP-39b (80.8 s cadence) a 20-point box spans 27 min, smears ingress and egress and keeps the largest residual of three light curves (4.2-5.7 sigma); box 20 moves those bins by up to -51 ppm (-0.55 of an error) and still passes the bar. On HD 189733b box 5 keeps one mid-ingress point that box 20 masks (about 0.06 of an error [E]) |
| 4 | clip_unbinned, boundary, fill_value | False, fill, mask | W, E; as G395H |
| 4 | mad_sigma, mad_box_width, mask_columns | 7, 21, the static-flag columns (`static_dq_columns`) | T, the column rule (L); W masks columns by hand, which `methods.md` "Data" never copies; E `mad_sigma None` |
| 4 | recordDrift, correctDrift | False, False | `correctDrift`: W, E. `recordDrift`: the Eureka! default (W True, E False); it only records the drift and changes no flux (`s4_genLC.py`) |
| 4 | Limb darkening | `compute_ld exotic-ld`: ExoTiC-LD, MPS-ATLAS set 1 interpolated to the host, quadratic, `exotic_ld_grid custom`, minmu 0.1; throughput `ld_mode` JWST_NIRCam_F322W2; JWST_NIRCam_F444 | L, as G395H; minmu B. W takes Kipping (2013) coefficients from its own tables (`ld_file`, `compute_ld False`). Pilot, MPS-ATLAS against the coefficients of Carter et al. 2024: -22.9, 3.4, -39.0 |
| 4 | Teff, logg, [Fe/H] | per target | P |
| 5 | Fitter and chain | `fit_method [emcee]` with `lsq_first True` (`lsq_method` Powell, `lsq_tol` 1e-6, `lsq_maxiter None`); `run_nwalkers`, `run_nsteps`, `run_nburn` from `nwalkers`, `nsteps`, `nburn` of `[defaults]`: 50, 6000, 2000; one process per fit | as G395H (R, F, M; "Stage 5", "Survey reductions"). W: dynamic dynesty, 121 live points |
| 5 | Systematics | `run_myfuncs`: `batman_tr` + `polynomial` (c0 N(1, 0.05), c1 N(0, 0.01)); `expramp` on the visits whose paper fits it (HD 189733b F322W2 and F444W, Zhang et al. 2025; "Survey reductions", Ramp); a step per listed `tilt_events` entry (no NIRCam visit lists one), its integrations removed by `manual_clip`; no trace-position or width terms | L ("Light curves"), as G395H. W adds `ypos` and `ywidth` in both filters, with c0 N(1.01, 0.01); leaving them out moves the slope against the published spectrum by under 1 ppm/um on four visits (`records/reduction_checks/WASP-80b_checks/f322w2_slope/`, `records/reduction_checks/HD189733b_checks/f322w2_slope/`). WASP-39b F322W2 has no ramp (Carter, May et al. 2024 fit none) |
| 5 | Error term | `scatter_mult` free, N(1.1, 1), start 1.1 | M, as G395H. W: uniform 0.5-10 (F322W2) and 0.8-10 (F444W) |
| 5 | Orbit and radius | `t0`, `a` (a/R*), `inc` (`time_offset` subtracted) fitted per detector in white light (uniform priors), then fixed per bin; period fixed, `ecc` 0, `w` 90 deg; rp N(catalogue, 0.01); prior bounds and guards from `[defaults]` (`a_lo_frac`, `a_hi_frac`, `inc_lo`, `inc_hi`, `rp_check_frac`) | as G395H (R, C, F, P; "Survey reductions"). W fixes the orbit at its own values; same rp prior width |
| 5 | Limb darkening in the fit | `limb_dark` quadratic, u1 and u2 fixed at the Stage 4 values (`use_generate_ld exotic-ld`) | L, as G395H. W: Kipping parameters, fixed |
| 5 | Other Stage 5 keys | `multwhite`, `allapers`, `compute_ltt`, `force_positivity` False; `ld_file`, `ld_file_white`, `spotcon_file`, `spotcon_file_white`, `old_fitparams`, `old_chain`, `nbin_plot` None; `recenter_ld_prior`, `recenter_spotcon_prior` True; `interp` False; the dynesty (`run_nlive` to `run_pfrac`, `dynesty_*`), NUTS (`exoplanet_first`, `tune`, `draws`, `chains`, `target_accept`) and GP (`kernel_inputs`, `kernel_class`, `GP_package`) keys | the Eureka! demo values, as G395H: off, or not read by an emcee fit with fixed limb darkening and no spot model |
| 5 | Steps (HD 189733b, and GJ 3470b F322W2, only) | HD 189733b F322W2 52000 for the channels and 26000 for the white light, its F444W 12000 for the channels and 6000 for the white light, GJ 3470b F322W2 9000 (`nsteps`, `white_nsteps` of those targets in `targets.toml`; every other NIRCam visit 6000), burn-in 2000 | T: the white-light chains reached 18 (HD 189733b depth) and 16 (GJ 3470b inclination) autocorrelation times at 6000 [M], below the driver's 20; HD 189733b's science channels reached 16-19 at 9000, one 18 at 14000, at 20000 one 19.9 (one published-grid channel 18.9) and at 26000 one 16.3, median 53 [M]: the channel at 2.72 um hops between a slow and a fast ramp. Against a fit with the ramp rate on a grid and no sampler, its depth is off by 0.22 of its error (8 ppm), the other channels by 0.06 rms [M]. F444W: one of 25 science channels 19.3 at 6000, median 32 [M] |
| 5 | Start trim | 1800 s from the first integration (23 integrations on WASP-39b F322W2), no end trim | decided ("Where a setting comes from"). W removes the first 100 integrations (F322W2) and 75 at each end (F444W). Pilot, a 30 min trim: +6.3, 10.0, +36.5 |
| 5 | Spot crossings | masked in time from each visit's `spot_windows` (so far HD 189733b F322W2: Fu et al. 2024 analysis D's integrations 6500-7200, BMJD_TDB 59820.936584-59820.953207, "Light curves") | L ("Light curves"), which also gives the WASP-80b F444W windows; W F444W fits three spots (`fleck_tr`) |

A setting that follows an established default (Eureka!'s, or a published control file's) is accepted as it is.
Unmeasured: `bg_thresh` [5,5] and `window_len` 13 against E's [7,7] and 7.

#### MIRI LRS (MIRIMAGE)

The table is the recipe of the full rerun, `stage3_revision` 4. The spectra before it, which the finished fits used, are at revision 3; where they differ, the row gives their value as "before".

Templates `templates/miri/`; mode tables `[defaults.MIRI_LRS]` and `[defaults.MIRI_LRS.mirimage]` in `targets.toml`
(`eureka_repairs = false`, `gain_from_stage1 = true`, `start_trim_s = 1800`, `fit_band_um = [5.0, 10.0]`,
`min_file_integrations = 100`). K below is the baseline record's control files (Powell et al. 2024, Zenodo
10055845, `Eureka!_ECF_files/`, Eureka! 0.9 and jwst 1.8.3); a step is the size in `records/reduction_checks/baseline_miri/pilot_w39/`, as
mean, rms and largest 5-10 um depth change in ppm. Eureka! 1.4 turns the MIRI frame, so its x axis is detector
rows (dispersion) and `ywindow` is in detector rows, `xwindow` in detector columns.

| Stage | Setting | Value | Source |
|---|---|---|---|
| 1 | jump_rejection_threshold | 7.0 | K; decided ("Where a setting comes from"). Threshold 6: 7 ppm rms under clipping |
| 1 | minimum_sigclip_groups | 100 (`min_file_integrations`): the jump step clips across integrations | decided: the jump step as released. K's jwst 1.8.3 had the two-point difference only; step +53, 70, +137. `reduce.py` refuses a segment file with fewer than 100 integrations (`check_segment_lengths`), where jwst would fall back to two-point |
| 1 | skip_firstframe, skip_lastframe | False, False: the first and last groups dropped. Before: the first kept | 14 of 15 MIRI transit papers; K keeps the first. Step +42, 63, +135 (two-point), +11, 29, +67 (clipping) |
| 1 | skip_ipc, skip_rscd; the other Stage 1 steps (group scale, DQ init, saturation, reference pixels, linearity, dark, jump, ramp fit, gain scale) | True, True; run, except reference pixels: `skip_refpix False` as K, and jwst skips the step on this subarray (S_REFPIX = SKIPPED in the Stage 2 headers of WASP-39b [M]) | K |
| 1 | skip_reset; skip_emicorr, emicorr_algorithm; skip_clean_flicker_noise; remove_390hz, grouplevel_bg | False; False, joint; True; False, False | C: keys K's versions lack. The reset step runs as in jwst 1.8.3. `emicorr` removes the 390 Hz noise (decided; STScI's MIRI time-series file, CRDS `jwst_miri_pars-detector1pipeline_0006`, runs it); before: skipped. The flicker-noise step is skipped [I]; no group-level background, as K |
| 1 | ramp_fit_algorithm, default_ramp_fit_weighting | 'default', default | K |
| 1 | maximum_cores | `ncpu` of `targets.toml` | machine limit; K `ramp_fit_max_cores 'all'` |
| 2 | skip_flat_field, skip_srctype; skip_photom, skip_extract_1d, skip_bkg_subtract, skip_wavecorr and the NIRSpec steps | False, False; True | K, with the 1.4 names `skip_imprint` and `skip_msaflagopen` |
| 3 | xwindow, ywindow | [11, 60], [140, 393] | K |
| 3 | spec_hw, bg_hw, bg_thresh, bg_deg, p3thresh | 5, 11, [5,5], 0, 5 | K |
| 3 | bg_method | mean | the 1.4 spectral default; K leaves the key out. The pilot ran mean |
| 3 | Extraction: optimal; fittype, src_pos_type, median_thresh, window_len, prof_deg, p5thresh, p7thresh, record_ypos, dqmask | meddata, gaussian, 5, 7, 3, 10, 10, True, True | K |
| 3 | nfiles, max_memory, ncpu | 100 (a ceiling, as for NIRCam: every Stage 3 log kept on disk shows one batch, on WASP-39b, WASP-80b and HAT-P-12b [M]), 0.5, `ncpu` | K, except `ncpu` (machine limit; K 16) |
| 3 | Gain | `gainfile`: the gain file jwst used in Stage 1 (`R_GAIN` of the Stage 2 files, from the CRDS cache) | decided ("Where a setting comes from"); K's scalar 3.1 crashes Eureka! 1.4 and Eureka!'s own lookup finds another file (`errors_found.md` item 14). The three gains differ by 11 ppm rms |
| 3 | Gain-map and median-frame repairs | off: Eureka! as released (`eureka_repairs = false`) | as NIRCam; both repairs together move the pilot by at most 3 ppm |
| 4 | Bins | K's 0.25 um bins, cut to the fit band 5.0-10.0 um (`methods.md` "Data"): 20 bins, binned on the pinned map (jwst_1535, specwcs_0009) | L; K, `nspecchan 28` over 5-12 um. The 10-12 um bins are dropped by `write_bins` and by the pass bar |
| 4 | Pass-bar grid | the published edges carried to the same detector rows on the pinned map (`records/reduction_checks/baseline_miri/pin_reference_edges.py`), for every MIRI visit: `MIRI_LRS_Eureka_pinned.csv` (WASP-39b), `MIRI_LRS_Chubb_pinned.csv`, `MIRI_LRS_Heinke_pinned.csv` (cut to 4.95-12.0 um; its map is inferred, the reduction states none), `MIRI_LRS_Triantafillides_pinned.csv`, `MIRI_LRS_Dyrek_pinned.csv` (`pin_<planet>.log`, all on the specwcs_0006 map) | decided ("Where a setting comes from": the comparison bins on the record's map). On the published edges, 20 of 28 bins hold other rows: -6, 70, -187 |
| 4 | mask_columns | the static-flag rule on detector rows (`static_dq_columns` reads `DISPAXIS`): the flagged row only (`static_flag_neighbours` 0), rows 193 and 352 on all five visits. Against the WASP-80b record's hand mask [389, 352, 193, 130, 127, 122, 120, 114, 112, 111] (`methods.md` "Data": a hand mask is a test): rows under 140 are outside the crop (`ywindow` [140, 393]); 193 and 352 are the static-flag rows; 389 (4.92 um) and 193 (11.06 um) are outside 5-10 um [M, the record's Stage 4 file, Zenodo 25105532, and our WASP-80b Stage 3 `wave_1d` and Stage 4 file]. The rows on each side were masked too before this setting, half of the 6.75-7.0 um bin: `records/reduction_checks/miri_neighbour_rows/` [M] | L, T (the column rule turned to rows) |
| 4 | mad_sigma, mad_box_width | 7, 21 | 1.4 defaults (K's Eureka! 0.9 has no such test). Step at 7 sigma: +6, 27, +123 |
| 4 | clip_binned, sigma, box_width, maxiters | True, 5, 20, 20 | L for `sigma` (K 4); K for the rest |
| 4 | recordDrift, correctDrift, drift_*, sub_mean, sub_continuum, highpassWidth | True, False, K's values, True, True, 10 | K |
| 4 | Limb darkening | ExoTiC-LD, MPS-ATLAS set 1, quadratic, `exotic_ld_grid custom`, minmu 0.1, throughput JWST_MIRI_LRS | L, as G395H. K fits it free (`compute_ld False`). MPS set 1 has no rows from 10.02 to 20 um |
| 5 | Start trim | 1800 s from the first integration on every visit. Before: 144 s (9 integrations of 2783/1, K), WASP-107b 1630 s, HD 209458b 12724 s, WASP-80b 3816 s | one rule for the five visits: "Where a setting comes from"; `records/reduction_checks/miri_settling/one_rule/` |
| 5 | lsq_tol | 1e-8 | T: at 1e-6 Powell stops up to 110 ppm short in 5-10 um; 1e-8 is within 1.2 ppm rms of 1e-10 |
| 5 | Steps | channels 16000, white light 36000 (`nsteps`, `white_nsteps`), burn-in 2000. Before: 6000, HAT-P-12b 9000, WASP-80b and WASP-107b 12000 | T: at 12000 steps the shortest depth chain of a channel is 22 autocorrelation times long (HAT-P-12b), too close to the driver's 20, so 16000. At 12000 the white-light depth chain is 19 on HAT-P-12b, below the driver's 20, and the process length is unsettled on WASP-80b; at 36000 they are 42 and 39 [M] |
| 5 | Noise process | `noise_gp`: Matern-3/2 in time (`GP_LN_VARIANCE`, `GP_LN_LENGTH` in `reduce.py`), free in the white light and in every channel. Before: none | Triantafillides et al. 2026 (Zenodo 25105532); "Changes and data left out" |
| 5 | Ramp | one exponential on every visit. Before: not on HD 209458b | Triantafillides et al. 2026 Sec. 3.6 |
| 5 | Trace position and width terms | `trace_terms`: linear in each, normal priors of width `TRACE_TERM_SD`. Before: none | K; Triantafillides et al. 2026 Sec. 3.8.1; 9 of 14 papers. Step +0.2, 7, -16 |
| 5 | Fitter, error term, ramp, orbit | as G395H ("Survey reductions"); K: NUTS with starry (dropped from Eureka! 1.4, `s5_fit.py`) and free limb darkening (possible in 1.4; the survey fixes it by the rule in "Light curves") | L |
| 5 | Orbit of a partial transit | `fixed_orbit = true` per target: a/R* and inclination held at the planet's shared orbit from its other visits ("Orbit"), mid-transit at the `targets.toml` value (mid-transit `t0_bjd` plus whole periods, or `t0_start_bjd`) in the white-light fit too; Rp/R*, baseline, ramp and error term fitted as usual. Rp/R* is 'white_free' in that white-light fit, free as before: Eureka! 1.4 runs a white-light fit only when a parameter is 'white_free' or 'white_fixed' (`s5_fit.py`, `meta.whitep`), and with the orbit fixed none was. `white_fit.py` then needs one contact inside the data, and `manifest.py` takes the visit as a partial transit. Only HD 209458b 2667/51: a/R* 8.838 and i 86.74 deg, from its two NIRCam visits; mid-transit from our own two full NIRCam transits of the planet (weighted mean, +94.1 +- 1.5 s after the stale catalogue ephemeris; predicted 2460140.48362 BJD_TDB) | L (`methods.md` "Data"; the mid-transit source decided by the maintainer: measured on the same instrument era, against a stale catalogue); published practice in "A visit without a complete transit": Chubb et al. 2026 fix the orbit too, at a/R* 8.78 and mid-transit 2460140.48408 with no source named |
| 5 | Errors added after the fits (`extra_errors.py`) | the sky correction's error; two errors shared by all bins, for counts left after a reset (`AFTER_RESET_CURVES`) and lost at a high count rate (`COUNT_RATE_LOSS` 6.5e-7). Before the last two: the sky error alone | T: `records/reduction_checks/miri_count_rate/`; "Errors added to the fit's" |

#### NIRISS SOSS (SUBSTRIP256: orders 1 and 2; SUBSTRIP96: order 1)

Stages 1-3 run in exoTEDRF, not Eureka!: `soss_stage123.py` runs both passes in the exoTEDRF 2.0.0 Python (jwst 1.12.5,
`.exotedrf-env-baseline`) and `soss_to_specdata.py` writes each order as a Eureka! Stage 3 file, which the driver's
Stage 4, `white_fit.py`, Stage 5 and `compare.py` read like any other detector (the orders are the detectors `order1`
and `order2`; only the orders a target lists in `targets.toml` are written). Templates `templates/SOSS/`
(`run_DMS.yaml`; `S4.ecf` is the NIRSpec file with `s4_order` set; `S5.ecf` and `S5.epf` are the NIRSpec files); mode
tables `[defaults.SOSS]`, `[defaults.SOSS.order1]` and `[defaults.SOSS.order2]` in `targets.toml`. H below is the
baseline record (Heinke et al. 2026, HAT-P-12b 1281/3, Zenodo 19356398, `Reduction/`: `run_DMS.yaml`, `run_DMS.py`,
`create_lcurves.py`, `fit_lcurves.py`).

The HAT-P-12b known-answer visit (1281/3) is accepted: order 2 passes all four checks, order 1 fails only the slope [M,
`data/inhouse_reductions/HAT-P-12b_SOSS/compare.json`]. Order 1 (149 bins): offset -5.4 ppm, median 0.31 sigma, no bin
beyond 2 sigma, error ratio 1.07, slope +49.5 ppm/um, 5.6 scaled errors (bar 3). Order 2 (36 bins): -11.9 ppm, 0.30
sigma, none beyond 2 sigma, 1.08, -366 ppm/um, 1.6 scaled errors. The slope was traced on the light curves before the full rerun (+43.4 ppm/um then), with the
replica's least-squares copy of the record's own fit, switching on our choices one at a time [M,
`records/reduction_checks/baseline_soss/known_answer/trace_fit.log`; order-1 slope in ppm/um, the published spectrum as
reference]. The record's fit on the record's Stage 3 gives -0.5 (the least-squares stand-in for its dynesty fit); on our
Stage 3, -2.0. So our Stages 1-3 (the baseline rule and the stellar values included) move it by -1.5. Against that, our
choices, each alone: our white-light orbit (+22.8; our order-1 white fit has b = 0.234 and a/R* 11.69, H's joint
fit of both orders with priors on a/R* and b has 0.258 and 11.69, Table A.1), limb darkening fixed at MPS-ATLAS values in the bins
(+15.3; H fixes stagger-grid values in its bins), the spot window (+4.4) and the linear baseline term (-1.0). All four
together give +40.9, +40.7 on Eureka!'s own light curves, and Eureka!'s emcee fit gave +43.7 (+43.4 after the refit). So
the failure is a stated difference of choice, not an error in either reduction. Both parts come from one rule of `methods.md`
"Light curves", limb darkening held fixed: it also moves the orbit (order 1 alone gives b = 0.226 fixed and 0.253 free, both orders
together 0.228 and 0.257, so fitting per order is not the cause). With H's orbit and limb darkening on our light curves the slope is
-1.2 ppm/um, 0.2 scaled errors [M, an outside review, `slope_recheck/results.txt` in the same folder]. The white light itself prefers free limb
darkening (rms 94.6 against 105.0 ppm). Against
the phase-1 run of the same code with H's [95, -52] and H's stellar values, our Stage 3 flux differs by a median
fraction of 4.3e-5 (order 1) and 2.5e-4 (order 2), with identical wavelengths [M, `compare_stage3.py`].

| Setting | Value | Source |
|---|---|---|
| Software, Stages 1-3 | exoTEDRF 2.0.0 with jwst 1.12.5; CRDS context jwst_1293.pmap (`crds_context`), server jwst-crds.stsci.edu | M ("Reduction"); H (`run_DMS.py`) |
| Configuration | `templates/SOSS/run_DMS.yaml`: H's `run_DMS.yaml` byte for byte except the 13 keys filled per visit (`stage1_kwargs` and `stage2_kwargs` carry the two background scales). So among others: dark current, extract-2D and wavelength-correction steps skipped; jumps flagged in time only (threshold 10; `flag_up_ramp` False); Stage 2 outliers at 15 in space and 10 in time; 1/f correction `scale-achromatic` at the group and the integration level (limitation: it pulls each column toward the white light, by 0.3 % of the spectral structure in order 1 and 1.7 % in order 2, at most 0.075 of a bin error on WASP-39b; `records/reduction_checks/raw_injection/SOSS/compare_order1.log`); trace mask widths 40 and 70; box extraction of width 35; trace stability and PCA (10 components) on; no order 0 mask and no F277W exposure | H; rendered with H's own values it differs from H's file in none of its 61 keys [M] |
| Run path | Stage 1 stops after the jump step; the ramp fit and gain scale run per segment in one process each (stcal single-process, bitwise the same slopes); the uncal files open as ramp models | H's run split (`records/reduction_checks/baseline_soss/replica/`); `errors_found.md` item 15 (ramp models) |
| Passes | a first pass with the three first-pass inputs (`soss_timeseries`, `outlier_maps`, `centroids`) unset, then the standard pass fed its pixel flags (written between the ramp fit and the gain scale), white light curve and trace centroids | M (`methods.md` "Data"); `records/reduction_checks/baseline_soss/twopass/` |
| First-pass white light curve | order 1 summed over every column, divided by its mean over the out-of-transit integrations without integration 0 | H (`create_lcurves.py`, `first_run/make_lcurves.ipynb`) |
| baseline_ints (out-of-transit integrations; they also give the median frames of the background scale and the 1/f correction) | one rule for every visit, set in `soss_stage123.py` from the ephemeris: integrations that end more than 15 min before the predicted first contact, or start more than 15 min after the last; mid-transit `t0_start_bjd` when given, else `t0_bjd` plus whole periods; T14 `t14_h`. The numbers go to the run's log. HAT-P-12b 1281/3: [93, -44], 15.1 and 16.0 min from the predicted contacts. H's [95, -52] stop 12.2 and 4.3 min from the same contacts (8.4 and 8.1 min from its fitted mid-transit, 3.8 min earlier). WASP-39b 1366/1 gives `t0_start_bjd` from its own white-light fit: the catalogue epoch is 21.2 min late there [M], so the baseline ran about 5 min into ingress [M]; every other SOSS visit is within 4 min [M] | M (the rule); ours (the 15 min margin, for ephemeris error); P |
| Background | H's `model_background256.npy` (`soss_background_file`), cut to the rows the visit's subarray reads (uncal `SUBSTRT2`, `SUBSIZE2`; the model starts at full-frame row 1793): SUBSTRIP256 uses the whole file, SUBSTRIP96 (corner row 1803) its rows 10-105. Scaled in the median frame of the out-of-transit integrations, in exoTEDRF's default boxes. SUBSTRIP256: `differential`, one scale before the step (rows 230-250, columns 350-550) and one after it (rows 235-250, columns 715-750), in Stages 1 and 2 (before the full rerun: the first only). SUBSTRIP96: one scale (rows 5-21, columns 5-401, the box Mayo et al. 2025 App. B used on WASP-166b) | H; the row offset: JDox "NIRISS Detector Subarrays" Table 1, the CRDS SUBSTRIP96 superbias (SUBSTRT2 1803) and trace (10 rows below SUBSTRIP256's), Mayo et al. 2025 App. B.3 [M]; the same cut as the STScI pipeline's SOSS background step (jwst 2.0.1 `background_sub_soss.py`, `SUBSTRIP96_ROWSTART = 10`) |
| Stellar values (wavelength calibration, `st_teff`, `st_logg`, `st_met`) | the target table's teff, logg, feh: HAT-P-12b 4650, 4.61, -0.29 | M (one source for every planet), P. H used 4665, 4.614, -0.20 (Mancini et al. 2018) |
| planet_letter | the last letter of the target's `planet` | H |
| Wavelength correction | exoTEDRF 2.0.0 finds one shift per visit on order 1 against the stellar model and applies it to both orders with the wrong sign (`errors_found.md` item 15). `soss_to_specdata.py` reads the applied shift from the Stage 3 log, removes it and adds it with the right sign, times the order's pixel size over order 1's (0.47 for order 2), since the shift is an offset of the trace in pixels. Added, order 1 and order 2, nm: WASP-39b +1.82, +1.34; WASP-96b +0.54, +0.40; WASP-107b -1.02, -0.75; TOI-1130b +0.62, +0.46; HAT-P-12b -0.38, -0.28; WASP-166b -0.86 | O. A scan of offsets against each host's model agrees within 0.23 nm in order 1 and 0.11 in order 2; with order 1's shift, order 2 was off by up to 0.37. An outside review agrees from stellar lines [M, `records/reduction_checks/paper_differences/wasp39b_soss/wavelength_sign/results/all_visits.txt`]. Releases 2.1.0 and later add the shift |
| Stage 3 to Eureka! | per order: columns with no wavelength, or zero flux in every integration, are dropped; sorted by wavelength, `x` the detector column; flux and error in DN/s; time BMJD_TDB (exoTEDRF's column named BJD holds BMJD); mask = not finite or exactly 0. No `data_format`, so Eureka! reads the file as custom (aperture folder `ap0_bg0`); `inst niriss` | C; flux, error, wavelength and time bitwise those of exoTEDRF [M, the HAT-P-12b check] |
| Static-flag columns; trace-width screen | none: `masked_columns` is empty (exoTEDRF's own bad-pixel and outlier steps run); exoTEDRF writes no trace width, so `white_fit.py` runs only the residual screen | C |
| Published masks | `masked_wavelengths_um` per order with its source: the columns in those ranges join Stage 4 `mask_columns` (both grids and the white light curve), and a bin with no other column is dropped; a grid left with fewer than 2 bins is refused (Eureka! 1.4 cannot read one). A bin the mask covers in part keeps its other columns (decided). `compare.py` refuses a published bin in the fit band that the mask left without a fit unless `pass_bar_excluded_um` lists it with a source; WASP-96b lists the two R=300 reference bins 2.0452-2.0589 um as `[[2.0451, 2.0589]]` (Radica et al. 2023 sec. 2.2.4: the reference corrects them for the zeroth-order dilution that we mask). WASP-39b 1366/1 order 1: 1.2547-1.2565, 1.9965-2.0209, 2.2384-2.2403, 2.2975-2.3121, 2.4315-2.4334, 2.4839-2.4847, 2.4947-2.5095, 2.5343-2.5540, 2.7054-2.7073, 2.8007-2.8027 um; order 2: 0.7202-0.7308 um. WASP-107b 1201/8 order 1: 0.935-0.945, 1.098-1.112, 1.775-1.785, 1.834-1.844 um. WASP-96b 2734/2 order 1: 2.0437-2.0584 um | P. WASP-39b: the columns left out of every light-curve grid of Carter et al. 2024's record (Zenodo 10161743), not a contaminant list: Methods exclude about 100 columns for zeroth-order contamination without listing them; the record's time-series spectra keep every column; each range is a gap of the finest grid (bins_scale1), rounded inward to 0.1 nm, 80 + 24 = 104 columns [M]; the survey follows the record, not Feinstein et al.'s flags (decided), but for one range: near 2 um it also masks columns 841-846, beside the record's 822-840 (decided), since columns 840-846 read about 900 ppm shallow in our light curves and in the record's [M, `records/reduction_checks/paper_differences/wasp39b_soss/wavelength_sign/`]. The record's labels are exoTEDRF's uncorrected solution, 0.911 nm bluer than our repaired ones in order 1 and 0.43 in order 2, so its ranges are moved by 0.9 and 0.4 nm and cover exactly its columns [M]. The four wide order-1 gaps and the order-2 gap hold 88 columns flagged in Feinstein et al. 2023's supreme-SPOON pixel spectrum; the six one- or two-column gaps are not flagged there and their reason is not stated. WASP-107b: Krishnamurthy et al. 2026 sec. 2.2. WASP-96b: Radica et al. 2023 sec. 2.2.4 (zeroth order centred at column ~790, ~15 columns, which they subtract): columns 783-797 on exoTEDRF 2.0.0's default order-1 solution (CRDS `jwst_niriss_wavemap_0022.fits`), pixel edges rounded inward [M]. The ranges sit on other wavelength solutions than our exoTEDRF one (which exoTEDRF shifts per visit by up to 0.0009 um [M]); every masked visit's products lack exactly their masked columns [M, `records/reduction_checks/masked_columns/check_masks.log`] |
| Bins | constant R = 100: order 1 0.85-2.81 um, order 2 0.63-0.85 um; `fit_band_um` per order the same, so on the published grid only bins wholly inside are fitted and compared (no published grid for a `not_compared` order: TOI-1130b order 2) | L (R = 100); ranges of the H paper section 3.1 (0.85-2.83 and 0.6-0.85 um), cut to the ExoTiC-LD throughput files (SOSSo1 0.83-2.81 um, SOSSo2 0.63-1.26 um) |
| Limb darkening | ExoTiC-LD, MPS-ATLAS set 1, quadratic, throughput JWST_NIRISS_SOSSo1 and JWST_NIRISS_SOSSo2 (`ld_mode` per order) | L, as G395H. H frees it in the white light only and fixes it per channel (`fit_lcurves.py`) |
| Neighbouring stars | `field_stars`: WASP-39b and WASP-96b, one star each, with its Gaia id, RP magnitudes, Teff and starting offset. Fitted in the first pass's deep frame (offset +-40 px along and +-12 px across the trace, brightness 0.5-2 of Gaia's, else refused) and subtracted from every integration in the second pass's Stage 2, after the background and before the 1/f step at the integration level. That step takes constant light for noise in transit, so a star subtracted after it leaves the depth up to 85 ppm too large. Trace shape: `clean_trace_profiles.csv` (visits with no star beside the trace), positions from CRDS `soss_spectrace_file`; colour: PHOENIX fluxes in `phoenix_rp_spectra.csv` | Holmberg & Madhusudhan 2023 (arXiv:2306.04676); "Neighbouring stars on SOSS" |
| `stage3_revision` | 3: two background scales, neighbouring stars. The spectra before the full rerun: 2, the wavelength correction repaired | C |
| Other Stage 4 keys | the NIRSpec template unchanged; `mask_columns` holds only the columns of the visit's published masks (row above) | as G395H |
| Steps (TOI-1130b 3385/4 order 2 only) | 14000 (`nsteps` of that order in `targets.toml`; every other SOSS fit 6000), burn-in 2000 | T: the order-2 white-light inclination chain reached 17 autocorrelation times at 6000 and 18 at 9000, under the 20 floor |
| Start trim | 87 s, an elapsed time: integration 0 at the 87.9 s cadence of 1281/3; by cadence 1 to 14 integrations on the other visits (2 WASP-39b and WASP-96b, 3 WASP-107b, 6 TOI-1130b, 14 WASP-166b). It applies at Stages 4-5 only: exoTEDRF's baseline frames (background scale, 1/f median frame, deep stack) leave out integration 0 alone (`SKIP_INTEGRATIONS`), medians over hundreds of integrations [I] | H (`fit_lcurves.py` line 17 masks integration 0) |
| Spot-crossing windows | HAT-P-12b 1281/3: 60115.464605-60115.481271 BMJD_TDB, 0.4-0.8 h after H's fitted mid-transit 60115.447938 (Table A.1): integrations 165-180 of 254 | L ("Light curves"); the H paper section 5.1 names the deviation (integrations 164-179 counted without integration 0) and its record marks this window (`plots.ipynb`, `tweaks/spot_model/`). H's standard spectrum keeps these integrations |
| Stage 5 | as G395H ("Survey reductions") | L |
| Pass-bar references | one per order (`records/reduction_checks/new_mode_references/make_references.py`). HAT-P-12b: H's `fit_lcurves/transspec.csv` (centre and half width; the archive table has the same centres and depths and no widths) | C |

Eureka! 1.4 finds MAD outlier columns (`mad_sigma`) before it applies `mask_columns` (`s4_genLC.py` lines 345-369), so
the published-mask columns still enter that test's mean light curve; they reach no channel and no white light curve [M,
a Stage 4 test]. Masked first, the published-mask columns change no outlier list; the static-flag columns would
change one bin by up to 0.51 of an error (`errors_found.md` item 26). Eureka!'s order is kept.
exoTEDRF's first-pass white light curve (`soss_stage123.py` `white_light_estimate`) also sums every order-1 column. A
bin the mask covers in part keeps its other columns, and its limb darkening is still integrated over the whole bin.

WASP-166b 2062/4 is SUBSTRIP96 (2 groups, 4836 integrations): it gets the 96-row cut of the background model above and
order 1 alone (exoTEDRF writes order 2 as zeros there). Mayo et al. 2025 (App. B) scaled the background in the same box
(their factors: 0 at the group level, 0.76582 at Stage 2), extracted a 30-pixel box and ran no jump step at 2 groups;
this recipe keeps the baseline record's 35-pixel box and exoTEDRF's time-domain jump flagging, which exoTEDRF runs for
2 groups (decided: our recipe where Mayo et al. differ). It passes the bar, which checks the SUBSTRIP96 path.

TOI-1130b 3385/4: its published order 2 has one bin inside the order-2 fit band (Barat et al. 2026 bin order 2 into
two channels) and the pass bar needs 4, so order 2 carries a `not_compared` reason. Its science spectrum is fitted and
written; its published grid is not run (Eureka!'s bin reader fails on a one-bin file), `compare.json` lists it under
`not_compared` with its file, which the spec builder refuses, and judges order 1 alone.

### Notes from the published recipes

- (Where a setting comes from) BOWIE-ALIGN's uniform reduction is Tiberius; Eureka! is the
  independent check, tuned per target (Kirk et al. 2026 A.2: "small changes that improved the precision") [I]. The
  NIRSpec baseline is therefore one tuned reduction, not a team-wide recipe.
- (Light curves) No BOWIE-ALIGN Eureka! paper fits a ramp, x/y terms or a spot crossing,
  and none states trimmed integrations [I]. The ramp is listed per visit from its paper ("Light curves"), so no
  G395 visit has one.
- (Light curves) Limb darkening by paper [I]: WASP-15b u1 fixed, u2 free (r2 both fixed);
  WASP-94Ab one free; TrES-4b and KELT-7b both free; HAT-P-30b both fixed; WASP-17b u1 free, u2 fixed. Carter, May
  et al. 2024: fixing them to models is needed for consistency across resolutions [I].
- (Light curves) Numbers behind fixed limb darkening [I]: Carter, May et al. 2024 find the G395H difference between
  binning before and after the fit at R = 100 is 110 +- 29 ppm with free coefficients (181 +- 51 above 4.5 um)
  (`arXiv:2407.13893`) and 37 +- 27 ppm with fixed ones (the G395 field
  audit); this is a difference of binning methods, not the bias of fixed limb darkening. Kirk et al. 2025 (section
  8.1.1): Tiberius with both coefficients free gives depths 32 ppm deeper than with both fixed
  (arXiv:2410.08116). Carter et al., NIRCam F322W2 with fixed coefficients: native against lower resolution 13 +- 17
  ppm (the PRISM and NIRCam audit).
- (Accepting a spectrum) Published agreement between pipelines, each by its own statistic, none a threshold [I]:
  ERS WASP-39b G395H, eleven analyses, mean spread 199 ppm against a mean error of 221 ppm (the G395 field audit);
  Crouzet et al. 2025 (HAT-P-12b G395M), 69 % of points within 1 sigma and 95 % within 2 sigma on the quadratic
  mean of the two errors (arXiv:2507.18722); Ahrer et al. 2023 (WASP-39b F322W2), median 0.87 sigma on
  the larger error of each pair; Xue et al. 2024 (HD 209458b), weighted mean Eureka! minus SPARTA 1.67 sigma;
  Rustamkulov et al. 2023 (WASP-39b PRISM), pre-transit light-curve scatter 676, 725, 815 and 709 ppm, not depth
  residuals (the PRISM and NIRCam audit).
- (Where a setting comes from) A custom superbias scale (smooth, group 1) is in WASP-15b,
  KELT-7b, HAT-P-30b (window 30) and WASP-94Ab, not in TrES-4b or WASP-17b; photom is skipped in TrES-4b, WASP-94Ab
  and HAT-P-30b [I]. Not compared here with the driver's templates.
- (Building the fit input) Eureka! against Tiberius median offsets, left uncorrected:
  WASP-15b 38 ppm, TrES-4b 6 and 28 ppm [I]. With the Carter, May offsets above, they back a free offset per group.
- (Where a setting comes from) PRISM record 17295045 uses keys stock Eureka! lacks
  (`find_instr`, `clip_white`, `sigma_whitelc` marked local; `whitelc_mask` unmarked), and its Stage 5 (run of
  2024-04-29) is a later run than its Stages 3-4 (2024-02-27) [M, old page].
- (MIRI LRS past 10 um) Record 10055845 fits Stage 5 with NUTS and starry, so an exact
  replica needs that stack [M, old page].
- (Reduction: comparison with published spectra) Baseline replicas in tracked logs, if not already
  entered from the results page: NIRCam Stage 4 of both replica records matches to rounding (flux ratio spread
  3.17e-16, F444W; commit `25cb1d4`) [M, `baseline_nircam/compare_f444w_lc.log`]; PRISM rung 0 least squares,
  293 channels, mean +0.32 ppm, rms 23.36 ppm, median 0.053 errors [M,
  `baseline_prism/compare_fit_rung0_lsq.log` at `442aa4b`].
- (Reduction: detector processing) Ahsoka made Stages 1-3 of the two public Eureka! SOSS records with
  SOSS fits (14503925, 14193061) [M, old page].

## What the papers on each planet did

Visit status of every SOSS, MIRI, NIRSpec and NIRCam visit: `records/planet_selection/literature_status.csv` (42 rows).

- **WASP-39b**
  - Carter, May et al. 2024 (arXiv:2407.13893) start from one published reduction per mode (supreme-SPOON SOSS,
    Eureka! F322W2, ExoTiC-JEDI G395H, FIREFLy PRISM), fit seven white light curves jointly with juliet, then refit
    every channel in Eureka! with fixed orbit, linear baseline and fixed quadratic limb darkening [I].
  - Their G395H to SOSS overlap offset is 343 +- 16 ppm with the initial spectra and 138 +- 16 ppm after the
    common fits; the retrieval still fits a PRISM offset of -177 ppm [I].
  - Powell et al. 2024: the Mie retrieval detects no condensate; a patchy grey cloud suits the data. The fit's Mie
    material is therefore the default MgSiO3 [I; M, `planets.py`].
  - Dubey et al. 2026 fit SOSS, G395H and MIRI and leave out F322W2 and PRISM [I].
- **WASP-94Ab** (removed from the sample; its G395H visit is a reduction check)
  - Ahrer et al. 2025 (Eureka!): jump threshold 10, a custom bias scale factor (window written "95"), photom step
    skipped, aperture 9 pixels, background beyond 10 pixels, 5 sigma clips in time and space, one bad column per
    detector masked by hand, binned clip 5 sigma in a 20-point box [I].
  - Limb darkening: one coefficient fixed, one free; the text names them inconsistently [I].
  - Mukherjee et al. 2026 (SOSS, PICASO): no H-; Guillot priors log kappa and log gamma U(-2, 0.5), Tint U(30, 630)
    K, which returns Tint 334 +- 180 K [I].
- **HD 209458b**
  - Chubb et al. 2026: Mg silicates, Mg2SiO4 or Mg2SiO4 + MgSiO3; on LRS alone forsterite is not preferred over
    amorphous enstatite (Delta ln Z 1.4); SiO2 mixes not preferred [I]. With NIRCam and HST added, ln Z is 1759.46 for Mg2SiO4, 1758.47 for the
    mix and 1740.72 for MgSiO3 alone (their Table 3), while their BPICS separates Mg2SiO4 from MgSiO3 by only 5. The mix holds 14 % MgSiO3 on LRS
    alone and 90 % on all data, and they "cannot meaningfully distinguish" Mg2SiO4 from the mix [M, `arXiv:2606.00177`]. Host Mg/Si
    about 1 [I].
  - The MIRI reduction is ExoTiC-MIRI, not Eureka!; our spectrum is compared with its 1-leaf file [M,
    `targets.toml`].
  - NIRCam: Xue et al. 2024 archive rows; Maguire et al. 2026 limb spectra, whose paper gives no data link [I];
    record 22896242 holds a morning and evening spectrum (see records).
- **HAT-P-26b**
  - Pass-bar reference: Gressier et al. 2025, transitspectroscopy, R about 400 [M, `targets.toml`].
  - Papers on SOSS and MIRI are announced as in preparation [I].
  - Host [S/H] - [O/H] by source: +0.16, -0.32, +0.06, -0.28 (JEWELS II, Sun et al. 2024, Biazzo et al. 2022,
    Kolecki & Wang 2022) [I].
- **HD 189733b**
  - Host [S/H] - [O/H] is -0.18 (Sun et al. 2024) against +0.37 (Kolecki & Wang 2022): the 0.55 dex spread quoted
    in extensive_methods.md [I]. Host Mg/Si 0.90 +- 0.03 (Calamari et al. 2026) [I].
  - Which visits Zhang et al. 2025's archive row uses is not checked; Taylor et al. 2026 data are on request [I].
- **HAT-P-12b**
  - Heinke et al. 2026: no silicate feature and no unocculted-spot model [I]; the fit uses MgSiO3 [M,
    `planets.py`]; our MIRI spectrum is compared with the CASCADe one [M, `targets.toml`]. The archive mid-transit on the MIRI rows is the SOSS epoch [I].
  - G395M pass-bar reference: Crouzet et al. 2025, CASCADe [M, `targets.toml`]. Host Mg/Si not found [I].
- **WASP-15b**
  - Kirk et al. 2025: Eureka! v0.11.dev245+ge8ea1d1c, jwst 1.12.2; text says jump threshold 10, group-level 1/f,
    a custom bias scale factor from the first group (to reduce NRS1-NRS2 offsets, Moran et al. 2023), aperture
    full width 9, background beyond 8 pixels [I].
  - Its Eureka! and Tiberius spectra differ by a median 38 ppm; swapping Stage 1 outputs between pipelines or
    fixing the system parameters did not remove the NRS2 slope [I]. errors_found.md item 1 explains both.
- **HAT-P-30b**
  - Claringbold et al. 2026: group-level background with a 3 x median clip, trace mask 10 pixels; bias group 1,
    smooth, window 30 pixels; photom skipped; aperture half-width 4; background beyond 8 (NRS1) and 10 (NRS2)
    pixels; 5 sigma clips in time and space; columns over 15 sigma from a 20-pixel rolling mean masked by hand [I].
  - Both limb-darkening coefficients fixed per bin; three free parameters per bin, no error term in the text [I].
- **WASP-166b**: nothing beyond extensive_methods.md "Where a setting comes from".
- **WASP-96b**
  - None of its four papers fits H-; the blue slope is fitted with scattering aerosols [I].
  - arXiv:2604.05049 reduces with exoTEDRF and Eureka!; its record file names say prior limb darkening and a slope
    baseline (`PriorLD_Slope`) [M, file names].
- **Kepler-12b** (removed from the sample): Holmberg et al. 2026 put priors f U(0, 1), T_het 6100 +- 2000 K uniform,
  T_phot N(6100, 100) K on
  one heterogeneity shared by both visits [I]. Varying clouds give ln B 6.5 (extensive_methods.md has 5.7-6.5).
- **TOI-1130b**: nothing beyond extensive_methods.md and errors_found.md item 4.
- **NGTS-2b**: Fairman et al. 2026 use ExoTiC-JEDI and Tiberius only. Ahrer et al. 2026 label an NGTS-2b spectrum
  "Eureka!"; which reduction that is, is unresolved [I].
- **HAT-P-1b**: Ashtari et al. 2026 fit G395H jointly with STIS and WFC3; spectrum: the journal's data behind Figure 2,
  AJ 172, 275; host one of a binary pair of G stars, Teff 5980 K [I].
- **WASP-80b**
  - The record's files fit spots with `fleck_tr` (F444W, LRS), sample with dynesty and mask columns by hand (39 on
    F444W, 10 on LRS); an F444W Stage 2 comment says jwst 1.8.3 ran and 1.10.2 crashed [M, old page].
  - Host: young (under 195 Myr), TESS rotation 3.15 d, X-rays saturated; Bell et al. 2023 quote about 3 % spot
    cover [I]. Triantafillides et al.'s nominal fit probably has no spot term (8 free parameters in the text, 10 in
    Table 2) [I].
  - Mie material: MgSiO3 by default, the paper fitting a grey cloud only [M, `planets.py`].
- **GJ 3470b**
  - Beatty et al. 2024: the published tables are the Pegasus reduction, their fiducial; their Eureka! and tshirt
    spectra agree with it (chi-square per degree of freedom 0.13 and 0.21) and are not tabulated [I].
  - Pegasus fits a 2D background to the whole 256 x 2048 image with rows 5-75 masked, and rows 130-140 masked in
    F322W2 for a background star [I]. Our Stage 3 crops to `ywindow` [5, 64] before its column-by-column
    background, so those rows are never read and need no exclusion [M, `s3_reduce.py` trims before
    `BGsubtraction`; `bg_row_by_row` and `grouplevel_bg` are False].
  - The pass-bar references `pass_bar_references/GJ3470b/F322W2_R100.csv` and `F444W_R100.csv` are their tables, in
    bins of 0.015 um (100 and 72 bins), whatever the `_R100` in the names says. Their F322W2 table carries a
    -163 ppm offset that the authors applied (table note G1: Sec. 2.4 and Appendix B.3); the F444W table has no
    such note. The comparison fits one constant per detector, so the offset does not enter it [M, the tables in
    `records/published_spectra/raw/beatty24_GJ3470b/`; the offset is the reference's, not ours].
- **WASP-107b**
  - Welbanks et al. 2024 remove integrations 475-490 of the F444W visit (1185/9) for a brief noise spike; their
    Eureka! Stage 5 file has `manual_clip [[475,490]]`, so 475-489 counted from 0, on a Stage 4 light curve that
    keeps every integration (Zenodo 10780449). No integration of F322W2 is removed; MIRI loses the first 800 [M,
    the Stage 5 files read].
- **WASP-17b (left out)**: Louie et al. 2025 prefer H- at 5.1 sigma (nested), 3.1 sigma against a grey cloud;
  Teq 1755 K, the coolest JWST H- claim. No H- claim below about 1500 K was found [I].

### Literature across planets

- **SO2 shoreline (Crossfield et al. 2025, arXiv:2509.14318).** A grid for one HAT-P-26b-like planet (gravity
  4.58 m/s^2), one host spectrum, VULCAN with an SNCHO network, Kzz constant with height; the shoreline is
  1 ppm of SO2 averaged over 1-100 microbar [M, `arXiv:2509.14318`].
  - Below about 600 K SO2 is very low up to 300 x solar; above it the edge is a metallicity limit [M]. Traced
    from their Fig. 1, the limit is 7.3-7.6 x solar from 800 to 1000 K, 8.7 x at 1150 K, 14 x at 1450 K and
    21 x at 1650 K [I, `records/planet_selection/so2_shoreline/trace_shoreline.log`; the values below 950 K
    were read by hand].
  - The 13 planets against it, with each planet's metallicity taken from its mass by the figure's own
    mass-metallicity axis (Welbanks et al. 2019) and the Archive composite mass: above the line HAT-P-26b,
    TOI-1130b and WASP-166b; on it HAT-P-12b; below it the other nine [I, `so2_shoreline/placement.csv`]. This
    is a figure read on an assumed relation, not a prediction of our fits: published metallicities differ from
    it (WASP-39b about 10 x solar, WASP-15b at least 15 x, Kirk et al. 2025).
  - The three planets above 1500 K need about 16-21 x solar to show SO2 on this grid, which supports the
    limitation that S/O may be only a limit there [I].
  - What the grid does not cover: 11 of the 13 planets have 1.2 to 4.8 times its gravity; the host spectrum is
    never changed in shape, only in its flux below 230 nm (0.03, 1, 30 x), and that change moves the line most
    near 850 K, where the three K-dwarf hosts' planets sit [I, their Fig. 4]; Kzz is tested from 1e5 to 1e9
    cm^2/s only, and hardly moves the line above 600 K [M].
  - Their network lacks H2CS and some C-S species [M]; the survey's 2025 network has the H2CS path.
- **Vertical mixing.** Parmentier et al. 2013 (arXiv:1301.4522) fit Kzz = 5e8 / sqrt(P_bar) cm^2/s to a
  circulation model of HD 209458b, from 1 bar to 1 microbar [M, `parmentier13_kzz.txt`]. Komacek et al. 2019
  (arXiv:1904.09676) find that Kzz rises with lower pressure and higher Teq, by about one decade at 1 mbar
  from 824 to 1650 K (about 10^8.6 to 10^9.6 cm^2/s) [I, their Fig. 11], and state that one Kzz profile for
  every species is in general not correct [M, `komacek19_kzz.txt`]. Their model stops at 0.2 mbar, below
  the 1-100 microbar layer where SO2 is counted. The survey's prior, 1e7-1e12 cm^2/s, holds these values; a
  constant cannot follow the profile ("Limitations to state in the paper").
- **Mie material.** No multi-planet MIRI study fixes one silicate. Calamari et al. 2024: bulk Mg/Si below about 0.9
  gives MgSiO3 + SiO2, above gives MgSiO3 + Mg2SiO4, so MgSiO3 is in both branches: the basis for MgSiO3 on every planet
  ("Clouds") [M]. Dubey et al. 2026 use SiO2 only for WASP-17b, radius fixed at 0.06 um [I].
- **Spot term per visit or shared.** One shared heterogeneity with data offsets has most precedent for quiet FGK
  hosts (Kepler-12b, WASP-79b, KELT-7b); per-visit fits only for TRAPPIST-1c; the WASP-52b combined fit failed [I].
  Common priors: f_het U(0, 0.5), T_het 0.5-1.2 T_phot (Pinhas et al. 2018), PHOENIX spectra [I]. Used in the
  sensitivity test ("Starspots"), not in a fit.
- **Guillot priors in print** [I]: Line et al. 2013 kappa_IR 1e-4 to 10, Tint fixed 100 K; POSEIDON defaults log
  kappa [-5, 0], log gamma [-4, 1]; Grubel et al. 2026 (pRT, WASP-39b) [-6, 2], [-3, 3], Tint 100-2000 K;
  Lothringer et al. 2025 [-3, 2], [-2, 2].
- **H- in ExoJAX.** It takes the electron and H densities and has no Saha routine, so a published free log X_H-
  cannot be used without a conversion [I, exojax 2.6.0]. Equilibrium H- stays below 1e-9 under 2500 K (Lewis et
  al. 2020) [I].
- **Combining reductions.** Dubey et al. 2026 re-reduce nothing and fit a dataset offset U(-500, 500), unit
  inferred as ppm [I]. Ahrer et al. 2026 keep an NRS1-NRS2 offset for every planet; above 50 ppm is preferred
  (Delta ln Z > 2) on several [I].
- **Solar reference in the retrieval code** [I, vulcan-retrieval code as read by the old page]: Lodders 2020 log
  eps C 8.47, N 7.85, O 8.73, S 7.15; every case starts at 10 x solar; C/O = 0.549 e^c_o; S/O x solar = e^s_o.
  The cases' own baseline C/O is 0.00295/0.00537, so the C/O prior's edges are 0.02502-1.20076, not
  0.025-1.200 (0.06 %), and their rounded S/H and O/H put the solar S/O at 0.998263 of Lodders' ratio
  (0.17 %, the same for every planet) [M, the built specs].
  WASP-39b 1 sigma half-widths in the final fit: S/O 0.19, O/H 0.09, C/O 0.10 dex [M].
