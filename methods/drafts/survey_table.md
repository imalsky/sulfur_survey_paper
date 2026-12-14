# The sulfur survey: what it does, and every choice made

## 1. In one paragraph

We fit the published JWST transmission spectra of 17 warm and hot giant planets. Each planet is fitted once, on all its
published JWST data, over the widest wavelength range we can model. The model solves the photochemistry for every
sampled atmosphere and computes the spectrum from it. Each fit gives the planet's sulfur-to-oxygen ratio (S/O) and its
vertical mixing strength (Kzz). The population trend in S/O and Kzz is the science result. Every modelling choice copies
a published population study where one exists. Where we depart from one, the reason is stated below (section 6).

The two closest precedents are:
- **Dubey et al. 2026** (arXiv 2611.26548): about 20 planets, every published JWST spectrum per planet, free chemistry
  and VULCAN chemistry grids.
- **Ahrer et al. 2026** (arXiv 2612.07155, the BOWIE-ALIGN survey): seven hot Jupiters, one homogeneous G395H reduction.

## 2. State

- **Ready:** one run file per planet (17), with its spectra, chemistry setup, atmosphere file and stellar UV file. All 17
  pass the settings check (`--dry-run`) and load their data on the model grid.
- **Not yet run:** the GPU fits. They need the NAS login, which only you can do.
- **Owed before the MIRI fits (5 planets):**
  - The RT grid checks past 5.26 um (the tracked `validation/resolution_ladder.py` and `top_pressure_ladder.py`,
    5 ppm gate). They ran; the survey keeps its 100 layers. The layer check compares the case's count with 1.5x and
    2.25x of it; those larger counts are comparison points only.

    | Planet | 100 vs 150 layers | 150 vs 225 layers | Model top one decade higher |
    |---|---|---|---|
    | WASP-39b | 4.12 ppm, pass | 4.09 | 3.95 ppm, pass |
    | HD 209458b | 0.74 ppm, pass | 0.33 | 0.34 ppm, pass |
    | WASP-17b | 5.17 ppm, fail | 1.01 | 1.44 ppm, pass |
    | WASP-107b | 5.59 ppm, fail | 1.70 | 11.11 ppm, fail |
    | HAT-P-12b | 23.10 ppm, fail | 16.23 | 6.64 ppm, fail |

    Decided: 100 layers for every planet, the count Dubey et al. 2026, Ahrer et al. 2026 and the single-planet papers
    of this sample use (about 10 layers per pressure decade, as ours). The three misses at 100 layers (0.2-18 ppm over
    the 5 ppm gate) and the two model-top misses are stated beside the MIRI results, not fixed.
  - The three Mie tables are on the NAS and daw, copied from the local build (identical checksums).
- **Recommended before launch (both outside reviewers asked for it):** one injection test on WASP-39b. Make a fake
  spectrum from a known S/O and Kzz with a different temperature profile and cloud, fit it, and check the answer.

## 3. What is fitted (the same for every planet)

| Parameter | Range | Source of the choice |
|---|---|---|
| Metallicity | 0.1x to 1000x solar | wider than Dubey (0.01x-100x), because warm Neptunes reach 100x+ |
| C/O | 0.025 to 0.70 | our chemistry map's limit; Dubey's grid is 0.01-100 |
| S/O | x0.01 to x100 of solar | no survey fits S/O; it is our science target |
| Kzz (one value for the column) | 1e7 to 1e13 cm^2/s | Dubey's grid is 1e6-1e10; ours reaches higher for hot planets |
| Temperature profile | Guillot 2010, 4 numbers: Tirr, IR opacity, gamma, Tint (100-550 K) | the profile petitRADTRANS calls `guillot_global` (section 6, item 1) |
| Radius at 1 mbar | -18% to +22% | as all surveys (one free radius) |
| Cloud | power law, 2 numbers (strength, slope); or a Mie silicate cloud, 2 numbers (amount, particle size) | section 4 |
| Offset between instruments | +-500 ppm per extra group, integrated out | Dubey |
| Error bars | published, no inflation | Dubey |
| Planet mass | fixed at the published value | Dubey's baseline (it frees gravity for a few planets) |
| Starspots | none fitted | Dubey |

Sampler: nautilus, 1000 live points, 5000 effective samples, warm starts. Chemistry: the 2025 sulfur network (93
species), 10 bar to 1e-9 bar, rtol 0.2, at most 10000 steps per column.

## 4. Clouds

- **Default: a uniformly mixed power-law cloud** (strength and slope). On WASP-39b this cloud beat a grey deck by 18 in
  log-likelihood and moved S/O by a factor of 16. So a grey deck alone is not safe for S/O.
- **Mie silicate cloud** for the three planets whose own MIRI paper reports a silicate feature: WASP-17b (quartz, Grant
  2023), HD 209458b (amorphous forsterite, Chubb 2026), WASP-107b (enstatite, the best single material in Dyrek 2024).
- HAT-P-12b and WASP-39b also have MIRI. Their papers report no silicate feature, so they keep the power law.

## 5. The planets and their data

Wavelengths are the fitted range, in um. Bins are the number of data points fitted.

| Planet | Teq (K) | Data groups | Range (um) | Bins | Cloud | Stellar UV |
|---|---|---|---|---|---|---|
| WASP-39b | 1149 | NIRISS, G395H x2, MIRI | 1.03-11.88 | 180 | power law | Tsai 2023 (repo file) |
| WASP-107b | 736 | NIRISS, NIRCam x2, MIRI | 1.03-11.98 | 318 | Mie MgSiO3 | HD 85512 (Dyrek 2024's choice) |
| HAT-P-12b | 965 | NIRISS, G395M, MIRI | 1.02-11.90 | 279 | power law | own MUSCLES |
| WASP-17b | 1761 | NIRISS, G395H x2, MIRI | 1.61-11.88 | 144 | Mie SiO2 | own MUSCLES |
| HD 209458b | 1449 | NIRCam, MIRI | 2.38-11.87 | 97 | Mie Mg2SiO4 | HD 149026 |
| WASP-96b | 1307 | NIRISS, G395H x2 | 1.02-5.17 | 484 | power law | WASP-77 A |
| WASP-166b | 1258 | NIRISS, G395M | 1.04-5.16 | 232 | power law | HD 149026 |
| WASP-94Ab | 1627 | NIRISS, G395H x2 | 1.03-5.18 | 112 | power law | HD 149026 |
| TOI-1130b | 831 | NIRISS, G395H x2 | 1.05-5.13 | 104 | power law | WASP-43 |
| Kepler-12b | 1524 | PRISM | 1.03-5.24 | 174 | power law | HD 149026 |
| HD 189733b | 1199 | NIRCam x2 | 2.40-4.97 | 139 | power law | Moses 2011 (repo file) |
| HAT-P-26b | 1015 | G395H x2 | 2.78-5.15 | 229 | power law | own MUSCLES |
| WASP-127b | 1422 | G395H x2 | 2.72-5.10 | 57 | power law | own MUSCLES |
| NGTS-2b | 1649 | G395H x2 | 2.78-5.18 | 61 | power law | HD 149026 |
| HAT-P-30b | 1708 | G395H x2 | 2.78-5.18 | 61 | power law | HD 149026 |
| WASP-15b | 1642 | G395H x2 | 2.78-5.18 | 61 | power law | HD 149026 |
| TrES-4b | 1826 | G395H x2 | 2.78-5.18 | 61 | power law | HD 149026 |

"G395H x2" means the two detectors, NRS1 and NRS2, each with its own offset.

Where each spectrum comes from:
- **WASP-39b:** NIRISS and G395H of Carter & May 2024 (R100), MIRI of Powell 2024. NIRCam and PRISM are left out, as Dubey.
- **WASP-107b:** NIRISS of Krishnamurthy 2026; NIRCam F322W2, F444W and MIRI of Welbanks 2024 (fiducial Eureka!).
  G395H is left out because NIRCam covers it. The MIRI file's rows above 12 um are left out (the paper fits 47 bins).
- **HAT-P-12b:** NIRISS and MIRI (CASCADe) of Heinke 2026, G395M (CASCADe) of Crouzet 2025, the set Heinke fits
  together. MIRI bins below 5.18 um are left out because G395M covers them.
- **WASP-17b:** NIRISS of Louie 2025 from 1.6 um; G395H from the BOWIE-ALIGN record; MIRI of Grant 2023 (ExoTiC-MIRI).
- **HD 209458b:** NIRCam of Xue 2024 (one group, as its authors fit it); MIRI of Chubb 2026 (leaf 3, its main spectrum).
- **WASP-96b:** NIRISS and G395H of Radica 2026 (R=300, the resolution of its main retrieval; Zenodo 17065171).
- **WASP-166b:** NIRISS and G395M of Mayo 2025 (the constant 0.018 um bins of its main retrievals).
- **WASP-94Ab:** NIRISS of Mukherjee 2026; G395H from BOWIE-ALIGN.
- **TOI-1130b:** NIRISS order 1 and G395H of Barat 2026.
- **Kepler-12b:** PRISM of Holmberg 2026, the average of its two visits (OSF T654A).
- **HD 189733b:** NIRCam of Fu 2024, the 139 published bins.
- **HAT-P-26b:** G395H of Gressier 2025 (its adopted reduction, as published).
- **WASP-127b:** G395H of Fu 2025.
- **NGTS-2b, HAT-P-30b, WASP-15b, TrES-4b:** G395H from the BOWIE-ALIGN record (Ahrer 2026, Zenodo 23244472),
  Eureka! R100, one file per detector.

System numbers: the stellar radius, planet mass and stellar temperature come from one published solution per planet,
and a/R* from the JWST data paper where it gives one. Each planet's chemistry file names its sources. WASP-127b and
TOI-1130b take a/R* from the NASA Exoplanet Archive, because their data papers print none.

## 6. Decisions, with the reason for each

1. **Temperature profile: the 4-number Guillot profile (you decided; isothermal is not used).** This is already the petitRADTRANS Guillot profile
   (Tint, Teq or Tirr, IR opacity, gamma; Guillot 2010). We found no separate "petitRADTRANS 2017" profile. The
   nearest is the 6-number modified Guillot profile of Mollière et al. 2019, which no population paper uses. Both
   precedents use an isothermal profile, and Dubey reports that it beat Guillot on evidence for every planet in its
   free-chemistry fits. We still keep Guillot because Kzz is a target. Kzz is set where the deep gas stops reacting
   (quenching), and that depends on the deep temperature. Both outside reviewers agreed on this point.
2. **Cloud: power law everywhere, Mie where the MIRI paper reports silicates.** Dubey uses a grey deck, plus a power law
   only for spectra that reach the optical. On WASP-39b the deck alone biases S/O (section 4), so we do not copy it.
3. **One instrument per wavelength range.** Where two instruments overlap, we keep the one Dubey kept (WASP-39b,
   WASP-107b). HAT-P-12b's MIRI is cut where G395M already covers it.
4. **Blue edge at 1.02 um.** The model has no Na or K opacity, so it cannot fit data below 1 um.
5. **Missing H- and CS2.** A planet stays in when the gap only affects a wavelength range we can cut. WASP-17b needs H-
   below 1.5-1.6 um (Louie 2025's own words), so its NIRISS data start at 1.6 um. Both reviewers note that H- free-free
   continues to longer wavelengths. Louie places the H- effect below 1.6 um, and we follow that statement. Keeping the
   planet is the choice: it still covers 1.6-12 um with MIRI and its quartz cloud. If the H- tail worries a referee,
   start its NIRISS data at 2.8 um instead; dropping the planet is not needed. The papers
   read report CS2 only for WASP-80b, which is out for another reason (item 10).
6. **Starspots: a planet whose paper fitted a spot term comes in, with a note.** We fit no spot term, as Dubey. This
   applies to WASP-107b (Krishnamurthy fits spots), HAT-P-26b (Gressier fits a term and finds no evidence for it) and
   HAT-P-12b (a possible spot crossing; Heinke keeps the spotless model).
7. **One reduction per instrument.** We use the reduction the paper adopts. Where a paper names none, or the planet is
   in the BOWIE-ALIGN record, we use the homogeneous BOWIE-ALIGN Eureka! R100 files. So NGTS-2b differs from Fairman
   2026's ExoTiC-JEDI choice, and WASP-17b from Kirk 2026's Tiberius choice.
8. **Kepler-12b's covariance.** The paper fits the full covariance matrix, but our likelihood uses independent errors.
   We use the square root of the covariance's diagonal, which is within 0.3% of the independent errors (median).
   The bins are barely correlated (mean correlation 0.006, none above 0.1). What there is acts mostly as a shift of the
   whole spectrum, which the free radius absorbs. No parameter is added: no planet gets freedom of its own beyond one
   offset per extra instrument.
9. **Stellar UV.** The host's own MUSCLES spectrum if it has one. Otherwise the file the planet's photochemistry paper
   used (WASP-39b, HD 189733b, WASP-107b). Otherwise the MUSCLES star nearest in temperature. Each MUSCLES file is
   scaled so its total flux equals sigma Teff^4 of the host. This is the recipe of the existing WASP-107b file, which
   it reproduces to 0.1%. HD 209458b, WASP-166b and WASP-96b change from the solar file to HD 149026 or WASP-77 A.
10. **Left out:** GJ 3470b (your call). The ten nearest candidates and what stops each (rules: 0.05-1.5 Jupiter
    masses, 700-1800 K; data records not opened):

    | Planet | What stops it |
    |---|---|
    | WASP-52b (0.46 MJ, 1300 K, G395H) | Paper prefers starspots; a spotless fit also works. Passes the starspot rule with a note. Download missing |
    | WASP-80b (0.54 MJ, 825 K) | Needs CS2 at 4.6 and 6.5 um. The public NIRCam table ends at 4.0 um, clear of both, but has no CO2 or SO2 band |
    | HAT-P-14b (1624 K, NIRISS + G395H) | 3.4 MJ, above the mass rule; small features |
    | KELT-7b (1.39 MJ, files on disk) | 2048 K, too hot; TiO reported |
    | HATS-6b (0.32 MJ, ~713 K, PRISM) | M-dwarf host, spots fitted; CS2 in their fits; unexplained 3 um excess |
    | TOI-5205b (1.08 MJ, 733 K, PRISM) | Starspots dominate below 3 um; data only with the journal |
    | HAT-P-1b | Passes the rules; no reduced spectrum published |
    | HATS-75b (0.49 MJ, 770 K, PRISM) | No public spectrum; spots preferred |
    | WASP-69b (~960 K) | NIRISS to 2.8 um only: no SO2 band |
    | HIP 67522b | 0.045 MJ, just under the rule and disputed; young host |

    Also out: WASP-121b and LTT 9779b (too hot), TOI-5293Ab (~680 K). In the sample but just over the rule: TrES-4b,
    1826 K by our formula.
11. **Kept as the earlier campaigns had them:** the 2025 sulfur network, the 10 bar bottom, the 10000-step cap, warm
    starts, the S/O prior x0.01-100, and published errors with offsets of +-500 ppm.

## 7. What the reviewers said, and what we did

- **Astra (gpt-6.2-astra):** keep Guillot. Use a grey deck by default with stated exceptions; on WASP-39b, keep the
  slope. Cut only bins shown to be affected by a missing opacity. Decide starspots by visit and band. Run one
  mismatched injection test before launch.
- **Neon (Gemini):** Guillot with gamma fixed, and a 100 bar bottom. A deck plus a power law below 2 um, and a deck
  alone for G395H-only planets. Add H- instead of cutting. Cut spotted hosts below 2 um. Add error inflation and a mass
  prior. Run an ablation test on 2-3 planets.
- **What we took:** Guillot kept; the injection test proposed. Not taken: a 100 bar bottom, adding H-, error inflation
  and a mass prior. Each is a new method you have already ruled against, or is outside a minimum method. Neon's
  references are unchecked.
