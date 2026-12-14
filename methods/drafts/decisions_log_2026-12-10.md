# Sulfur survey: final decisions log

An 18-planet VULCAN3 survey of S/O and Kzz in which every planet gets the same model, pipeline and priors. Planets differ only where their data differ, and every optional term is nested so it switches off when the data cannot use it.

## Guiding principle

- One rule for all planets, never a per-planet special case.
- Extra freedom only where the data can constrain it, always nested so it collapses to the base model.
- Copy published precedent where it exists; otherwise use an objective, stated rule.

## Model (same for every planet)

| Parameter | Prior | Note |
| --- | --- | --- |
| Metallicity | 0.1x to 1000x solar | wide for warm Neptunes |
| C/O | 0.025 to 0.70 | chemistry-map limit (open question 6) |
| S/O | x0.01 to x100 solar | science target |
| Kzz (one value per column) | 1e7 to 1e12 cm^2/s | Dubey and Konings stop at 1e10 |
| Guillot profile | Tint 100 to 550 K; Tirr, IR opacity, gamma open | open question 7 |
| Radius at 1 mbar | +-20% | symmetric |
| Power-law cloud | strength, slope | MacDonald & Madhusudhan 2017 form |
| Mie silicate cloud | amount (log-uniform to near zero), particle size | 5 MIRI planets, added to the power law |
| Unocculted spots | covering fraction, spot T, photosphere T (prior from host Teff) | every planet |
| Offsets | +-600 ppm per detector group | integrated out |
| Planet mass | fixed, composite table | |
| Errors | independent per-bin, as reduced | no inflation |

That is 14 physical parameters, or 16 on MIRI planets, plus offsets. Sampler: nautilus, 1000 live points, warm starts. Chemistry: the 2025 sulfur network (93 species), 10 bar to 1e-9 bar, rtol 0.2, 10000-step cap.

## Sample

- **18 planets:** the original 17 plus HAT-P-1b (NIRSpec G395H, 2.7 to 5.3 um; arXiv 2608.28538), which was out only because no spectrum had been downloaded.
- **Conditional:** WASP-80b (open question 2). **Under review:** GJ 3470b (open question 9).
- **Out:** WASP-121b, KELT-7b and others above about 2000 K, because of thermal dissociation, which H- alone does not fix.

## Data rules

- **Reductions.** All NIRSpec (G395H, G395M, PRISM) and NIRCam data are reduced in-house with Eureka! at R100, following BOWIE-ALIGN (Ahrer et al. 2026). Existing BOWIE-ALIGN files are used as they are. NIRISS SOSS and MIRI LRS keep their published spectra. Replaced spectra include WASP-107b and HD 189733b NIRCam, HAT-P-26b, WASP-127b, WASP-96b, WASP-166b, TOI-1130b, HAT-P-12b G395M and Kepler-12b PRISM.
- **Resolution.** In-house modes at R100; published modes as published, as Dubey does. Rebinning published spectra to R100 was rejected: BOWIE-ALIGN reaches R100 from raw data, and Davey et al. 2025 find cloudy spectra lose information when binned. Cross-planet residual maps use a common grid for plotting only.
- **Overlaps.** Keep the dataset with smaller errors over the overlap and cut the other at the handoff. Keeping all overlaps was rejected because mode-to-mode offsets can depend on wavelength.
- **Blue edge.** 1.02 um for all, with H- planned (open question 5). A 1.6 um edge for all was rejected because it loses the 1.15 and 1.4 um water bands and the haze slope.
- **Errors.** Independent per-bin errors from each reduction; the Kepler-12b covariance workaround is dropped. Multiple visits in one mode are combined the same way everywhere.
- **System parameters.** NASA Exoplanet Archive Planetary Systems Composite Parameters for every physical parameter. a/R\* and inclination come from each in-house white-light fit and are held fixed for the spectroscopic fits.
- **Offsets.** One per detector or segment, +-600 ppm, for every planet. Measured JWST offsets reach about 282 to 482 ppm.
- **Stellar UV.** MUSCLES for every host: its own spectrum if observed, else the nearest-Teff MUSCLES star, scaled to sigma Teff^4. Dropped: Tsai 2023, Moses 2011 and HD 85512 files, so the photochemistry no longer matches those papers exactly.
- **Occulted spots.** In every in-house reduction, crossings found in the white-light curve are masked or modelled the same way. Published spectra keep their authors' treatment.

## Model rules

- **Clouds.** Mie is added on MIRI planets because only spectra reaching 8 to 10 um see the silicate feature, which can otherwise be read as SO2 and inflate S/O. Current materials: WASP-17b SiO2, HD 209458b Mg2SiO4, WASP-107b MgSiO3, and MgSiO3 for WASP-39b and HAT-P-12b (open question 1). Expect the power law and Mie cloud to trade off at short wavelengths.
- **Unocculted spots.** Standard single-population model for all; zero covering fraction gives the spotless model. Detected at 5.8 sigma on K-dwarf host HAT-P-18.
- **Temperature profile.** Guillot over isothermal, because Kzz is inferred from quenching. Dubey found isothermal preferred on evidence in free chemistry; isothermal stays the fallback.
- **Population trend.** Reweight each planet's full posterior by the population model over the sampling prior, so planets count by how well they constrain S/O and Kzz. This handles the 57 to 484 bin spread. Evidence compares models only within a planet.
- **Injection tests.** WASP-39b and one G395H-only planet (for example TrES-4b), built with a different temperature profile and cloud than the fit assumes.
- **Not adopted.** A prior-against-posterior plot per planet, a 100 bar bottom, error inflation and a mass prior.

## Open questions to review

1. **Mie material.** Use MgSiO3 for all 5 MIRI planets to match the uniform rule, or keep the per-paper materials?
2. **CH2S chemistry.** Does the network include the CH2S pathway? Without it, cool methane-bearing planets (for example TOI-1130b, HAT-P-12b) may hold sulfur in CS2 the model cannot make, biasing S/O. This also decides WASP-80b; if added, it needs room-temperature HITRAN CS2 lines, spot-crossing modelling and a public MIRI spectrum (arXiv 2604.13168).
3. **Spot covering fraction across visits.** One value per planet assumes constant activity across visits years apart. Accept and state it, or vary it by visit?
4. **Published NIRISS and MIRI spectra.** Their geometry, limb darkening and reductions differ from the in-house ones. Is a consistency check against the white-light fits enough?
5. **H- opacity.** Add ExoJAX OpaHminus (John 1988) with electrons from an analytic Saha calculation for Na and K, if justified (Ohmic-dissipation papers use K near 1500 K; check alkali condensation). Fallback: start planets above about 1600 K at 1.6 um.
6. **C/O range.** Find what sets the 0.70 limit and whether it can reach about 1.5 to 2 with stable convergence. Until then, check for posteriors piling up at 0.70.
7. **Guillot priors.** Set Tirr, IR opacity and gamma: conservatively wide, published basis, one rule for all.
8. **Offset reference group.** Pick one rule for the reference group (for example the in-house NIRSpec or NIRCam data).
9. **GJ 3470b and the sample cut.** Is adding it easy and reasonable? "Neptune" is not a uniform reason, since HAT-P-26b and WASP-107b are Neptune-mass. For: mass leverage and an SO2 detection. Against: an M-dwarf host (different UV, stronger spots) and Teq near 600 K in the CS2 regime. Either way, state the sample as an explicit cut, such as a Teq range.

## What to do, in order

- [ ] NAS login for the GPU fits.
- [ ] Put the Mie tables on the NAS and run the RT grid checks past 5.26 um.
- [ ] Check every host against the MUSCLES v24 list ([MAST](https://archive.stsci.edu/hlsp/muscles)) and assign each UV file.
- [ ] Pull composite system parameters for all 18 planets.
- [ ] Reduce all NIRSpec and NIRCam data with Eureka! at R100, with white-light geometry fits and the uniform spot-crossing treatment.
- [ ] Apply the overlap precision rule to the new spectra.
- [ ] Confirm WASP-107b's MIRI offset (Welbanks: +282 ppm) sits inside +-600 ppm.
- [ ] Make every run save its posterior samples, weights and sampling prior.
- [ ] Run the injection tests.
- [ ] **Final step: regenerate all 18 run files** with the new spectra, parameters, UV files and priors, then rerun the dry-run checks.

## Sources

- [Dubey et al. 2026](https://arxiv.org/html/2611.26548)
- [Davey et al. 2025, binning](https://arxiv.org/html/2407.09296)
- [Konings et al. 2025, WASP-107b](https://arxiv.org/pdf/2508.00177)
- [Triantafillides et al. 2026, WASP-80b](https://arxiv.org/html/2604.13168v2)
- [HAT-P-1b G395H](https://arxiv.org/abs/2608.28538)
- [Welbanks 2024 data](https://zenodo.org/records/10780449)
