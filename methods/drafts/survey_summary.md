# Sulfur survey: summary

## Model

| Part | Choice |
| --- | --- |
| Chemistry | VULCAN3, 2025 sulfur network (SNCHO), photochemistry on |
| Profile | 100 layers, 100 bar to 1e-8 bar |
| Mixing | one constant Kzz per profile |
| Temperature | Guillot 4-parameter profile |
| Spectrum | correlated-k (ExoMolOP; CS2 from HITRAN2024), 10 bar to the model top |
| Clouds | power-law opacity; plus one Mie material on the MIRI planets |
| Solver | rtol 0.2, cap 10000 steps; VULCAN's steady-state test |
| Sampler | nautilus, 1000 live points, n_eff 5000 |
| Fixed | planet mass; reported error bars |
| Free nuisances | radius at the reference pressure; one offset per instrument group |

## Priors

| Parameter | Range | Shape |
| --- | --- | --- |
| Metallicity | 0.1-300x solar | log-uniform |
| C/O | 0.025-0.70 | uniform |
| S/O | 0.01-100x solar | log-uniform |
| Kzz | 1e7-1e12 cm^2/s | log-uniform |
| Tirr | 0.4-1.4 x sqrt(2) Teq | uniform |
| log10 kappa_IR (cm^2/g) | -4 to 1 | uniform |
| log10 gamma | -3 to log10 2 | uniform |
| Tint | 200-700 K | uniform |
| Radius | +-20% | log-uniform |
| Cloud log10 kappa (3.5 um) | -7 to 1 | uniform |
| Cloud slope | 0-6 | uniform |
| Mie log10 mass fraction | -11 to 0 | uniform |
| Mie log10 radius (um) | -3 to 1 | uniform |
| Offsets | +-600 ppm per group | uniform, integrated out |

## Planets

| Planet | Data | Cloud |
| --- | --- | --- |
| WASP-39b | NIRISS SOSS, NIRSpec G395H, MIRI LRS | power law + MgSiO3 |
| HAT-P-12b | NIRISS SOSS, NIRSpec G395M, MIRI LRS | power law + MgSiO3 |
| HD 209458b | NIRCam, MIRI LRS | power law + Mg2SiO4 |
| HD 189733b | NIRCam F322W2, F444W | power law |
| WASP-96b | NIRISS SOSS, NIRSpec G395H | power law |
| WASP-94Ab | NIRISS SOSS, NIRSpec G395H (reduced by Isaac) | power law |
| TOI-1130b | NIRISS SOSS, NIRSpec G395H | power law |
| WASP-166b | NIRISS SOSS, NIRSpec G395M | power law |
| HAT-P-26b | NIRSpec G395H | power law |
| WASP-127b | NIRSpec G395H | power law |
| Kepler-12b | NIRSpec PRISM | power law |
| HAT-P-30b | NIRSpec G395H (reduced by Isaac) | power law |
| NGTS-2b | NIRSpec G395H (reduced by Isaac) | power law |
| WASP-15b | NIRSpec G395H (reduced by Isaac) | power law |
| WASP-80b | NIRCam | power law (run file not built) |
| HAT-P-1b | NIRSpec G395H | power law (run file not built) |

## Methods

- Every planet gets the same model and the same priors.
- A planet enters if it passes fixed cuts: 0.05-2 Jupiter masses, Teq 700-2000 K, host at least 4000 K, a published
  JWST spectrum over 3.9-4.6 um.
- NIRSpec and NIRCam are reduced by Isaac with Eureka! at R ~ 100. NIRISS and MIRI use the published spectra.
- Each light curve we reduce gets a free error multiplier. The retrieval adds no inflation.
- Planets without our reduction yet run on their published spectra (interim).
- Each likelihood call solves the chemistry to steady state, then computes the spectrum.
- A draw counts only if the solver certifies steady state within the step cap. Otherwise it is rejected.
- A temperature profile outside the opacity tables is rejected, never clipped.
- Warm starts: each solve starts from the nearest certified profile. The run checks this itself.
- Reported per planet: metallicity, C/O, S/O, Kzz, how much the data narrow Kzz, chi-square per instrument.

## Notes

| Left out | Why |
| --- | --- |
| WASP-17b | needs the H- continuum; H- is not in the model |
| WASP-107b | its paper needs starspots; the survey fits none |
| WASP-52b | its paper needs starspots |
| TrES-4b | published masses differ by 1.85x; the fit fixes the mass |
| WASP-69b, WASP-6b, WASP-63b, WASP-131b, HAT-P-65b, HAT-P-18b, HAT-P-11b, HATS-72b, TOI-2031 Ab, TOI-4010c | public JWST data but no published spectrum: the owning teams publish first |
| DS Tuc Ab | below the mass cut |

| Known limit | Effect |
| --- | --- |
| Cold corner (Tint near 200 K) | deep quench can sit below 100 bar; not measured at 200 K |
| Hottest deep profiles (Tint 700 K, weak mixing) | do not converge; rejected and counted |
| Narrow second peaks | a peak under about 1% of a prior's width can be missed |
| One-dimensional terminator | stated, not modelled |
