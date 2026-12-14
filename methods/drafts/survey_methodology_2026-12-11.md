# Sulfur survey: methodology and decisions

A 16-planet VULCAN3 survey of S/O and Kzz. Every planet gets the same model, pipeline and priors. Planets differ only
where their data differ, and every optional term is nested so it switches off when the data cannot use it. This file
continues the decisions log. "Maintainer" marks the maintainer's own decision. "Proposed" marks a call made under a
stated rule, waiting for review. Outside reviews are named beside the decision they touched.

## Guiding principle

- One rule for all planets, never a per-planet special case.
- Extra freedom only where the data can constrain it, always nested so it collapses to the base model.
- Copy published precedent where it exists; otherwise use an objective, stated rule.

## Model (same for every planet)

| Parameter | Prior | Basis |
| --- | --- | --- |
| Metallicity | 0.1x to 300x solar, log-uniform | maintainer; Ahrer et al. 2026 use 0.1-100x; room for the Neptune-mass planets |
| C/O | 0.025 to 0.70, **uniform in C/O** | maintainer; the shape as Ahrer et al. 2026 (their range 0.1-1.5; Hood et al. 2024 compare both shapes). The edges are ours: upper edge in "C/O upper edge" |
| S/O | x0.01 to x100 solar, log-uniform | science target; no comparable photochemical giant-planet survey prior found |
| Kzz, one value per column | 1e7 to 1e12 cm^2/s, log-uniform | maintainer; Sing et al. 2024 find 10^11.6 on WASP-107b |
| Guillot Tirr | 0.4 to 1.4 x sqrt(2) Teq | earlier survey files; inside Fu, Mukherjee, Lothringer |
| Guillot IR opacity, log10(kappa / cm^2 g^-1) | **-4 to 1** (kappa up to 10 cm^2/g) | maintainer; top a decade above the ~1 cm^2/g the WASP-39b data prefer (T-P window below) |
| Guillot gamma, log10 | -3 to log10 2 | proposed: kept at 2 (earlier survey files); gamma above 1 gives an upper-atmosphere inversion, so mild inversions are allowed (gamma section) |
| Guillot Tint | 200 to 700 K | maintainer: the floor is that of the 1D-RCPE grid of Welbanks et al. 2024 (200-550 K); the top is the hottest interiors Thorngren et al. 2019 predict (Chemistry bottom below) |
| Radius at the reference pressure | +-20% | as Ahrer et al. 2026 (0.8-1.2 Rp) |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0 to 6 | a power-law opacity (no deck) |
| Mie cloud (MIRI planets) | log10 mass fraction -11 to 0, log10 radius -3 to 1 um, width 0.5 | one material per planet (Clouds below) |
| Offsets | +-600 ppm per instrument group (each detector of each visit), integrated out | measured JWST offsets reach 282 to 482 ppm |
| Planet mass | fixed | maintainer; most precise archive mass (System parameters) |
| Errors | independent per bin, as reduced | maintainer; no extra inflation in the retrieval (the in-house reductions fit an error multiplier per light curve) |

One fit per planet (maintainer): no unocculted-spot term and no cloud fraction, and no second fit of either kind (both below).

Sampler: nautilus 1.0.6, 1000 live points, n_eff 5000, f_live 0.03, 4 networks, exploration points discarded, batches
of 1584 points, chemistry warm starts checked by the run's own guard and cold spot-check (live points below). Chemistry: the 2025 sulfur network, 100 bar to
1e-8 bar (maintainer), rtol 0.2, 10000-step cap. Sampled parameters: 11 on most planets and 13 on the
three Mie planets (WASP-39b, HAT-P-12b, HD 209458b).

## Sample

- **Cuts (one rule for every planet).** Mass 0.05 to 2 Jupiter masses. Teq 700 to 2000 K. Host star at least 4000 K.
  Public JWST data over 3.9 to 4.6 um, the SO2 and CO2 bands. And a published JWST spectrum over that range
  (maintainer), so we never publish another team's data first.
- **Spot rule (maintainer).** The survey fits no starspots. So a planet whose own paper needed a spot term is dropped:
  WASP-107b and WASP-52b. Every kept planet's papers were read, and none needed one. HD 189733b is kept (maintainer):
  its paper's spot correction was fixed in advance, not fitted, and a later paper fit the same data without it, as
  we do.
- **16 planets:** WASP-39b, HAT-P-12b, HD 209458b, WASP-96b, WASP-166b, WASP-94Ab, TOI-1130b, Kepler-12b,
  HD 189733b, WASP-80b, HAT-P-26b, WASP-127b, HAT-P-1b, NGTS-2b, HAT-P-30b and WASP-15b.
- **TrES-4b dropped (maintainer).** The mass is fixed in the fit, and TrES-4b's published masses differ by a factor
  1.85 (0.498 Jupiter masses, Bonomo et al. 2017; 0.92 in older papers). No objective rule picks one.
- **WASP-17b dropped (maintainer).** It was the one planet fitted with the H- continuum, and the H- term is removed
  from the model.
- **WASP-80b** uses NIRCam only. Its MIRI spectrum is not public yet; add it when it appears.
- **Archive check.** 34 archive planets pass the first five cuts. 20 are our candidates: the 18, and the two dropped
  by the spot rule (TrES-4b, one of the 18, was later dropped for its mass, and WASP-17b with the H- term). The other 14 fail on inspection or have no published spectrum ("Planets not added").
- **Out:** planets above 2000 K, where molecules break apart.

## Data rules

- **Reductions.** We reduce NIRSpec and NIRCam data ourselves with Eureka! at R ~ 100, following BOWIE-ALIGN. The
  BOWIE-ALIGN planets use their published files. NIRISS and MIRI use published spectra.
- **Error bars.** The pipeline's errors count only photon noise, and real light curves are about 1.3 times noisier.
  So each light curve gets a free error multiplier, as BOWIE-ALIGN does (Meech et al. 2025; Ahrer et al. 2025). The
  retrieval adds no inflation of its own (maintainer).
- **Check of our reductions.** Our HAT-P-30b reduction matches the published spectrum to 0.3 sigma rms per detector,
  with no bin off by more than 2 sigma. A small common offset (+12 ppm) goes into the planet radius and does not move
  the composition. Further proof tests are running. Each other instrument mode gets one such check (NIRCam: WASP-80b
  against Bell et al. 2023).
- **Bins.** Limb darkening fixed from 3D stellar models. A bin less than half covered by data is dropped. A single
  bin more than 5 sigma from its neighbours is dropped and listed (two so far, both clearly bad, both on WASP-17b, since dropped).
- **Combining data.** Where two modes overlap, the less noisy one is kept. Every fit starts at 1.02 um. Each visit
  and detector gets its own offset; the bluest group is the reference.
- **System numbers.** Host star from the Archive composite table. Planet mass and a/R* each from the single most
  precise Archive measurement.
- **Stellar UV.** The host's own MUSCLES spectrum if it was observed, else the MUSCLES star closest in temperature,
  scaled to the host. No UV sensitivity test (maintainer).

## Model rules

- **One fit per planet (maintainer).** No starspots and no partial clouds, as the two population studies (Dubey et
  al. 2026; Ahrer et al. 2026). The free offsets absorb the grey part of any spot effect.
- **Clouds.** A power-law cloud on every planet. The three MIRI planets also get one Mie cloud material: the one their
  MIRI paper ranks best (HD 209458b Mg2SiO4), else MgSiO3 (WASP-39b, HAT-P-12b).
- **H- (maintainer):** none. The H- term is removed from the model, and WASP-17b, the one planet whose own paper
  detected it, is dropped. Below about 1800 K it is far too rare to matter.
- **C/O.** Uniform from 0.025 to 0.70 (maintainer). At high C/O the chemistry's starting guess can be unphysical;
  such a draw is rejected and counted, never silently wrong. The corrected starting guess (maintainer, now in the
  engine) cuts these failures on the 100 bar columns from 16% to 5% (TOI-1130b), 3.0% to 1.7% (WASP-39b) and 9.3%
  to 2.2% (WASP-17b, since dropped), with certification unchanged. A fallback that restarted such draws from equilibrium was tried and dropped: it
  rescued 2 of 11 and gave a likelihood that depended on the route.
- **Temperature profile.** Guillot, because Kzz is read from where the chemistry freezes out. A profile outside the
  opacity tables is rejected, never clipped; 47-73% of prior draws survive, and each report gives the fraction.
  gamma up to 2 allows mild inversions (proposed).
- **CS2.** The sulfur network makes CS2. Its opacity is a new table built from HITRAN2024 lines, since ExoMol has
  none. It likely underestimates CS2 opacity at high temperature.
- **Chemistry bottom: 100 bar, with Tint at least 200 K.** The chemistry runs from 100 bar to 1e-8 bar; the spectrum
  is computed down to 10 bar. 10 bar was too shallow: the deep chemistry freezes out below it, which moves the
  spectrum by up to 583 ppm (WASP-39b). At Tint 300 K and above, a 1000-bar bottom changes the spectrum by at most
  10 ppm over 100 bar, on all four planets tested. At Tint 100 K it changes it by up to 388 ppm. The Tint prior
  starts at 200 K (maintainer), the floor of Welbanks et al. 2024's 1D-RCPE grid, between those two tests; the change
  at 200 K is not measured, and the maintainer accepts that the cold corner of the 100-bar bottom is somewhat wrong. The 2980 K limit applies only on the spectrum's grid, where the opacity tables are read; deeper,
  the chemistry is allowed up to 6000 K, the range of its thermodynamic data. Precedent: VULCAN's own default runs
  from 1000 bar; Konings et al. 2025 (WASP-107b) went to 300 bar for cold interiors "to capture the quenching
  points". Accepted limits (maintainer: the upper atmosphere matters more, and real Kzz is not constant):
  - The cold corner of the old 300 K floor (Tint 300 K with the lowest opacity, log10 kappa -4) can put the deep
    quench below 100 bar: up to 628 ppm at strong mixing on WASP-39b, 6-14 ppm at Kzz 1e9. The corner is now Tint
    200 K, where T(100 bar) is 365-644 K across the planets (WASP-39b 502 K, against 662 K at 300 K); its change is
    not measured. The opacity prior keeps its -4 floor, Line et al.
    2013's (the Planck mean of an all-hydrogen atmosphere); a -3 floor has no published reason and would keep fewer
    draws. Each report gives the posterior mass with T(100 bar) below 1450 K and Kzz above 1e10.
  - At Tint 700 K with weak mixing, the hottest deep columns (about 4500 K) do not converge: the solver's sulfur
    bookkeeping fails there (a known float64 limit at these temperatures), and the element-budget check rejects
    them, as it should. They are counted.
- **Population trend.** Each run saves its posterior and prior density, so planets can be reweighted to a population
  model later.
- **Injection tests.** WASP-39b and the hottest kept planet, built with a different profile and cloud than the fit
  assumes. That planet was WASP-17b, now dropped; its replacement is open.

## Live points

- The setting stays at 1000 live points (maintainer); nautilus's default is 2000.
- Test problem with a known answer (a second peak, narrow in three parameters at once, holding 9% of the weight). A peak 2-3% of the prior
  wide is found with the right weight at 12 and 17 parameters. A peak 0.6-1% wide is missed in every run: at 14
  and 17 parameters, with 1000, 2000 and 3000 live points (40 runs). The answer is low by 0.08-0.10 in log evidence,
  the size of the missing 9%.
- So more live points do not fix this; the limit is how narrow a separate peak can be. Moving to 2000 would double
  the cost and buy nothing on this test. Limit to state in the paper: a separate peak narrower than about 1% of a
  prior's width can be missed.
- No repeat seeds on real planets (maintainer).

## Reporting

- **Per planet:** metallicity, C/O, S/O and Kzz. How much the data narrow Kzz (the variance contraction, with the
  weight near each prior edge). Chi-square per instrument, and reduced chi-square as a description only.
- **What the numbers mean.** They describe the gas in the photosphere; oxygen locked in deeper clouds is not counted.
  Population claims apply only to this selected sample.
- **Obliquity comparison, after the runs.** 8 planets aligned, 5 misaligned, 5 unmeasured or unclear. Compare within
  the F stars, since the cool hosts are mostly aligned. BOWIE-ALIGN found no clear C/O or metallicity difference; no
  one has compared S/O. Table: `scratch/survey_decisions/obliquity/obliquity.csv`.
- **Not adopted (maintainer):** error inflation in the retrieval, a mass prior, prior-against-posterior plots, a
  free-chemistry comparison, a UV sensitivity test, repeat seeds and a two-limb injection test.

## State of the build

- Code and engine: done and pushed (C/O prior shape, Kzz contraction, CS2 and SiO tables).
- Run files: four planets built and checked (WASP-94Ab, NGTS-2b, HAT-P-30b, WASP-15b; WASP-17b, the fifth, is
  dropped). An audit
  traced every bin to its published source and found no synthetic data. Ten more have interim run files: the same
  model, priors and chemistry on their published spectra, replaced when our reductions exist. WASP-80b and HAT-P-1b
  have no run file yet. Old unused run files and configs are deleted (git keeps them).
- HAT-P-30b's in-house reduction is checked against its published spectrum: the bins agree once an error factor is
  fitted; a leftover +12 ppm shift on both detectors (from the white-light orbit fit) is absorbed by the free radius;
  two bins that moved with the pipeline version were one hot pixel per detector, flagged by the current reference
  files.

## Open, for the maintainer

1. Start dependence, being investigated: on 3 of 14 test draws, two converged routes give deep NH3 0.6 dex apart.
2. Which planet replaces WASP-17b in the injection tests (the hottest kept planet).
3. Two checks the oracle asks for are not yet run: the RT-grid convergence ladders, and the absorber leave-one-out
   screen for the hottest planets.

## Planets not added

None is added (maintainer). Two are dropped by the spot rule, ten have no published spectrum yet, one fails the
mass cut, and one went with the H- term.

| Planet | Public JWST data | Why not |
| --- | --- | --- |
| WASP-107b | NIRISS, NIRCam, MIRI | its paper needs starspots (Krishnamurthy et al. 2025) |
| WASP-52b | G395H | its paper needs starspots (Pan et al. 2026) |
| WASP-69b | G395H (the NIRCam visits are eclipses) | no published spectrum |
| WASP-6b | PRISM | no published spectrum |
| WASP-63b | G395H | no published spectrum |
| WASP-131b | G395H | no published spectrum |
| HAT-P-65b | PRISM, two visits | no published spectrum |
| HAT-P-18b | G395M | no published spectrum |
| HAT-P-11b | G395H, two visits | no published spectrum; active host |
| HATS-72b | G395M, PRISM | no published spectrum |
| TOI-2031 Ab | G395H | no published spectrum |
| TOI-4010c | PRISM | no published spectrum |
| TrES-4b | G395H | published masses differ by a factor 1.85, and the fit fixes the mass |
| WASP-17b | NIRISS, G395H, MIRI | dropped with the H- term (maintainer) |
| DS Tuc Ab | - | below the mass cut (the archive's 1.30 Jupiter masses is an upper limit) |

## Sources

- [Dubey et al. 2026](https://arxiv.org/html/2611.26548)
- [Ahrer et al. 2026, BOWIE-ALIGN survey](https://arxiv.org/abs/2612.07155)
- [Kirk et al. 2026, BOWIE-ALIGN colours](https://arxiv.org/abs/2612.07154)
- [Penzlin et al. 2024](https://arxiv.org/abs/2407.03199)
- [Welbanks et al. 2024, WASP-107b interior](https://arxiv.org/abs/2405.11018)
- [Krishnamurthy et al. 2025, WASP-107b NIRISS](https://arxiv.org/abs/2505.20588)
- [Line & Parmentier 2016](https://arxiv.org/abs/1511.09443)
- [Lange 2023, nautilus](https://arxiv.org/abs/2306.16923)
- [Pan et al. 2026, WASP-52b G395H](https://arxiv.org/abs/2609.21810)
- [Triantafillides et al. 2026, WASP-80b](https://arxiv.org/html/2604.13168v2)
- [Thorngren et al. 2019](https://arxiv.org/abs/1907.07777)
- [Andrae et al. 2010](https://arxiv.org/abs/1012.3754)
- [Meech et al. 2025, TrES-4b](https://arxiv.org/abs/2503.24280)
- [Ahrer et al. 2025, WASP-94Ab](https://arxiv.org/abs/2505.11224)
