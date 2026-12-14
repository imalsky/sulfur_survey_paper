# Sulfur survey: methodology and decisions

An 18-planet VULCAN3 survey of S/O and Kzz. Every planet gets the same model, pipeline and priors. Planets differ only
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
| Metallicity | 0.1x to 1000x solar, log-uniform | a broad survey prior; wider than Ahrer et al. 2026 (0.1-100x) |
| C/O | 0.025 to 0.70, **uniform in C/O** | maintainer; the shape as Ahrer et al. 2026 (their range 0.1-1.5; Hood et al. 2024 compare both shapes). The edges are ours: upper edge in "C/O upper edge" |
| S/O | x0.01 to x100 solar, log-uniform | science target; no comparable photochemical giant-planet survey prior found |
| Kzz, one value per column | 1e7 to 1e12 cm^2/s, log-uniform | maintainer; Sing et al. 2024 find 10^11.6 on WASP-107b |
| Guillot Tirr | 0.4 to 1.4 x sqrt(2) Teq | earlier survey files; inside Fu, Mukherjee, Lothringer |
| Guillot IR opacity, log10(kappa / cm^2 g^-1) | **-4 to 1** (kappa up to 10 cm^2/g) | maintainer; top a decade above the ~1 cm^2/g the WASP-39b data prefer (T-P window below) |
| Guillot gamma, log10 | -3 to log10 2 | proposed: kept at 2 (earlier survey files); gamma above 1 gives an upper-atmosphere inversion, so mild inversions are allowed (gamma section) |
| Guillot Tint | 100 to 800 K | maintainer; Thorngren et al. 2019 predict up to about 700 K |
| Radius at the reference pressure | +-20% | as Ahrer et al. 2026 (0.8-1.2 Rp) |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0 to 6 | a power-law opacity (no deck) |
| Mie cloud (MIRI planets) | log10 mass fraction -11 to 0, log10 radius -3 to 1 um, width 0.5 | one material per planet (Clouds below) |
| H- bound-free (WASP-17b only) | log10 number fraction -14.6 to 0 | maintainer; Dubey et al. 2026's rule; their prior is a mass fraction, 10^-14.6 to 10^0.4 (H- below) |
| Offsets | +-600 ppm per instrument group (each detector of each visit), integrated out | measured JWST offsets reach 282 to 482 ppm |
| Planet mass | fixed | maintainer; most precise archive mass (System parameters) |
| Errors | independent per bin, as reduced | maintainer; no extra inflation in the retrieval (the in-house reductions fit an error multiplier per light curve) |

One fit per planet (maintainer): no unocculted-spot term and no cloud fraction, and no second fit of either kind (both below).

Sampler: nautilus 1.0.6, 1000 live points, n_eff 5000, f_live 0.03, 4 networks, exploration points discarded, batches
of 1584 points, chemistry warm starts checked by the run's own guard and cold spot-check (live points below). Chemistry: the 2025 sulfur network, 10 bar to
1e-8 bar (maintainer), rtol 0.2, 10000-step cap. Sampled parameters: 11 on most planets, 13 on the
three Mie planets (WASP-39b, HAT-P-12b, HD 209458b) and 14 on WASP-17b (Mie and H-).

## Sample

- **The cut (proposed, objective rule):** mass 0.05 to 2 MJ; Teq 700 to 2000 K, with Teq = Teff / sqrt(2 a/R*); host
  Teff at least 4000 K; public JWST data covering 3.9 to 4.6 um (the SO2 and CO2 band).
- **Sixth condition (maintainer):** a published JWST transmission spectrum covering 3.9 to 4.6 um. This keeps the ten
  unpublished candidates out (Planets not added). It applies with no exception:
  - **HAT-P-1b passes:** its G395H spectrum is published (Ashtari et al. 2026, AJ, a Grand Tour paper; arXiv:2608.28538).
    An earlier note here called it unpublished; that was wrong. Its data are reduced in-house like the other non-BOWIE
    NIRSpec planets and compared with the published spectrum.
  - **Planets whose own paper needs a spot term are dropped (maintainer).** The survey fits no spots, so a planet
    whose JWST paper found unocculted spots necessary on the data we use would carry a known bias. Two do: WASP-107b
    (Krishnamurthy et al. 2025, 5.2 sigma on NIRISS, water 40x too high without spots) and WASP-52b (Pan et al. 2026,
    spots needed on G395H). Both pass the six conditions and are left out by this rule.
- **18 planets:** the original 17 without WASP-107b, plus HAT-P-1b and WASP-80b. Every kept planet's JWST papers were
  read for an unocculted-spot term: none needs one. Nine never fit one; eight tested it and found no evidence
  (WASP-96b, WASP-166b, WASP-94Ab, Kepler-12b, WASP-80b, HAT-P-26b, HAT-P-30b, TrES-4b). Borderline, kept (maintainer):
  HD 189733b, whose fiducial NIRCam spectrum (Fu et al. 2024) carries a fixed dilution correction from ground
  photometry, not a fitted term; Zhang et al. 2024 refit the same data with a free visit offset instead, which is what
  this survey does on its own reduction (it applies no dilution correction). Kepler-12b's paper cannot rule out spots changing between its two visits
  (ln B 2.2-3.3, against 6.5 for changing clouds); each visit has its own free offset here.
- **WASP-80b (maintainer: added, NIRCam only):** the F322W2 and F444W transits of programme 1185, reduced in-house. The
  MIRI LRS transit would be used as published (Data rules), but its spectrum is not public: the Exoplanet Archive holds
  no WASP-80b spectrum past 4.1 um (queried), and the paper (Triantafillides et al. 2026) gives no data link (its
  Zenodo link is "to be created on final submission"). Add it when it appears. Until then CS2 is seen only through its
  4.6 um band in F444W.
- **Archive-wide check (done):** 804 planets pass the first four cuts and 34 pass all five. These 34 hold the 20 candidates (the 18 survey planets and the two dropped by the spot
  rule). Of the other 14: three have public JWST data whose phase is not this planet's transit (HIP 67522c, TOI-849b,
  WASP-47b), so they fail the fifth condition on inspection; DS Tuc Ab fails the mass cut (below). The remaining ten
  have public JWST transits; with DS Tuc Ab they are: WASP-69b, WASP-6b, WASP-63b, WASP-131b, HAT-P-65b, HAT-P-18b,
  HAT-P-11b, HATS-72b, TOI-2031 Ab, TOI-4010c and DS Tuc Ab. They and WASP-52b were missed at first because the
  original list needed a published reduced spectrum; the in-house reductions need only public raw data.
  - **DS Tuc Ab is out:** the archive's 1.30 MJ is an upper limit entered as a mass. RV work puts it below 14.4 Earth
    masses (0.045 MJ), under the cut, and the host is 30-60 Myr old.
  - **WASP-52b** has a published G395H spectrum (Pan et al. 2026) and is out by the spot rule. The other ten have no
    published 3-5 um spectrum found; several were observed in 2025 and their teams are likely writing.
  - **Not added (maintainer):** none of the other ten; reasons in "Planets not added" at the end.
- **Out:** planets above 2000 K (WASP-121b, KELT-7b), where thermal dissociation dominates; GJ 3470b (by the cut).

## Data rules

- **Reductions.** NIRSpec (G395H, G395M, PRISM) and NIRCam are reduced in-house with Eureka! at R100, following
  BOWIE-ALIGN (Ahrer et al. 2026). NIRISS SOSS and MIRI LRS keep their published spectra.
- **Limb darkening (proposed; both reviews):** fixed from Stagger 3D models, with a linear trend in time.
- **Known-answer check:** HAT-P-30b is reduced in-house and compared with the BOWIE-ALIGN spectrum. Pass: residual
  rms below 1 sigma and fewer than 10% of bins beyond 2 sigma per detector, after the mean offset is removed. A
  bit-identical match is not expected (pipeline and calibration versions differ); agreement within errors is the
  target. Result (all 61 bins, bin edges identical to the published ones): NRS1 offset +12.0 ppm, rms 0.25 sigma; NRS2
  +11.9 ppm, rms 0.30 sigma; no bin beyond 2 sigma. White-light fits match the paper's Table 2: Rp/R* 0.11020 vs
  0.110156 and 0.10989 vs 0.10991, a/R* within 0.02, inclination within 0.03 deg, mid-transit time within 1.3e-5 d. The paper's own two reductions (Eureka! and Tiberius, same data) differ from each other
  by 0.39-0.41 sigma rms, so ours is closer to their Eureka! spectrum than their Tiberius one is.
  - **Error bars (found and explained):** the pipeline's error on each light-curve point counts only photon noise.
    Our light curves scatter 1.28 (NRS1) and 1.32 (NRS2) times more than that, from detector noise. Our first fit did
    not allow for this, so its depth errors came out at 0.75-0.78 of the published ones. BOWIE-ALIGN fits a free error
    inflation term on each spectroscopic light curve (Meech et al. 2025, TrES-4b; Ahrer et al. 2025, WASP-94Ab);
    Eureka! calls it scatter_mult. Scaling each channel's errors by its own scatter gives 0.99 and 1.00 of the
    published errors. The fix, for every in-house reduction: the same free multiplier per light curve. This is a
    light-curve step, before the spectrum exists; the retrieval adds no inflation of its own.
  - **Why not bit-identical:** the paper used jwst 1.12.2 with calibration context pmap 1253; we used jwst 2.0.1, pmap
    1535 and Eureka! 1.4 (theirs is not stated). Their configuration files and sampler seeds are not published. emcee
    is random, so even the same code on the same data gives a slightly different median each run. A bit-identical
    match is therefore not a test anyone can pass; the test is agreement within the noise these differences make.
  - **Independent audit (read-only, every stage):** no error found that biases a depth beyond the items here. Every
    configuration key matches the paper and is read by Eureka! 1.4; bin edges equal the published ones to 5e-7 um; the
    per-bin limb darkening and the white-light orbit reach the fits (the saved models are rebuilt exactly); 925
    integrations are used, as in the paper; no red noise (binned-residual beta 0.92-0.99); emcee runs over 40
    autocorrelation times; an independent least-squares refit matches within 2.5 ppm; no slope against the published
    spectrum (6 +/- 39 and -19 +/- 37 ppm/um). Findings:
    - The limb-darkening cut mu_min is 0.2 in our template (Eureka!'s default is 0.1); the paper does not state it.
      It shifts every depth nearly uniformly: +19/+16 ppm at 0.1, -14/-12 ppm at 0.3 (NRS1/NRS2). That alone can make
      the +12 ppm offset. In the survey fit a common shift of both detectors goes into the reference radius, so it does
      not move the composition.
    - The extra scatter (1.22 and 1.29 times the photon noise) is already present per pixel column before binning, so
      the pipeline errors are photon-only and the error multiplier is the right fix.
    - ExoTiC-LD falls back to the nearest Stagger model (6500 K, log g 4.5, [M/H] 0) for a 6304 K, log g 4.36 star;
      likely the same in the paper (same code).
    - The last bin of each detector is only partly covered by data (NRS1 84%, NRS2 41%). Proposed for the survey
      builder: drop a bin with less than half its pixels.
    - The pass test cannot see a common bias of tens of ppm, because it removes the mean offset first; the comparison
      should also report the raw offset, the slope and the error ratio.
  - **Fixed in the reduction driver after the audit:** (1) a free error multiplier per light curve (Eureka!'s
    scatter_mult, uniform 0.5-5) in the Stage 5 template; (2) a bin the extracted spectrum covers for less than half
    its width is dropped and the drop is printed (on HAT-P-30b: the NRS2 bin 5.154-5.205 um, 41% covered; NRS1's
    last bin, 84% covered, stays); (3) the comparison matches bins by centre and also reports the rms with the offset
    kept (0.33 and 0.34 sigma) and the slope of the difference (6 +/- 39 and -19 +/- 37 ppm/um, none). mu_min stays at
    0.2: the paper does not state it, 0.2 is Eureka!'s template value, and 0.1 would raise our offset to about +31 ppm.
    Published spectra used as survey inputs keep their own edge bins, whose coverage we cannot see.
  - **Single-bin outliers (proposed, by rule: an objective, stated rule).** The builder drops any bin more than 5 of
    its own errors from the median of its six neighbours. A real absorption feature spans several bins at R~100, but
    the rule cannot prove a dropped bin is bad, so every dropped bin is listed with its reason. On the six built planets it drops two WASP-17b bins, both in the published tables: the first NRS1
    bin at 2.804 um (+3500 ppm, 12.7 sigma, a partly covered edge bin) and a NIRISS bin at 2.058 um (-2280 ppm,
    26.5 sigma). Together they would have added about 870 to the chi-square (WASP-17b keeps 186 bins). No other planet has one.
  - **Proof plan:** (1) refit with the error multiplier; (2) rerun stages 1-5 with jwst 1.12.2 and pmap 1253, the
    paper's versions, which should shrink the residuals to the sampler's own noise; (3) refit our stage 5 with a second
    seed to measure that noise; (4) inject a known spectrum into our light curves and recover it.
  - PRISM, G395M and NIRCam each need one such check; the NIRCam one is WASP-80b's F322W2 against Bell et al. 2023.
- **Resolution.** In-house modes at R100; published modes as published.
- **Overlaps (maintainer's rule, made objective):** over a range two modes share, the mode with the smaller median
  error per unit wavelength (sigma x sqrt(bin width)) is kept, and the other is cut over the winner's span.
- **Blue edge.** 1.02 um for every planet.
- **Repeated visits (proposed; both reviews):** each visit is its own group with its own offset.
- **Offset reference (proposed):** the bluest group of the homogeneous Eureka! reduction.
- **System parameters (proposed, one rule):** host star from the Archive composite table; planet mass and a/R* each
  from the single Archive row that measured them most precisely. WASP-17b's composite a/R* gives Teq 1546 K against
  1755 K published; the rule gives 1737 K.
- **Stellar UV.** MUSCLES for every host: its own spectrum if observed, else the nearest-Teff MUSCLES star, scaled to
  sigma Teff^4 with a blackbody tail.

## Model rules

- **Clouds (maintainer: one material, no averaging).** Mie is added on the MIRI planets: the single material the
  planet's MIRI paper ranks best, MgSiO3 where none is detected. WASP-17b SiO2 (Grant et al. 2023); HD 209458b Mg2SiO4
  amorphous (Chubb et al. 2026); WASP-39b and HAT-P-12b MgSiO3. (Had WASP-107b stayed, its material would be solid
  SiO: Dyrek et al. 2024, Suppl. Table 3, rank single SiO first at 7.8 sigma, MgSiO3 6.6, SiO2 5.1. The engine has an
  SiO table for it.)
- **Unocculted spots (maintainer: none, and one fit per planet).** No spot term in any fit, as the two population
  retrievals do (Dubey et al. 2026, 20 planets; Ahrer et al. 2026, 7 planets on F stars). A free grey offset per group
  absorbs the grey part of any contamination. Rackham et al. 2019 give covering fractions of about 0.1% for F dwarfs
  and 2-4% for late-K dwarfs. Planets whose own paper needs spots are dropped (Sample). A second fit per planet with a
  spot term, and a rule picking between the two fits, was built and withdrawn: the maintainer wants one fit per
  planet.
- **H- (maintainer: Dubey et al. 2026's rule).** A free, height-constant number fraction of the John (1988)
  bound-free continuum, only on a planet whose own JWST paper detected H-. In the survey that is WASP-17b alone (Louie
  et al. 2025, 5.1 sigma). Dubey et al. use the same rule (WASP-17b and WASP-121b; the latter is above our 2000 K cut).
  WASP-94Ab carried H- under an earlier wavelength rule; neither of its papers mentions H-, and it drops the term.
  KELT-7b's paper fits H-, but KELT-7b is out of the sample (2048 K).
  - Why not on every planet: a Saha estimate (H2 = 2H, Na and K ionization, 1-100x solar) gives an equilibrium log10
    X of about -20 at 1000 K, -14.2 at 1500 K and -12 at 1800 K. Our model needs about -12 to move the depth by 3 ppm.
    On cool planets a free H- term has no physical source and only trades with the cloud.
  - Speed and physics checked: the RT costs the same with H- (23.4 s against 24.4 s per spectrum on a CPU test
    column). The effect is exactly zero past 1.65 um and grows to the blue (155 ppm at 1.02-1.2 um at Louie's
    -10.19).
  - Hydrogen agreed with gating H- and suggested a ceiling of -6 instead of 0. Kept at 0: Dubey's range, cut where a
    number fraction stops making sense.
- **C/O prior shape (maintainer: uniform in C/O).** The old prior, log-uniform, put half its mass below C/O 0.13. The
  new run-file key `c_o_prior_shape: linear` makes C/O uniform on the same edges. Hydrogen agreed; its suggested
  log-uniform second fit is not adopted (one fit per planet).
- **C/O upper edge (maintainer: do not go above 1 if hard).** The edge is the elemental map's bound: the map's
  oxygen-only compensation must stay positive. The bound depends on the baseline-metallicity stage-1 column, not on
  the drawn metallicity (an earlier note here that CO2 tightens it at high metallicity was wrong). On the 10x-solar
  column it allows about C/O 0.97. Measured over the prior on six planets: the map's positivity test covers every
  layer, and in the top layers (above about 1e-7 bar), where low Kzz leaves almost no oxygen (O/M near 1e-21), the
  bound falls to about 0. So no positive edge is safe for every draw, and the current 0.70 already lies past the bound
  for part of the prior. Such a draw gets a non-finite start and is rejected (log L = -inf), never silently wrong: in
  98 random prior draws, 7 had a bound below the edge, all with Kzz below about 1.6e8 cm^2/s (ln of Kzz / 1e9 below -1.8), losing about 1.5% of the uniform-C/O
  range on average and more in cool, low-Kzz corners. Raising the edge, or making the map ignore near-empty top
  layers, is an engine decision for the maintainer (Open). A posterior piling up at the edge is reported.
- **IR opacity (maintainer: top at 1).** In 200,000 prior draws per planet, 47-73% of profiles stay inside the
  120-3380 K opacity window with [-4, 1]. A draw whose profile leaves the window is rejected, never clipped. Each
  report gives the window's survival fraction, and the posterior is read against the accepted joint prior (the
  retrieval's rule). Hydrogen: fine, or [-4, 0].
- **Cloud fraction (maintainer: not fitted).** The run-file key `infer_cloud_fraction` exists (depth = phi D(cloud) +
  (1 - phi) D(clear), Line & Parmentier 2016), but no survey fit uses it: one fit per planet.
- **Temperature profile.** Guillot, because Kzz is inferred from quenching.
- **gamma top (proposed: keep 2).** In the Guillot profile gamma is the ratio of visible to infrared opacity; gamma
  above 1 heats the upper layers (an inversion), below 1 cools them. The top at 2 allows mild inversions that hot
  planets near 1800 K might show, and the prior is nested: if the data want no inversion, gamma stays below 1. A top
  at 1.5 differs only in how strong an inversion is allowed; neither is a published survey value. No reason found to
  move it.
- **CS2.** The 2025 network carries the H2CS mechanism that makes CS2. Its opacity table is built from HITRAN2024
  lines in the ExoMolOP format (no ExoMol list exists; limits in "State of the build"). It matters for the cool
  planets and WASP-80b.
- **Population trend.** Reweight each planet's posterior by the population model over the sampling prior. Every run
  saves its posterior points, weights and the stated prior's density at each point.
- **Injection tests.** WASP-39b and TrES-4b, built with a different temperature profile and cloud than the fit
  assumes.

## Live points

- nautilus's default is 2000; its paper (Lange 2023) asks users to check that results do not move with the number of
  live points. The production setting is 1000, chosen on an earlier real-posterior test.
- The earlier 17-parameter stand-in test is not on disk, so it was rebuilt: a correlated target with a 9% narrow second
  mode, a banana, mass piled on a lower edge and a rejected region, with the evidence known exactly. It runs at the
  production settings.
- Calibration (the rebuilt test must reproduce the recorded 12-parameter pass and 17-parameter miss): at 12
  parameters and 1000 live points, all 4 seeds find the narrow mode with the right weight and the evidence within
  0.015, for both mode widths tried. At 17 parameters it also passes in all 8 runs (evidence within 0.006, narrow-mode
  weight 0.087-0.094 against 0.091, and 0.118-0.124 against 0.123). So the rebuilt target does not reproduce the
  recorded 17-parameter miss: it is easier than the lost one, and it cannot by itself show that 1000 is too few.
- Harder variants (17 parameters, narrow mode 0.01 and 0.006 wide, 4 seeds each) fail at 1000 live points in all 8
  runs: the narrow mode gets weight 1e-9 to 3e-6 against 0.090, and the evidence is low by 0.085-0.100 (the log of
  the missing 9%). So a narrow, isolated second mode with a tenth of the mass can be missed outright at 1000 live
  points in 17 dimensions. The same set is running at 2000 and 3000 live points to find the setting that finds it.
- The survey's largest fit is now 14 parameters (WASP-17b). The hard set is running at 14 parameters with 1000 and
  2000 live points. Proposed, one rule for every planet: if 1000 passes at 14 it stays; if not, every fit moves to
  2000. WASP-17b stays either way (the maintainer leans to keeping it and its H- term; dropping a planet for sampler
  cost would be a per-planet exclusion).

## Reporting

- **Kzz constraint (maintainer).** Each report's derived block gives lnKzz's variance contraction, 1 - posterior
  variance / prior variance (Betancourt 2018). 0 means the posterior is as wide as the prior; near 1 means the data
  pin Kzz. It can be negative, when the posterior piles at both prior edges. It measures narrowing only: a posterior
  pushed against one edge also scores high, so the table gives the weight near each edge too, and draws the
  chemistry rejects (C/O upper edge) narrow the posterior without data; the report's rejection map shows where. The
  paper table quotes it per planet, so an unconstrained Kzz is visible.
- **Fit quality.** Each run's report already gives the chi-square per instrument group and in total, with the bin
  count and p-value. The paper table quotes chi-square / (bins - parameters) per planet, counting the integrated offsets as
  parameters. It is descriptive: for bounded, nonlinear models it is not a calibrated test (Andrae et al. 2010).
- **Obliquity comparison (post-run analysis; no run-file change).** After the runs, compare S/O, C/O and metallicity
  between aligned and misaligned planets. Of the 18: 8 aligned (WASP-39b, HD 209458b, WASP-166b, HD 189733b, WASP-80b,
  HAT-P-1b, NGTS-2b, TrES-4b), 5 misaligned (WASP-17b, WASP-94Ab, WASP-127b, HAT-P-30b, WASP-15b), 2
  poorly constrained (HAT-P-12b, HAT-P-26b), and none measured for WASP-96b, Kepler-12b and TOI-1130b (the measured 4
  deg in that system is planet c, the giant beside it). Class rule: aligned if
  |lambda| <= 20 deg and |lambda| + 1 sigma <= 30 deg; misaligned if |lambda| - 2 sigma > 20 deg. Precedent:
  BOWIE-ALIGN (Ahrer et al. 2026, Kirk et al. 2026) find no significant C/O or metallicity difference in 7 F-star
  planets, with a hint of higher metallicity when misaligned; Penzlin et al. 2024 predict lower C/O for disc-migrated
  (aligned) planets above 10x solar. Caveat: in our sample the cool hosts are mostly aligned, so alignment and host
  temperature are mixed; compare within the F stars (above 6100 K: WASP-17b, WASP-94Ab, WASP-15b, HAT-P-30b, NGTS-2b,
  TrES-4b) as the cleaner test. No paper compares S/O by alignment. Table:
  `scratch/survey_decisions/obliquity/obliquity.csv`.
- **What the ratios mean.** The retrieved C/O, S/O and metallicity are those of the gas in the photosphere. Oxygen held
  in silicate clouds below it is not counted, which raises gas C/O and S/O over the bulk values; formation
  interpretations say so.
- **Population claims** apply to the selected sample: published spectra, the cuts and the spot rule select on data
  coverage and stellar activity, and reweighting by the prior cannot undo that.
- **Not adopted (maintainer, kept after the outside review).** Error inflation, a mass prior, a prior-against-posterior
  plot per planet (the Kzz contraction number is reported instead), a free-chemistry comparison. The 10 bar bottom is
  kept pending a forward-model test of 10 against 100 bar on cool planets (running); it moves to 100 bar only if
  that test shows the spectrum changes.

## State of the build

- Code (retrieval, committed and pushed, CI green): the C/O prior shape and the cloud fraction as run-file keys, with
  tests; the saved prior density now refuses an unknown prior type instead of treating it as Gaussian. Hydrogen
  reviewed the code: the map and density are correct and the cloud split is right for every cloud model; its one
  numeric finding (an unmasked inverse-normal that can give NaN gradients at saturated inputs) predates this change
  and no gradient is taken in production. An independent error pass then found and fixed two more: the report's C/O
  rejection map labelled its bins in ln(C/O) under the ratio-uniform prior, and a stale test stub broke the test
  tier. The report now also gives lnKzz's posterior contraction.
- Engine (forward model, pushed): a CS2 opacity table built from HITRAN2024 lines (ExoMol has no CS2 list), in the
  ExoMolOP format and grids, checked against HAPI within 0.8% per band (this checks the table build, not the line
  list). Limits: a 296 K line list lacks hot bands, so it likely underestimates CS2 opacity at 800-2000 K; air
  broadening stands in for H2 and He (HITRAN has neither for CS2), which can bias line widths either way. Too little
  opacity would push the fitted CS2 abundance up. Triantafillides et al. 2026 also use HITRAN2024 for CS2 (their
  ref. 67, checked). An SiO cloud table was added (now unused).
- Run files: six planets rebuilt under these rules (WASP-17b, WASP-94Ab, NGTS-2b, HAT-P-30b, WASP-15b, TrES-4b;
  WASP-17b at 186 bins after the outlier rule); all pass the dry run. The other twelve wait for their in-house
  reductions. The builder refuses a missing spectrum by name.
- Reductions: HAT-P-30b's known-answer reduction is complete and passes; the four proof tests are running. The rest run after it passes, one visit
  at a time inside the disk quota.

## Open, for the maintainer

1. The C/O edge: keep 0.70 with its rejected low-Kzz corner, or change the map's positivity test to ignore near-empty
   top layers (photosphere-only bound about C/O 0.87), an engine change in the forward-model repository.
2. TrES-4b's mass: the most-precise rule picks 0.498 M_J (Bonomo et al. 2017); older papers give 0.92, which would
   nearly double the fixed gravity. The rule is applied as written; flagged because the mass is fixed.
3. Two checks the oracle asks for are not yet run on these planets: the RT-grid ladders on the 1e-8 bar, 100-layer
   grid (WASP-17b's MIRI band too), and the absorber leave-one-out screen for the hotter planets (1620-1800 K).
4. Delete the superseded run files and their vulcan3 configs, kept now only by git.

## Planets not added

Thirteen planets beyond the 18 pass the first five cuts or were checked against them. None is added (maintainer).
WASP-107b and WASP-52b are dropped by the spot rule. Ten have no published 3-5 um spectrum, so they fail the sixth
condition: their teams are likely still writing and we would publish their data first. DS Tuc Ab fails the mass cut.

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public JWST data | Why not |
| --- | --- | --- | --- | --- | --- |
| WASP-107b | 0.10 | 740 | 4425 | NIRISS, NIRCam, MIRI (original list) | its paper needs unocculted spots (Krishnamurthy et al. 2025); the survey fits none |
| WASP-52b | 0.46 | 1301 | 5000 | G395H, 2023-10 (programme 3969) | published (Pan et al. 2026), but its fit needs unocculted spots; the survey fits none |
| WASP-69b | 0.26 | 971 | 4792 | G395H 2024-09 (3712); the NIRCam visits of 1185 are eclipses (phase 0.49) | no published 3-5 um transmission spectrum found; team likely writing |
| WASP-6b | 0.47 | 1149 | 5438 | PRISM 2025-10 (5924) | unpublished; public only since 2025 |
| WASP-63b | 0.37 | 1529 | 5550 | G395H 2025-01 (5924) | unpublished |
| WASP-131b | 0.27 | 1464 | 5990 | G395H 2026-07 (9709) | unpublished; public only months ago |
| HAT-P-65b | 0.55 | 1824 | 5872 | PRISM 2024-06, two visits (3969) | unpublished; part of a morning-evening limb programme |
| HAT-P-18b | 0.17 | 847 | 4870 | G395M 2025-04 (5844) | unpublished |
| HAT-P-11b | 0.08 | 805 | 4653 | G395H 2024-07, two visits (4105) | unpublished; active K host (spots, as WASP-107b) |
| HATS-72b | 0.13 | 740 | 4656 | G395M 2023-11 (2594); PRISM 2025-06 (5924) | unpublished |
| TOI-2031 Ab | 0.80 | 1357 | 6490 | G395H 2025-09 (9025) | unpublished; public only since late 2025 |
| TOI-4010c | 0.06 | 905 | 4960 | PRISM 2024-11 and 2025-08 (5894) | unpublished |
| DS Tuc Ab | below 0.045 | - | - | - | fails the mass cut: the archive's 1.30 MJ is an upper limit; host 30-60 Myr old |

Masses, Teq and host Teff are the archive values used by the cut; data dates are the JWST observation dates.

## Sources

- [Dubey et al. 2026](https://arxiv.org/html/2611.26548)
- [Ahrer et al. 2026, BOWIE-ALIGN survey](https://arxiv.org/abs/2612.07155)
- [Kirk et al. 2026, BOWIE-ALIGN colours](https://arxiv.org/abs/2612.07154)
- [Penzlin et al. 2024](https://arxiv.org/abs/2407.03199)
- [Louie et al. 2025, WASP-17b H-](https://arxiv.org/abs/2412.03675)
- [Krishnamurthy et al. 2025, WASP-107b NIRISS](https://arxiv.org/abs/2505.20588)
- [Line & Parmentier 2016](https://arxiv.org/abs/1511.09443)
- [Lange 2023, nautilus](https://arxiv.org/abs/2306.16923)
- [Pan et al. 2026, WASP-52b G395H](https://arxiv.org/abs/2609.21810)
- [Triantafillides et al. 2026, WASP-80b](https://arxiv.org/html/2604.13168v2)
- [Thorngren et al. 2019](https://arxiv.org/abs/1907.07777)
- [Andrae et al. 2010](https://arxiv.org/abs/1012.3754)
- [Meech et al. 2025, TrES-4b](https://arxiv.org/abs/2503.24280)
- [Ahrer et al. 2025, WASP-94Ab](https://arxiv.org/abs/2505.11224)
