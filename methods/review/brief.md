# Decisions for a homogeneous JWST transmission survey of giant planets

You are a referee-level advisor on exoplanet atmosphere retrievals. Give a clear pick for each question below, with the
reasoning and the strongest published precedent you know (author, year; say if unsure). Be concise (about 60-120 words
per question). Where you think the question is framed wrongly, say so.

## The survey
18 transiting giant planets (Teq ~730-1800 K; masses 0.06-1.4 MJ): WASP-39b, WASP-107b, HAT-P-12b, WASP-17b,
HD 209458b, WASP-96b, WASP-166b, WASP-94Ab, TOI-1130b, Kepler-12b, HD 189733b, HAT-P-26b, WASP-127b, NGTS-2b, HAT-P-30b,
WASP-15b, TrES-4b, HAT-P-1b. Goal: each planet's elemental S/O and eddy diffusion Kzz, then a population trend.
Forward model per draw: 1D photochemical kinetics (VULCAN, a 2025 S-N-C-H-O network of 93 species with an H2CS/CS2
pathway), Guillot (2010) T-P profile (Tirr, kappa_IR, gamma, Tint), correlated-k radiative transfer (ExoMolOP tables;
no CS2 table exists), nested sampling. Guiding principle: (1) one rule for all planets, never a per-planet special case;
(2) extra freedom only where the data can constrain it, always nested so it collapses to the base model; (3) copy
published precedent where it exists, otherwise an objective stated rule.
Data: NIRSpec (G395H/G395M/PRISM) and NIRCam reduced in-house with one Eureka! recipe at R=100 (following the
BOWIE-ALIGN survey); NIRISS SOSS and MIRI LRS keep their published spectra. Five planets have MIRI LRS (WASP-39b,
WASP-107b, HAT-P-12b, WASP-17b, HD 209458b). Model already decided: power-law cloud everywhere plus a Mie silicate cloud
on the five MIRI planets (added, nested via a log-uniform amount down to ~0); an unocculted-starspot term on every planet
(Rackham et al. 2018 factor, f_het, T_het, T_phot); one depth offset per detector/segment, uniform +-600 ppm,
integrated out; published per-bin errors; fixed mass; blue edge 1.02 um.

## Questions
Q1. Mie material for the five MIRI planets. What the MIRI papers report: WASP-17b SiO2 (Grant+2023: MgSiO3 and Mg2SiO4
"could not match"); HD 209458b Mg2SiO4 or Mg2SiO4+MgSiO3, Mg2SiO4 vs MgSiO3 not significant (2026 MIRI paper); WASP-107b
any silicate (SiO, SiO2, MgSiO3 all preferred over no silicate; Dyrek+2024); WASP-39b no condensate feature detected
(Powell+2024); HAT-P-12b no silicate feature (Heinke+2026). No homogeneous multi-planet MIRI analysis with one material
was found; Calamari+2024 propose a host Mg/Si rule (Mg/Si <~0.9: MgSiO3+SiO2; >~0.9: MgSiO3+Mg2SiO4). Options: (a) one
material for all five (which?); (b) each paper's reported material, and a fixed default for the two with no detection;
(c) the host Mg/Si rule; (d) something else. Only one condensate per fit is supported.

Q2. Unocculted spots across visits. Several planets combine instruments observed months to years apart. Options: (a)
one (f_het, T_het, T_phot) per planet shared across all visits, with the per-detector offsets absorbing grey
differences; (b) one set per visit/instrument. Precedents found: shared (Kepler-12b two PRISM visits; KELT-7b
NIRISS+NIRSpec+UVIS, Schmidt+2026), per-visit (TRAPPIST-1c), and WASP-52b where a combined NIRISS+G395H fit gave
unphysical water because contamination varies by epoch. Priors under consideration: f_het U(0, 0.5); T_het U(0.6, 1.2)
Teff; T_phot Gaussian about Teff with the catalogue error (POSEIDON defaults; Pinhas+2018 use T_het U(0.5, 1.2)).

Q3. H- opacity. Only WASP-17b's own paper detects H- (Louie+2025, NIRISS, free H- abundance, bound-free only, H-
affects <~1.6 um). Using composite catalogue parameters, the hottest planets with data below 1.6 um have Teq ~1500-1550 K
(WASP-17b, WASP-94Ab, Kepler-12b); G395H-only planets reach Teq ~1780 K. Equilibrium H- is thought to need T >~ 2500 K
(Lewis+2020). Options: (a) add H- for all planets with electrons from an analytic Saha calculation for Na and K (no
published retrieval doing this was found; Na2S condenses below ~820-930 K and KCl below ~660-750 K at 1e-3-1e-1 bar);
(b) a free log H- abundance for all planets, nested by a prior reaching negligible values (as Louie); (c) no H-, and
cut data below 1.6 um only where the planet's own paper reports H- (WASP-17b); (d) no H-, and cut below 1.6 um for every
planet above a stated Teq threshold.

Q4. Guillot priors (one rule for all). Current: Tirr U(0.4, 1.4) x sqrt(2) Teq; log10 kappa_IR U(-3.5, 0.5) cm^2/g;
log10 gamma U(-3, 0.3); Tint U(100, 550) K. A draw whose profile leaves the opacity tables' window is rejected.
Published ranges: Line+2013 kappa_IR 1e-4-10, gamma 1e-4-10; POSEIDON defaults log kappa_IR [-5,0], log gamma [-4,1];
Lothringer+2025 log kappa_IR [-3,2], log gamma [-2,2]; Mukherjee+2026 log kappa_IR [-2,0.5], log gamma [-2,0.5]. Keep,
widen to a published set, or another rule?

Q5. Offset reference group. With offsets integrated out under uniform priors, which group should be the reference (zero
offset) for every planet: (a) the bluest group (often a published NIRISS spectrum); (b) the bluest detector of the
in-house NIRSpec/NIRCam reduction (every planet has one), so the absolute depth level comes from the homogeneous
reduction; (c) another rule?

Q6. Limb darkening and systematics in the in-house light-curve fits (one rule for all NIRSpec/NIRCam data). BOWIE-ALIGN's
Eureka! runs differ per target (quadratic law, ExoTiC-LD Stagger 3D; u1/u2 fixed, free or mixed). Carter & May+2024
fix both. Options: (a) both fixed from 3D models; (b) u1 free, u2 fixed; (c) both free with Kipping (2013) priors; and
systematics linear in time (as BOWIE-ALIGN's Eureka!) vs adding an exponential ramp. Which rule?

Q7. Several visits in one mode (WASP-39b G395H x2, HD 189733b NIRCam two visits per filter, HAT-P-26b G395H x2,
TOI-1130b G395H x2, Kepler-12b PRISM x2). One rule: (a) reduce each visit alike and average the spectra
(inverse-variance) after removing each visit's mean depth difference; (b) fit the visits jointly in the light-curve
stage with shared depths per bin; (c) keep each visit as its own data group with its own offset; (d) use only the visit
the published paper used.

Q8. C/O prior. The abundance map holds O fixed and scales carbon carriers, so C/O cannot exceed ~1 (a positivity bound
of the oxygen-only carriers, slightly tighter on hot columns); the current prior is C/O 0.025-0.70. Options: keep 0.70
and report posteriors piling at the edge; raise to just below the measured bound of the hottest planet (one value for
all, ~0.9?); or something else? A new abundance map is out of scope.

Q9. Sample cut. GJ 3470b (11-14 Earth masses, Teq ~600-680 K, M1.5 dwarf host, NIRCam only, SO2 detected) is a
candidate. State an explicit, objective cut (mass and Teq ranges, data requirement) that decides it and is consistent
with keeping HAT-P-26b (18.6 ME), TOI-1130b (19.8 ME), WASP-107b (Teq ~735 K), and TrES-4b (Teq ~1780-1830 K), and
excluding ultra-hot planets (>~2000 K). WASP-80b (0.54 MJ, 825 K) is out because its paper needs CS2 opacity, which
has no high-temperature line list, and its 2.4-10 um spectrum is not public.

Q10. Anything in the setup above that you consider a likely referee objection or a simplification we are missing?
