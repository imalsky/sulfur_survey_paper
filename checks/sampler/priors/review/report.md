# Referee report: survey priors and methods

Labels: [R] read in the paper this session (arXiv id, table or section). [M] measured this session. [I] inferred.
[E] estimate. Line-level locators for every [R] item are in `ledger.md` beside this file.

## Plain summary

- Most priors match published practice. Five choices are unusual: the C/O prior (log-uniform, capped at 0.70), the spot
  model, H- by wavelength rule alone, the fixed mass on planets with poor masses, and a kappa_IR range whose top is mostly
  rejected.
- Spots: the two closest population papers fit no spot term. Papers that fit one use one shared set for all data. None of
  the 33 sources opened splits the covering fraction by wavelength coverage. The hybrid is over-built. Today it sits on six
  F-star hosts, four of them with G395H data only.
- n_live 1000 is not shown to be enough at 16-18 dimensions. The cheapest fix is to drop the spot and H- terms: that
  returns those runs to 11-13 dimensions, where the local test passed.
- What I did: read 33 sources (15 papers fetched from arXiv with a timeout, 12 of them cited; the rest local), ran the
  T-P window script three times, inspected the installed nautilus, and ran `--dry-run` on four run files. No file outside `scratch/survey_priors/review/` was edited.

## State of the run files [M]

The "ours" column below is the brief. Only 6 of the 17 `runs/survey/*_all.yaml` carry it (HAT-P-30b, NGTS-2b, TrES-4b,
WASP-15b, WASP-17b, WASP-94Ab). The other 11 carry older values: Kzz up to 1e13, Tint 100-550 K, log kappa_IR -3.5 to 0.5,
offsets +-500 ppm, no spot term, no H-. Sampled dimensions from `--dry-run`: WASP-17b 18, WASP-94Ab 16, HAT-P-30b 14,
WASP-39b (old file) 11. Spots add 3 dimensions (one visit group) or 4 (two); H- adds 1.

## 1. Priors

| Prior | Ours | Published (all [R]) | Verdict |
|---|---|---|---|
| Metallicity | 0.1-1000x solar, log-uniform | Dubey 2611.26548 Methods 4.2.2: -2 to 2 dex. BOWIE-ALIGN survey 2612.07155 Table 2: -1 to 2. Kirk 2410.08116 (retrieval setup): -2 to 3. Claringbold 2601.13104 Sect. 4.3: 0.1-1000x log-uniform. Beatty 2406.04450: 0 to 3. Mukherjee 2505.10910 Table S: -1 to 3 | Fine |
| C/O range | 0.025-0.70 | Equilibrium retrievals: 0.1-1.5 (BOWIE-ALIGN survey Table 2; Kirk), 0.1-2.0 (Claringbold BeAR), 0.01-2.0 (Mukherjee), 0.2-2.0 and 0.1-1.6 (Schmidt 2607.06708 prior table). Photochemical grids: 0.05-0.60 (Welbanks 2405.11018 Ext. Data Table 1), 0.05-0.75 (Bell 2309.04042 Methods), 0.01-0.6 (Beatty), 0.1-0.75 (Fu 2407.06163 Ext. Data Table 2). Dubey: grid 0.01 to 100 | Narrow at the top. 0.70 has precedent only in photochemical grids. Raise to 0.9 or more when the chemistry map allows; until then report any pile-up at the edge |
| C/O shape | log-uniform (prior median 0.13 [I]) | Every C/O prior above that states a shape is uniform in C/O (Kirk, Claringbold, Fu, Mukherjee, Schmidt, BOWIE-ALIGN Table 2 "uniform prior ranges") | Change to uniform in C/O. Ours puts half the prior below 0.13 |
| S/O | x0.01-x100, log-uniform | No source opened fits S/O. Nearest: Fu fits a free H2S scaling (Methods); Kirk frees the sulfur species | Fine. No precedent to depart from |
| Kzz | 1e7-1e12, constant, log-uniform | Dubey Supp. Table 5b: 6-10. Welbanks Ext. Data Table 1: 7-10, constant, posterior 8.62. Beatty: 7-10, constant. Sing 2405.11027 (WASP-107b): 10^(11.6 +- 0.1), grid 11-13. Tsai 2211.10490 eq. 2 uses a pressure-dependent profile | Fine. The top is 0.4 dex above Sing's WASP-107b value: report edge pile-up. The 11 old files still say 1e13 |
| Tirr | 0.4-1.4 x sqrt(2) Teq | Fu Ext. Data Table 1: Tirr 400-1400 K (Teq 1192). Mukherjee: Teq 800-2100. Lothringer 2503.15472 Table 2: 1000-4000. Grübel 2607.19579 prior table: 100-2000. Line 1304.5561 Sect. 3.2: factor 0-2 | Fine |
| log kappa_IR | -4 to 2 | -3 to 2 (Lothringer), -6 to 2 (Grübel), -4 to 2 (Schmidt pRT), -4 to 0 (Fu), -5 to 0 (POSEIDON default, source), 1e-4 to 10 (Line). Mukherjee: two opacity-like log terms U(-2, 0.5), row labels garbled in the text [I] | In range on paper. In effect the top is not there: see below. Change the top to 0 (Fu, POSEIDON) or 0.5 |
| log gamma | -3 to log10 2 | -2 to 2 (Lothringer), -3 to 3 (Grübel, Schmidt), -4 to 4 (Fu), -4 to 1 (POSEIDON), 1e-4 to 10 (Line) | Fine, with a stated reason. It is the lowest top of any source opened |
| Tint | 100-800 K | Fixed (Line; Schmidt 500 K). 30-630 (Mukherjee). 100-2000 (Grübel). 200-550 (Welbanks; posterior 493, above 345 K at 3 sigma). Sing: 460 +- 40 K. Beatty grid 100-350 | Fine |
| T-P form | Guillot, 4 free | Dubey Methods 4.2.1: isothermal beat Guillot in evidence for all 20 planets; Guillot kept for chemistry runs. BOWIE-ALIGN survey: isothermal | Fine. A chemistry model needs a gradient; Dubey says the same |
| R0 | +-20% | BOWIE-ALIGN survey Table 2: 0.8-1.2 Rp. Welbanks: 0.5-1.5. Louie 2412.03675 Table 5: about +-15% | Fine |
| Mass | fixed | Dubey: gravity fixed, freed for 3 planets. BOWIE-ALIGN survey Table 2: mass free, 0.95-1.05. Kirk and Claringbold: Gaussian prior on log g (sd 0.04 and 0.03 dex) | Defensible (Dubey). Previously declined by the maintainer; see section 4 |
| Power-law cloud | log kappa -7 to 1 at 3.5 um, slope 0-6, no deck, no patchiness | MacDonald & Madhusudhan 1701.01113 eq. 6, Table 1: power law above an opaque deck, cloud fraction 0-1, slope -20 to 2, reference 350 nm. Welbanks, Bell, Fu: grey + power law + cloud fraction. Dubey: grey deck; power law only on 4 planets. BOWIE-ALIGN: deck, patchiness tested. Grübel: log kappa at 350 nm -6 to 2 | Ranges fine. It is not the MacDonald & Madhusudhan form: that has a deck and a cloud fraction. Say "power-law opacity" and cite the slope only |
| Mie cloud | log X -11 to 0; log r -3 to 1 um; ln sigma 0.5 | POSEIDON defaults (source): log r_m -3 to 1, width fixed 0.5. Grant 2310.08637 Table 3 and Louie Table 5: log r_m -3 to -1; pRT width free 1.05-3. Dubey: mass fraction 1e-11 to 1. Grant posterior log r_m = -1.91 | Fine |
| H- | log X -14.6 to 0, where data reach below 1.64 um | Louie Table 5: pRT -14.6 to 0.4 (mass fraction); posterior -10.19. Dubey Methods: same range, H- only on WASP-121b and WASP-17b, "for ultra-hot planets". Schmidt: not detected on KELT-7b | Range fine. The rule is wider than the precedent: see section 4 |
| Spot priors | f_het 0-0.5; T_het 0.6-1.2 Teff; T_phot Gaussian | POSEIDON defaults (source): identical. Rathcke 2104.10688 Sect. 5.1.2: f_het 0-0.5, T_het 60-140%, T_phot Gaussian. Schmidt: f_het 0-0.5. Claringbold: 0-0.5 per spot type | Standard ranges. Whether to fit the term at all: section 2 |
| Offsets | +-600 ppm per detector group | +-200 and +-100 NRS1/NRS2 (BOWIE-ALIGN, Claringbold). +-250 (Mukherjee). +-500 (Louie, Fu). +-750 and +-1000 (Schmidt). +-1000 MIRI (Grant, Grübel). Measured offsets: -177 ppm PRISM (Carter & May 2407.13893), 163 ppm F322W2 (Beatty), 434 ppm SOSS (Louie), 282 ppm MIRI (Welbanks) | Fine |
| Errors | as published | Dubey Methods 4.2.1 and Supp. 1.3: same, and names it a limitation. Fu Ext. Data Tables 1-2: one inflation term per mode | Defensible (Dubey). Previously declined; see section 4 |

T-P window [M], `tp_window.py`, 200,000 draws per planet, 17 run files, Tint 100-800 K:

| log kappa_IR prior | Draws inside the window | Of draws with log kappa > 0 |
|---|---|---|
| -4 to 2 | 40-64% | 5-17% inside |
| -4 to 0.5 | 52-81% | 11-32% inside |
| -4 to 0 | 57-88% | - |

So the stated top of 2 is almost empty, and the real prior is narrower than the one written. With the top at 0, 12-43% of
draws are still rejected. I did not isolate that cause, so "nearly all rejections are high kappa_IR" is not confirmed.

## 2. Unocculted spots

What published JWST giant-planet retrievals do (all [R]):

- No spot term, offsets only, several instruments:
  - Dubey 2611.26548, 20 planets, all JWST modes: the free parameters are listed in Methods 4.2.1; none is stellar. A
    full-text search finds no spot wording [M].
  - Carter & May 2407.13893, WASP-39b, NIRISS + PRISM + NIRCam + G395H: host "relatively inactive, limiting the potential
    impact of stellar contamination".
  - Welbanks 2405.11018, WASP-107b, WFC3 + NIRCam + MIRI: 17 parameters, none stellar.
  - Louie 2412.03675, WASP-17b, STIS + WFC3 + SOSS + Spitzer + MIRI: offsets only. Alderson 2203.02434 tested spots on the
    HST data and found no impact.
  - Grübel 2607.19579, WASP-39b, five instruments: none.
  - Mukherjee 2505.10910, WASP-94Ab: rejected from TESS variability, effect at most 6 ppm.
  - Heinke 2604.01219, HAT-P-12b: "no attempt was made to characterize unocculted stellar heterogeneities".
- No spot term, one instrument: BOWIE-ALIGN survey 2612.07155, 7 hot Jupiters on F hosts, G395H (Table 2; no spot wording
  in the full text [M]). Claringbold tested it on HAT-P-30b: "no evidence for stellar contamination".
- One shared (f_het, T_het, T_phot) for all data:
  - Schmidt 2607.06708, KELT-7b, UVIS + SOSS + G395H, three offsets. Result: f_het 0.25 on an F star, which they call
    unphysical.
  - Holmberg 2611.41912, Kepler-12b, two PRISM visits: shared set tested and disfavoured (ln B = -1.6, Sect. 3.2).
  - Rathcke 2104.10688, WASP-79b: shared set, but HST and ground data, not JWST.
- Per visit: only Holmberg, as a test (Sect. 3.5; spot T and fraction free per visit, ln B 2.2-3.3, below a varying cloud).
- Blue instrument only: Krishnamurthy 2505.20588, WASP-107b: spots at 5.2 sigma in the SOSS fit; "not considered in the
  NIRSpec/G395H retrievals".
- Correction from outside data: Fu 2407.06163, HD 189733b: a dilution correction per visit from ground photometry, the
  rest "marginalized to the first order by fitting the offset between two visits".
- A warning: the WASP-52b G395H paper 2609.21810 reports that a combined SOSS + G395H fit with one spot model failed.

Size of the effect: Rackham 2019 (1812.06184, abstract): covering fractions "from ~0.1% for F dwarfs to 2-4% for late-K
dwarfs", and inactive FGK dwarfs "do not produce detectable stellar contamination features". Our prior allows 50%.

Recommendation:

1. No spot term by default. This is what Dubey and the BOWIE-ALIGN survey do, and it is the simplest published method.
   The per-group offsets take the grey part of any contamination (Fu's argument).
2. One shared (f_het, T_het, T_phot) for all data, as a second fit beside the default, only for a host with a published
   JWST detection of unocculted spots and with our data below 2 um. Among the sources opened that is WASP-107b alone
   (Krishnamurthy). Report both fits.
3. Drop the hybrid. No source opened uses it. A pooled f_het for red-only visits is degenerate with the offsets [I]. In the
   current files it puts 3 dimensions on four F-star planets with G395H data only (HAT-P-30b, NGTS-2b, TrES-4b, WASP-15b),
   where the BOWIE-ALIGN survey fits none, and 4 dimensions on WASP-17b and WASP-94Ab, where the planets' own papers fit none or ruled it out
   (Louie, Alderson; Mukherjee).

## 3. n_live

Facts:
- Installed nautilus 1.0.6 [M]: default `n_live=2000` in the signature (its docstring says 3000), `n_eff=10000`,
  `discard_exploration=False`.
- Lange 2023 (2306.16923) [R]: code-settings paragraph before Sect. 4.2, defaults N_live 2000 and N_eff 10,000. Sect. 4, Rosenbrock test: biased at the
  default, converged when the live points were raised, checked at 10,000. Sect. 5.4: studies "should ensure that results
  are robust with respect to changing hyper-parameters, particularly the number of live points", and should discard the
  exploration phase. Sect. 5.3: poor above about 50 dimensions.
- Repo notes "Sampler" and "Do not retry" (read; their runs not re-measured): production also sets enlarge_per_dim 1.3,
  f_live 0.03, n_update n_live/2 and discards exploration, so 1000 against the default 2000 is not like for like. On the
  real-posterior stand-in 1000 was the most accurate row and 1500 lost. On the 17-D stand-in 1000 found the second mode in
  0 of 4 seeds; at 12-D in 4 of 4. The notes record no n_live scan at 17-D. The maintainer decided 1000.
- Published posteriors of survey planets are multimodal in places [R]: WASP-15b (Kirk, BeAR retrievals), HAT-P-30b (Claringbold,
  Sect. 4.2.3), WASP-17b (Louie, Sect. 5.1).
- Live-point counts in the retrieval papers (500-2000) are MultiNest or dynesty and do not transfer.

Answer: 1000 is supported at 11-13 dimensions and not at 16-18. The local evidence there is a failure.

Recommendation, in order:
1. Cut the dimensions first. Without the spot and H- terms WASP-17b is 13-D, WASP-94Ab 11-D and HAT-P-30b 11-D [M, from
   the dry runs]. Then keep 1000, as decided.
2. If a run stays at 16 dimensions or more, use 2000 (nautilus's default and the value its paper tested), other settings
   unchanged, on condition that test (a) below passes at 2000. If it passes only at 3000, use 3000. If neither passes,
   n_live is not the lever.
3. Cost [E, from the notes' call counts, unverified]: exploration took 36-103 thousand of 150-250 thousand calls. If it
   scales with n_live, 2000 adds about 3-14 h per planet at the warm rate.

Evidence that would settle it:
- (a) The 17-D stand-in at n_live 1000, 2000 and 3000, 4 seeds each, other settings as production: count the seeds that
  find the second mode. CPU only.
- (b) One real planet at the highest dimension kept, three seeds at the production setting (the repo already requires three
  for a quoted logZ) and one at double n_live: the logZ and the S/O and Kzz intervals must agree within the seed spread.

## 4. Referee objections

1. C/O prior shape. Log-uniform in C/O is not used by any source opened. With weak data the posterior follows the prior
   (Line 2013 abstract; Dubey's main point), so a population C/O trend would lean low. Use uniform in C/O.
2. C/O cap of 0.70. Published 1-sigma ranges for sample planets reach 0.61-0.62 (NGTS-2b, WASP-15b; BOWIE-ALIGN survey
   Table 1), and Mukherjee quotes 0.75 +- 0.46 for one limb of WASP-94Ab. The cap cuts those upper tails.
3. Spots on F stars with G395H only. No leverage, no precedent, three more dimensions (section 2).
4. H- by wavelength rule alone. The precedent is hot planets only (Dubey; Louie's WASP-17b). Louie's H- evidence used
   data from 0.6 um and beat a grey cloud by 3.1 sigma on one dip past 1.5 um. We cut at 1.02 um, so H- has 1.02-1.64 um
   only and will trade against the cloud. Today H- is on WASP-17b and WASP-94Ab; the rule would add it to cooler NIRISS
   planets. Suggest a temperature condition as well, set by the maintainer.
5. kappa_IR top of 2: change to 0 or 0.5, and print the prior as truncated by the window (section 1).
6. Cloud: no cloud fraction. Welbanks, Bell, Fu, MacDonald & Madhusudhan and the BOWIE-ALIGN test all carry one. A
   sensitivity fit on two or three planets would answer a referee.
7. Fixed mass (previously declined). The run files' own mass errors [M]: NGTS-2b 17%, HAT-P-26b 12%, WASP-39b 11%;
   four files say "no error read" (WASP-127b, HAT-P-12b, Kepler-12b, TOI-1130b). BOWIE-ALIGN puts a prior on mass or log g. A fixed mass understates the metallicity and temperature errors
   on those planets [I]. For the maintainer to decide.
8. No error inflation (previously declined). Dubey does the same and calls it a limitation; Fu fits it. At least report
   the reduced chi-square per planet.
9. Prior-against-posterior plot (previously declined). For S/O it shows which planets constrain it at all. Dubey flags
   prior-driven cases for C/O.
10. The 1.02 um cut removes the range where spots and H- are constrained. That supports items 3 and 4. A referee will ask
    for the reason for the cut.
11. Run files are in two generations (see "State of the run files"). The population result needs one set of priors.

Not opened, so not cited: Pinhas 2018 and Rackham 2018 (local, not re-read), Iyer & Line 2020, Meech 2025, the nautilus
web docs.
