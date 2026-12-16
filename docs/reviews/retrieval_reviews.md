# Outside reviews of the retrieval and of the methods pages

Each review is left as written, with the brief it answered after it.

## Referee report: survey priors and methods

Labels: [R] read in the paper this session (arXiv id, table or section). [M] measured this session. [I] inferred.
[E] estimate. Line-level locators for every [R] item are in `ledger.md` beside this file.

### Plain summary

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

### State of the run files [M]

The "ours" column below is the brief. Only 6 of the 17 `runs/survey/*_all.yaml` carry it (HAT-P-30b, NGTS-2b, TrES-4b,
WASP-15b, WASP-17b, WASP-94Ab). The other 11 carry older values: Kzz up to 1e13, Tint 100-550 K, log kappa_IR -3.5 to 0.5,
offsets +-500 ppm, no spot term, no H-. Sampled dimensions from `--dry-run`: WASP-17b 18, WASP-94Ab 16, HAT-P-30b 14,
WASP-39b (old file) 11. Spots add 3 dimensions (one visit group) or 4 (two); H- adds 1.

### 1. Priors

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

### 2. Unocculted spots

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

### 3. n_live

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

### 4. Referee objections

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

## Referee review of the survey priors: evidence ledger

Labels: [R] read in the paper text this session (file and line given). [M] measured this session. [I] inferred.
Local texts: `L/` = `scratch/survey_decisions/literature/pdf/`. Fetched this session: `F/` = `scratch/survey_priors/review/fetched/`
(arXiv PDF, converted with pdftotext). Line numbers are lines of the `.txt` file.

### Papers opened (arXiv id, file)

| Short name | arXiv | File |
|---|---|---|
| Dubey+ 2026, 20-planet survey | 2611.26548 | L/dubey.txt |
| Ahrer+ 2026, BOWIE-ALIGN 7-planet survey | 2612.07155 | F/ahrer26_survey.txt |
| Kirk+ 2025, WASP-15b (BOWIE-ALIGN) | 2410.08116 | F/kirk25_w15.txt |
| Claringbold+ 2026, HAT-P-30b (BOWIE-ALIGN) | 2601.13104 | L/hatp30.txt |
| Ahrer+ 2025, KELT-7b G395H (BOWIE-ALIGN) | 2509.12479 | L/ahrer25.txt |
| Schmidt+ 2026, KELT-7b NIRISS | 2607.06708 | L/ahrer26.txt (file name is wrong) |
| Welbanks+ 2024, WASP-107b | 2405.11018 | F/welbanks24.txt |
| Sing+ 2024, WASP-107b | 2405.11027 | F/sing24.txt |
| Bell+ 2023, WASP-80b | 2309.04042 | F/bell23.txt |
| Beatty+ 2024, GJ 3470b | 2406.04450 | L/beatty.txt |
| Carter & May+ 2024, WASP-39b (JTEC) | 2407.13893 | F/cartermay24.txt |
| Rustamkulov+ 2023, WASP-39b PRISM (JTEC) | 2211.10487 | F/rustamkulov23.txt |
| Tsai+ 2023, WASP-39b SO2 | 2211.10490 | F/tsai23.txt |
| Powell+ 2024, WASP-39b MIRI | 2407.07965 | L/powell.txt |
| Grübel+ 2026, WASP-39b five instruments | 2607.19579 | L/hdo39_l.txt |
| Grant+ 2023, WASP-17b MIRI | 2310.08637 | L/grant.txt |
| Louie+ 2025, WASP-17b SOSS | 2412.03675 | L/louie.txt |
| Alderson+ 2022, WASP-17b HST | 2203.02434 | L/alderson22.txt |
| Fu+ 2024, HD 189733b | 2407.06163 | F/fu24_hd189.txt |
| Xue+ 2024, HD 209458b | 2310.03245 | F/xue24_hd209.txt |
| Mukherjee+ 2025, WASP-94Ab | 2505.10910 | L/mukherjee_l.txt |
| Lothringer+ 2025, WASP-178b | 2503.15472 | L/wasp178_l.txt |
| Line+ 2013 | 1304.5561 | L/line13.txt |
| MacDonald & Madhusudhan 2017 | 1701.01113 | F/macmad17.txt |
| Holmberg+ 2026, Kepler-12b | 2611.41912 | L/kepler12.txt |
| Rathcke+ 2021, WASP-79b | 2104.10688 | L/wasp79.txt |
| Krishnamurthy+ 2025, WASP-107b SOSS | 2505.20588 | L/krishnamurthy.txt |
| WASP-52b G395H (MEP) | 2609.21810 | L/wasp52_g395h.txt |
| Heinke+ 2026, HAT-P-12b | 2604.01219 | L/heinke.txt |
| Radica+ 2026, WASP-96b | 2604.05049 | L/radica26.txt |
| Rackham+ 2019, TLS II (FGK) | 1812.06184 | L/rackham19.txt |
| Lange 2023, nautilus | 2306.16923 | F/lange23.txt |
| POSEIDON source (GitHub main copy) | - | literature/src/poseidon_core.py, poseidon_parameters.py |

Not opened, so not cited: Lothringer's other papers, Meech+ 2025 TrES-4b, Fairman+ 2026, Penzlin+, Iyer & Line 2020,
Pinhas+ 2018 (local, not re-read this session), nautilus online docs (the installed package was read instead).

### Ledger

#### Metallicity
- Dubey: grid -2 <= log10[M/H] <= 2 (L/dubey.txt 1917). [R]
- BOWIE-ALIGN survey Table 2: log(M/H) -1 to 2 (F/ahrer26_survey.txt 245). [R]
- Kirk 2025: "log uniform prior of -2 to 3 on metallicity" (F/kirk25_w15.txt 653-654). [R]
- Claringbold 2026: pRT [M/H] -2 to 3 (L/hatp30.txt 799-800); BeAR "log-uniform prior of 0.1-1000x solar" (1009-1010). [R]
- Welbanks 2024 Ext. Data Table 1: [M/H] (0.5, 2.0) (F/welbanks24.txt 1043). Bell 2023: [M/H] -0.5 to 2.0 (F/bell23.txt 619).
  Beatty 2024: 0 <= [M/H] <= 3.0 (L/beatty.txt 1945). Fu 2024 Ext. Data Table 2: [M/H] -0.5 to 2.25 (F/fu24_hd189.txt). [R]
- Mukherjee Table S: [M/H] U(-1.0, +3.0) (L/mukherjee_l.txt 2243). Schmidt Table: POSEIDON log[M/H] U(0.5, 4.0), pRT U(-1.0, 3.0). [R]

#### C/O (all linear-uniform unless stated)
- BOWIE-ALIGN survey Table 2: 0.1-1.5 (F/ahrer26_survey.txt 244). Kirk 2025: "uniform prior of 0.1 to 1.5" (653).
  Claringbold: uniform 0.1-1.5 (pRT), uniform 0.1-2.0 (BeAR) (L/hatp30.txt 799, 1010-1011). [R]
- Welbanks: (0.05, 0.60), a 1D-RCPE grid limit (F/welbanks24.txt 1046, fine grid "0.05<=C/O<=0.6"). Bell: grid 0.05-0.75
  (F/bell23.txt 620). Beatty: 0.01<=C/O<=0.6 (L/beatty.txt 1946). Fu: uniform 0.1-0.75 (Ext. Data Table 2). Xue: grid 0.1-0.75
  (F/xue24_hd209.txt 411). [R]
- Mukherjee: U(0.01, 2.0) (2244). Schmidt: POSEIDON U(0.2, 2.0), pRT U(0.1, 1.6). [R]
- Dubey: grid C/O = [0.01, 0.1, 0.55, 1, 10, 100]; Supp. Table 5b caption "C/O and metallicity (M/H) are sampled over
  U[0.01, 100]" (L/dubey.txt 1916, 14317). Whether uniform in C/O or in log C/O is not clear from the caption. [R]
- Published values for survey planets, BOWIE-ALIGN survey Table 1 (F/ahrer26_survey.txt 219-233): WASP-94Ab 0.49 +0.08/-0.13,
  WASP-15b 0.53 +0.09/-0.15, HAT-P-30b 0.16-0.45, TrES-4b 0.30-0.42, NGTS-2b 0.38-0.61; KELT-7b 0.43-0.74 (not in our sample). [R]
- Mukherjee WASP-94Ab limb fits: C/O 0.75 +/- 0.46 and 0.27 +/- 0.21 (2244, 2290). [R]
- Line 2013 abstract: retrieved C/O is "biased towards values near solar and near one simply due to the assumption of
  uninformative priors" when the data are weak (L/line13.txt 51-53). [R]
- Our prior: log-uniform over 0.025-0.70 has median sqrt(0.025*0.70) = 0.13. [I, arithmetic]

#### S/O
- No paper opened fits S/O with a prior. Fu 2024: a free H2S scaling in the grid retrieval gives S/H (F/fu24_hd189.txt 1288-1294).
  Kirk 2025: free sulfur species in a hybrid retrieval (F/kirk25_w15.txt 654-660). Tsai 2023: solar S, varied metallicity and C/O. [R]

#### Kzz
- Dubey: log10 Kzz U[6, 10] (L/dubey.txt 1918, 14318). Welbanks: (7, 10), "vertically constant", posterior 8.62 +0.42/-0.22
  (F/welbanks24.txt 1047-1050). Beatty: 7-10, "vertically constant eddy mixing" (L/beatty.txt 1946-1947). [R]
- Sing 2024 (same planet, WASP-107b): Kzz = 10^(11.6 +/- 0.1), grid log Kzz 11 to 13 (F/sing24.txt 43, 642-643). [R]
- Mukherjee: log Kzz U(7, 14) (cloud model) (2248). Louie/Grant pRT cloud Kzz U(5, 13). [R]
- Tsai 2023 uses a pressure-dependent Kzz profile, eq. 2 (F/tsai23.txt 711-723). [R]

#### Guillot T-P
| Source | T | log10 kappa_IR | log10 gamma | Tint |
|---|---|---|---|---|
| Line 2013 (L/line13.txt 807-831) | beta 0-2 on Tirr | 1e-4 to 10 | 1e-4 to 10 | fixed |
| Lothringer 2025 Table 2 (L/wasp178_l.txt 668-671) | Teq 1000-4000 K | -3 to 2 | -2 to 2 | - |
| Grübel 2026 Table (L/hdo39_l.txt 1346-1349) | T_equ 100-2000 K | -6 to 2 | -3 to 3 | 100-2000 K |
| Schmidt 2026 Table, pRT column (L/ahrer26.txt ~3760-3790) | 1000-4000 K | -4 to 2 | -3 to 3 | 500 K fixed |
| Fu 2024 Ext. Data Table 1 (F/fu24_hd189.txt ~2770) | Tirr 400-1400 K | -4 to 0 | -4 to 4 | - |
| Mukherjee Table S (L/mukherjee_l.txt 2229-2242) | Teq U(800, 2100) | U(-2.0, 0.5) | U(-2.0, 0.5) | U(30, 630) |
Mukherjee's two U(-2.0, 0.5) rows have garbled labels in the text: which is kappa and which is gamma is [I].
| POSEIDON defaults (src/poseidon_core.py 2503-2505) | T_equ 400-3000 | -5 to 0 | -4 to 1 | 400-3000 |
All [R].
- Dubey: isothermal beat Guillot in evidence for all planets in the free retrievals (L/dubey.txt 1819-1822); Guillot used for
  the equilibrium runs because chemistry needs a non-isothermal profile (2765-2768). BOWIE-ALIGN survey: isothermal, 500-3000 K
  (F/ahrer26_survey.txt 243-257). [R]
- Tint posteriors: Welbanks WASP-107b 493 +41/-56 K, >345 K at 3 sigma, prior (200, 550); Sing 460 +/- 40 K; Mukherjee 334 +/- 180
  inside U(30, 630); Beatty grid 100-350 K. [R]
- T-P window, `scratch/survey_priors/tp_window.py`, 200k draws per planet, 17 run files [M]:
  - log kappa in (-4, 2): 40-64% of draws valid; of draws with log kappa > 0 only 5-17% valid.
  - log kappa in (-4, 0.5): 52-81% valid. log kappa in (-4, 0): 57-88% valid.
  - Induced Tint median 369-392 K (nominal 450 K) at the (-4, 2) setting.

#### Radius and mass
- BOWIE-ALIGN survey Table 2: R_ref 0.8-1.2 Rp; planet mass 0.95-1.05 Mp, free (F/ahrer26_survey.txt 259-261). [R]
- Kirk 2025: Gaussian prior on log g, mean 2.828, sd 0.041 (F/kirk25_w15.txt 926-927). Claringbold: Gaussian log g, sd 0.03
  (L/hatp30.txt 987-989). [R]
- Dubey: gravity fixed as baseline, freed for 3 planets by evidence (L/dubey.txt 1816-1819). [R]
- Welbanks: xRp (0.5, 1.5). Louie POSEIDON: Rp,ref U(1.5895, 2.1505) RJ. [R]
- Masses in BOWIE-ALIGN Table 1: NGTS-2b 0.74 +/- 0.13 MJ (18%), WASP-15b 0.542 +/- 0.054 (10%), WASP-17b 0.512 +/- 0.037 (7%). [R]

#### Clouds
- MacDonald & Madhusudhan 2017 eq. 6 and Table 1 (F/macmad17.txt 266-280, 367-381): kappa = a sigma0 (lambda/350 nm)^gamma above
  an opaque deck at Pcloud, plus cloud fraction phi. Priors: a log-uniform 1e-4 to 1e8, gamma uniform -20 to 2, Pcloud 1e-6 to 100 bar,
  phi 0 to 1. [R]
- Welbanks: log a (-14, 14), gamma (-20, 2), cloud fraction (0, 1). Bell: log a (-4, 10), gamma (-20, 2), fraction (0, 1). Fu grid:
  beta U(0, 8), f_cld (0, 1). [R]
- Dubey: grey deck for most planets; power law added only for 4 planets with NIRISS (L/dubey.txt 1807-1809, 2602). BOWIE-ALIGN:
  grey deck, patchiness tested. Grübel: log kappa_350nm [-6, 2], f_cloud [0, 1]. [R]
- Powell: "The Mie-scattering cloud models did not detect spectral signatures of any condensates" (L/powell.txt 1409-1410). [R]
- Mie priors: Grant Table 3 POSEIDON log SiO2 U(-30, -1), log r_m [um] U(-3, -1), posterior log r_m -1.91; pRT sigma_lnorm
  U(1.05, 3.0) (L/grant.txt 1540-1680). Louie Table 5 the same plus pRT log SiO2 base U(-11, -1) (L/louie.txt 3380-3500). Dubey:
  SiO2 mass fraction [1e-11, 1] (1855). POSEIDON defaults: log_r_m [-3, 1], log_r_m_std_dev fixed 0.5 (src). [R]

#### H-
- Louie Table 5: pRT log H- U(-14.6, 0.4) mass fraction; POSEIDON log H- U(-12, -0.3) [I: scrambled table]; posterior -10.19 +0.30/-0.23; H- favoured
  5.1 sigma; over a grey deck 3.1 sigma, "solely due to a dip in the spectrum after 1.5 um"; data include STIS and SOSS from 0.6 um
  (L/louie.txt 2543-2575, 3480). [R]
- Dubey: H- only for WASP-121b and WASP-17b, "H- opacity for ultra-hot planets"; prior [1e-14.6, 1e0.4] (1784, 1846-1855). [R]
- Schmidt KELT-7b: "we do not detect H- opacity" (L/ahrer26.txt 2512-2513). [R]

#### Stellar heterogeneity
- Priors: POSEIDON defaults f_het [0, 0.5], T_het [0.6, 1.2] T_phot, T_phot Gaussian (src/poseidon_core.py 2483-2489). Rathcke 2021:
  f_het U(0, 0.5), T_het 60-140% of T_phot, T_phot Gaussian sd 100 K (L/wasp79.txt 1618-1621, 1545). Schmidt: f_het U(0, 0.5),
  T_het U(4738, 8122), T_phot N(6632, 60) (L/ahrer26.txt 3751-3756). Claringbold: hot and cold spots, each fraction U(0, 0.5). [R]
- Rackham 2019 abstract: spot covering fractions "from ~0.1% for F dwarfs to 2-4% for late-K dwarfs"; "inactive FGK dwarfs do not
  produce detectable stellar contamination features" (L/rackham19.txt 30-43). [R]
- No term: Dubey (free parameters listed at 1798-1801; no spot word in the text [M, searched]); BOWIE-ALIGN survey (Table 2; no
  spot word [M, searched]); Carter & May (host "relatively inactive, limiting the potential impact of stellar contamination",
  189-190); Rustamkulov (726-730); Welbanks (17 parameters listed 1118-1126, none stellar, WFC3 + NIRCam + MIRI); Louie and Grant
  (offsets only); Grübel; Xue; Bell; Heinke ("no attempt was made to characterize unocculted stellar heterogeneities", 782-783);
  Mukherjee (TESS variability gives <= 6 ppm, 2108-2113). [R]
- One shared set for all data: Schmidt KELT-7b, UVIS + SOSS + G395H with 3 offsets U(-750, 750) ppm; f_het 0.25 +0.08/-0.07,
  "though we find the fitted values to be unphysical" (1296-1301, 1373, 1542-1543). Beatty GJ 3470b, WFC3 + NIRCam, "Stellar
  heterogeneity also appears to play little role" (1955, 1968-1969). Rathcke WASP-79b (HST + Spitzer + ground). Ahrer 2025
  KELT-7b: stellar terms only in the fit with UVIS and G141, none in the NIRSpec-only fit (1015-1021). [R]
- Tested, not favoured: Claringbold HAT-P-30b "no evidence for stellar contamination" (1052-1057); Alderson 2022 WASP-17b (2297-2304);
  Holmberg Kepler-12b ln B = -1.6 and -3.2 (695, 1128). [R]
- Per visit: Holmberg Kepler-12b tested spot T and fraction free per visit, ln B = 2.2-3.3, below a varying cloud (ln B 5.7-6.5)
  (1336-1356). [R]
- Blue instrument only: Krishnamurthy WASP-107b, spots 5.2 sigma in the SOSS fit, "stellar contamination is not considered in the
  NIRSpec/G395H retrievals" (68, 1033). [R]
- External correction: Fu HD 189733b, dilution correction from ground photometry per visit, then "marginalized to the first order
  by fitting the offset between two visits" (176-182, 341-345). [R]
- Combined fit failed: WASP-52b, "standard atmospheric+stellar retrieval approaches are not suitable for the combined JWST
  NIRISS/SOSS + NIRSpec/G395H dataset" (2203-2212). [R]
- No paper opened splits f_het by the wavelength coverage of the visit. [M, searched the texts above]

#### Offsets and errors
- Offsets: BOWIE-ALIGN NRS1/NRS2 +-200 ppm (survey Table 2; Claringbold +-200 and +-100). Mukherjee U(-250, 250). Louie SOSS and MIRI
  U(-500, 500); Fu U(-500, 500). Schmidt U(-750, 750) and U(-1000, 1000). Grant MIRI U(-1000, 1000). Grübel MIRI [-1000, 1000].
  Welbanks MIRI (-50, 500), posterior 282 +49/-41. Measured: PRISM -177 ppm (Carter & May 824), F322W2 163 +/- 34 ppm (Beatty 430),
  SOSS 434, MIRI 169 (Louie). [R]
- Errors: Dubey "without additional jitter, diagonal error inflation" and states the limit (1859, 2859-2862). Fu fits one error
  inflation term per mode, log-uniform -5 to 3 (432-437, tables). [R]

#### Sampler
- Installed nautilus 1.0.6: `Sampler(n_live=2000, ...)`, `run(f_live=0.01, n_eff=10000, discard_exploration=False)`; the docstring
  says "Default is 3000" for n_live, which disagrees with the signature. [M]
- Lange 2023 Sect. 4: "By default, nautilus uses Nlive = 2000 ... Neff > 10,000" (F/lange23.txt 442-445). Rosenbrock test: "While
  the results of nautilus are biased in the default configuration, the posteriors converge quickly when the number of live points
  is increased", checked at 10,000 live points (984-989). Sect. 5.4: "scientific studies using nautilus should ensure that results
  are robust with respect to changing hyper-parameters, particularly the number of live points" and discard the exploration phase
  for publications (1286-1292). Sect. 5.3: not expected to work well for Ndim >~ 50 (1261-1263). [R]
- Repo notes "Sampler" (vulcan-retrieval/notes.md 288-316, 1583), not re-measured: production n_live 1000, n_update n_live/2,
  f_live 0.03, enlarge_per_dim 1.3, discard_exploration True; 17-D stand-in 0 of 4, 12-D 4 of 4; "1500 live points" lost on the
  real-posterior stand-in (lower dimension). No n_live scan at 17-D is recorded. [R of notes; the runs are unverified]
- Published multimodality on survey planets: Kirk 2025 WASP-15b R=100 "bimodal distribution for a number of parameters" (932-934);
  Claringbold HAT-P-30b "high metallicity, high detector offset mode" (950-951); Louie WASP-17b "slightly bimodal SiO2 abundance"
  (2549). [R]
- Live points in papers (MultiNest or dynesty, not comparable to nautilus): Dubey 1000, Welbanks 500, Beatty 500, Louie 2000,
  Schmidt 1000, BOWIE-ALIGN 600 and 1000. [R]


The report is `report.md` beside this file. Run-file state and sampled dimensions [M]: see its section "State of the run files".

## Outside review: a starspot term for every planet?

The brief is `starspot_term_review_brief.md`. The answer below is as returned, unedited. Nothing in the method was changed on it.

**I recommend D.** Keep the main retrieval free of stellar contamination parameters, but report a stellar-contamination sensitivity analysis for every planet. One universal spot parameter would provide less protection against bias than it might appear.

#### 1. What does the field do? — High confidence

**(a) Population studies.** [Ahrer et al. (2026)](https://arxiv.org/abs/2612.07155), seven hot Jupiters observed with G395H, and [Dubey et al. (2026)](https://arxiv.org/abs/2611.26548), 20 planets with heterogeneous wavelength coverage, fit zero stellar-contamination parameters. Both provide precedent for your baseline.

**(b) Individual planets.** The following are checked examples. Temperatures are in kelvin, U denotes uniform and N denotes Gaussian priors.

| Paper | Stellar prescription |
|---|---|
| [Fournier-Tondreau et al. (2024), HAT-P-18b, SOSS](https://arxiv.org/abs/2310.14950) | PHOENIX. SCARLET fits three parameters, spot fraction U(0,0.5), temperature difference U(−800,−50), photosphere N(4803,80). Preferred POSEIDON model fits eight, including faculae and separate surface gravities. |
| [Krishnamurthy et al. (2025), WASP-107b, SOSS](https://arxiv.org/abs/2505.20588) | Three parameters, spot fraction U(0,0.5), temperature difference U(−1000,−50), photosphere N(4425,70). No faculae. Grid unspecified in the retrieval description. |
| [Gressier et al. (2025), HAT-P-26b, G395H](https://arxiv.org/abs/2509.16082) | Three PHOENIX parameters, fraction U(0,0.5), temperature U(3500,6094), photosphere N(Teff,100). One cool or hot component. Fraction unconstrained. |
| [Pan et al. (2026), WASP-52b, G395H](https://arxiv.org/abs/2609.21810) | Three PHOENIX parameters, fraction U(0,0.5), temperature U(3500,6000), photosphere N(5000,100). Additional faculae tested and unnecessary. |
| [Fu et al. (2024), HD 189733b, NIRCam](https://arxiv.org/abs/2407.06163) | Zero fitted parameters. Fixed 4250 K spots and visit-specific photometric corrections. |

#### 2. Is one parameter defensible? — High confidence

Yes, as a sensitivity model. Fix the photosphere at Teff and use [Rackham et al. (2019), equation 1](https://arxiv.org/abs/1812.06184):

\[
T_{\rm spot}=0.418T_{\rm eff}+1620\,{\rm K}.
\]

Fit the covering fraction with PHOENIX contrasts. I would use a half-normal prior with scale 0.03, truncated at 0.20, and repeat with twice the scale. These are my proposed regularising priors. The smallest credible physical fit has two parameters, coverage and temperature contrast, assuming independently known photospheric properties and negligible faculae.

#### 3. Will the spectrum constrain it? — High confidence

Usually weakly with G395H alone. Your offset-subtracted templates give χ² of 0.001 for WASP-15b and 0.171 for HAT-P-26b at typical coverage. Even before atmospheric degeneracies, those signals are tiny. WASP-52b demonstrates an exception.

Full SOSS or PRISM coverage helps considerably. **Your actual wavelength cut at 1.02 µm removes much of that leverage.** WASP-39b still gives χ² 7.44, but Kepler-12b gives only 0.56.

Marginalising over spots generally broadens haze, offset and abundance posteriors. S/O should be relatively robust where narrow SO₂ features dominate, more vulnerable where H₂S or inferred water abundance drives it. The bias direction is planet-dependent.

#### 4. Can the excluded planets return? — High confidence

One parameter is insufficient. WASP-107b shows strong water–spot degeneracy, HAT-P-18b favours spots plus faculae, and WASP-52b shows epoch-dependent contamination. Reconsider them after dedicated validation.

Keep HD 189733b conditionally. Your predicted −20 ppm shift over 3.7–4.0 µm exceeds three band-mean errors. Use Fu’s visit-specific monitoring constraints on uncorrected spectra. Avoid double correction.

#### 5. Principal risks — High confidence

Offsets absorb grey contamination while leaving chromatic slopes and stellar water bands. Haze can conceal these residuals while biasing composition. PHOENIX model discrepancies can themselves compromise corrections ([Rackham & de Wit 2024](https://arxiv.org/abs/2303.15418)). Share coverage between simultaneous detectors, but allow different visits to differ.

#### 6. Recommended implementation — Moderate-to-high confidence

Use D with the prescription in §2, independently per visit. Numerically marginalise coverage using precomputed stellar templates alongside the offsets to save GPU time.

Inject realistic and elevated coverages, alternative temperatures, faculae and epoch variability into synthetic spectra at the actual errors. Recover them with both models. Require median log S/O bias below 0.3 posterior standard deviations, calibrated interval coverage and stable population trends. These are proposed acceptance criteria.

Complete the residual calculation for HAT-P-1b and WASP-80b, missing from the existing CSV. Apply the same validation rule to all 15. A published non-detection and an absence of testing carry very different evidential weight.

### The brief this review answered

You are an independent expert on exoplanet transmission spectroscopy and atmospheric retrievals. Read-only: change no file. Answer one design question for a JWST population study. Check the literature claims you make; say "from memory" where you did not check.

##### The study
- 15 transiting giant planets (Teq about 700-1650 K, hosts 4400-6500 K), one uniform retrieval per planet: photochemical kinetics (VULCAN) inside a nested sampler, to measure S/O, O/H, C/O and Kzz. The sulfur signal is SO2 at 4.0-4.1 um (and 7-9 um), H2S at 3.8-4.5 um.
- Data per planet: always one 3-5 um mode (NIRSpec G395H/G395M, PRISM, or NIRCam F322W2+F444W). Six planets also have NIRISS SOSS (0.6-2.8 um), three have MIRI LRS (5-10 um).
- The model has: a free constant offset per instrument group (integrated out), a power-law haze slope plus grey/Mie cloud, no noise inflation, 12-17 free parameters. Each run costs about 40 GPU-hours; the cost grows with the number of parameters.
- Current rule on stellar contamination (transit light source effect, unocculted spots/faculae): the model has NO stellar term. A planet is dropped from the sample when its own JWST paper prefers unocculted spots at about 3 sigma or more (WASP-107b, WASP-52b, HAT-P-18b were dropped this way). 8 of the 15 remaining papers never tested for spots. A residual estimate with PHOENIX spectra at the Rackham et al. 2019 mean spot coverage gives a small leftover after the free offsets for all planets but HD 189733b.
- Files to read (absolute paths): /home/imalsky/VULCAN_Project/sulfur_survey_paper/methods.md (sections "The 15 planets", "Cuts", "Starspots", the model and priors table); /home/imalsky/VULCAN_Project/sulfur_survey_paper/extensive_methods.md (section "Starspots" with the per-planet literature and the residual estimate); /home/imalsky/VULCAN_Project/sulfur_survey_paper/records/retrieval_method_checks/spots/starspots/ (tls_residual.py, tls_residual.csv, results.csv, added_planets_literature.md).

##### The question
The maintainer now asks: would it be better to ALLOW for starspots, as one additional free parameter fitted for every planet (the same rule for all 15), instead of fitting none and dropping the spotted planets?

Please answer:
1. What does the field do? (a) JWST population/survey papers; (b) single-planet JWST papers with and without optical coverage. Name papers and the parameterisation each uses (number of free parameters, priors, spot temperature treatment, faculae or not, stellar model grid).
2. Is ONE parameter a defensible parameterisation? If yes, which one, with what fixed (for example spot covering fraction free, spot temperature fixed by a published Teff relation), and with what prior? If one is not enough, what is the smallest defensible set?
3. For a planet with only 2.8-5.2 um data and a free offset per detector, is the term constrained at all, or prior-dominated? What happens to S/O, the haze slope and the offsets: degeneracies, bias, and wider or narrower posteriors? For planets with SOSS or PRISM, is it constrained?
4. Does a fitted term make it defensible to bring back the planets dropped for spots (WASP-107b, WASP-52b, HAT-P-18b), or to keep HD 189733b more safely?
5. Risks: degeneracy with H2O bands and the haze slope, stellar model error (PHOENIX against real spots), spots that differ between visits taken at different epochs (each instrument is a different epoch here), the interplay with the free per-instrument offsets.
6. Your recommendation, one of: (A) keep the current rule (no term, drop spotted planets); (B) one fitted parameter for every planet; (C) a fuller fitted term for every planet; (D) no term in the main fit, plus a with/without sensitivity run reported for each planet; (E) something else. Give the reason, the exact parameterisation and priors if you recommend a term, and the test that would show the choice is safe (for example an injection-recovery).

Form: under 700 words, plain sentences, numbered as above. State your confidence in each answer.

## Outside review of the cold spot-check statistic

The review of vulcan-retrieval commit `b222a6c` (the mean-shift statistic), as returned. What was done with it is in
`extensive_methods.md` "Sampler and warm starts" and in vulcan-retrieval commit `7cca28e`.

1. **Fine — `warm_checks.py:134–193, 207–229`.** The statistic is correct. Posterior weights enter once through sampling, duplicates retain their multiplicity, and both means use exactly the cold-certified draws. The denominator is the full weighted posterior standard deviation. The exponential normalization and ESS formula are correct. Zero certified rows produce null statistics and a failing warning.

2. **Should-fix — `warm_checks.py:192–193, 225`.** A genuine location bias can pass even without an unchanged mean. Using the saved WASP-39b posterior and run seed, I injected a −0.1 standardized `s_o` tilt. The mean moved −0.114σ (passes), but q16 moved −0.170σ (previously fails), lowering the reported S/O bound by **9.4%**. This is a material interval error. Consider a separately calibrated S/O-only endpoint check, or changes in cumulative probability at the original endpoints.

3. **Should-fix — `warm_checks.py:210, 225–229`.** Severe weight concentration can pass. In a synthetic stress test on those same draws, giving one near-central row ΔL = +7.25 left the worst chemistry mean at 0.109σ, while effective sample size fell to 4.2 of 1,484 and S/O q16 moved +0.501σ. This is potentially serious, although the simulated positive discrepancy exceeds the measured maximum of +2.63. A conservative minimum ESS or maximum normalized-weight guard would catch this failure cheaply.

4. **Should-fix — `mean_shift_sim.py:22–23, 32–56`; `constants.py:116–126`.** I reproduced the published simulation output. The weighting, duplicate handling and statistics agree with production. However, **all 12,000 trials failed the separate 15% lost-row guard**. The quoted 1.4% false-alarm and 92.6% detection rates describe the shift statistic alone. An additional simulation with 8% independent losses gave approximately 1.0% and 93.4%, supporting the choice. Also, the +0.2 tilt produces an actual population mean shift of +0.169σ on this skewed posterior. Test negative tilts too.

5. **Should-fix — `tests/test_run_nautilus_main.py:194–236, 288–345`.** The matched-row test genuinely catches inclusion of lost rows, deduplication and use of the certified-subset sigma. Its equal posterior weights cannot catch an unweighted full-posterior sigma, and ΔL = 50 saturates the reweighting. Add unequal posterior weights, moderate likelihood differences, a negative winning shift, and a case where the percentile fails but the chemistry mean passes. The current tests could retain the old warning criterion unnoticed.

6. **Fine — `warm_checks.py:53–64, 306–323`.** I checked an actual legacy record. `_spot_line` handles the missing key correctly, and `raise_if_failed` preserves historical warnings without applying the new threshold retrospectively. A legacy-record regression test would be worthwhile.

7. **Should-fix — `docs/method.md:170–185`; `notes.md:726–735, 744–746`.** The main description and numerical results match. Clarify that C/O and S/O means are judged in **log coordinates** (`nautilus_report.py:227–228` reports exponentiated ratios). The notes’ claim that a full-batch failure establishes real bias contradicts the measured false-alarm rate. Also replace “same weights on both sides” with “same rows on both sides.”

No files changed. I reproduced the simulation and exercised the production statistic in memory, without running the file-writing pytest suite.

## Outside review: the retrieval spec builder and the cold spot-check's guard

The brief is `builder_review_brief.md`. The answer below is as returned, unedited.

### Findings

Ordered by severity across both parts. All execution checks were performed in memory with file writes intercepted. No workspace files were changed.

1. **CONFIRMED — Stale and failed reductions can enter a fit.**  
   `build_survey.py:83–90, 282–302`  
   The builder treats an existing CSV as an accepted spectrum. I reproduced successful builds for HAT-P-26b, HAT-P-12b, WASP-166b, WASP-96b and TOI-1130b using files whose Stage 3 markers lack the current revision required by `reduce.py:42,104–110`. The last two also have failed comparison records, although subsequent investigations explain their original failures. `extensive_methods.md:647–650,682` requires acceptance and fresh reductions.  
   **Fix:** Require evidence of the current reduction revision, a passed mode check and an accepted comparison or documented exception before building.

2. **CONFIRMED — Building a case can overwrite its published comparison spectrum.**  
   `build_survey.py:159,305–310`, `planets.py:23,26–27`  
   The generated G395H filenames collide with both published detector files for WASP-94Ab, WASP-15b, HAT-P-30b and NGTS-2b. I verified all eight existing files against their published Zenodo tables. For HAT-P-30b, `targets.toml:202–204` explicitly points the comparison pipeline at those same files, so subsequently comparing a reduction could amount to comparing it with itself. Other replaced published products remain in place, contrary to `extensive_methods.md:671–672`.  
   **Fix:** Preserve replaced published files in `superseded_published/`, update comparison paths and keep generated science products separate from immutable references.

3. **CONFIRMED — The cold spot-check can pass with NaN in both judged statistics.**  
   `warm_checks.py:168–194,226–235`  
   For two equally weighted posterior rows with varying `lnZ`, saved log likelihoods `[NaN, 0]` and finite cold likelihoods `[0, 0]`, I obtained `status="done"`, `worst_mean_shift_sigma=NaN`, `reweight_ess_frac=NaN` and no warnings. `raise_if_failed()` returned normally. Both threshold comparisons are false for NaN. A non-finite chemistry coordinate can also silently disappear from `judged` when another coordinate remains valid.  
   **Fix:** Reject non-finite matched likelihoods, invalid chemistry dispersions, and non-finite computed shifts or ESS before making the threshold comparisons.

4. **CONFIRMED — Overlap removal can discard bins in genuine coverage gaps.**  
   `build_survey.py:127–150`  
   Each mode is represented by its minimum and maximum edges, including any gaps between them. The real WASP-39b NIRISS order-one file has a gap from 2.533360 to 2.553175 µm. With a competing, noisier PRISM product containing a bin spanning 2.534–2.552 µm, the function removed that bin despite no NIRISS coverage there. Earlier pairwise cuts can create additional gaps with the same problem.  
   **Fix:** Compare and cut against the union of surviving bin intervals, resolving each connected overlap independently.

5. **CONFIRMED — A fully eliminated product can crash the next overlap comparison.**  
   `build_survey.py:127–130,150,302–303`  
   Give F322W2 two bins at 3.0 and 3.1 µm, a more precise NRS1 covering both and an NRS2 product at 4.0–4.1 µm. The first comparison empties F322W2, and the next raises `ValueError: zero-size array to reduction operation minimum which has no identity`. The empty-product cleanup comes too late. This is relevant to the multi-mode WASP-39b case.  
   **Fix:** Exclude empty products before every subsequent comparison and explicitly refuse a case with no surviving bins before creating its output directory.

6. **CONFIRMED — Partial overlaps can survive in both modes.**  
   `build_survey.py:135–150`  
   The overlap interval is computed from bin edges, but membership and removal use bin centres. For example, bins spanning 3.15–3.25 and 3.22–3.32 µm overlap by 0.03 µm, yet neither centre falls in the shared interval and both survive. I also reproduced a residual overlap near 3.72 µm using the available WASP-39b published PRISM spectrum as a stand-in for the missing in-house product.  
   **Fix:** Define an explicit boundary-bin rule and apply interval intersection consistently when comparing and removing overlapping bins.

7. **CONFIRMED — A surviving one-bin product produces an unreadable retrieval input.**  
   `build_survey.py:303–311`, `observations.py:79–82`  
   With three NRS1 bins at 2.7, 2.8 and 2.9 µm and a more precise competing product covering the first two, the builder writes a one-row NRS1 CSV. The retrieval immediately rejects it because its reader requires at least two rows. A one-row source CSV also fails earlier at `build_survey.py:88`.  
   **Fix:** Support single-row CSVs consistently in both readers or reject unsupported products explicitly before writing a case.

8. **CONFIRMED — Case writing is not atomic for failures after the missing-spectrum check.**  
   `build_survey.py:261–278,305–326`  
   Removing HAT-P-26 from the in-memory UV assignment table caused a `KeyError` after both science CSVs and the atmosphere file had already been written to the simulated output. An existing spec could therefore refer to a mixture of old and new inputs. Missing in-house files themselves follow the correct early-return path.  
   **Fix:** Validate and render the entire case before replacing any existing outputs, using staged files and an all-or-nothing publication step.

9. **SUSPECTED — The overlap error metric changes which instrument wins under the written rule.**  
   `build_survey.py:117–144`, `methods.md:147`, `extensive_methods.md:663–664`  
   The code compares median `σ√Δλ`, while the methods say to keep the smaller errors without defining that normalization. On the available WASP-39b NRS2/MIRI overlap, the median published depth errors are 121.52 and 105.70 ppm respectively, but the implemented metric gives 27.18 and 52.85 and removes the MIRI bin. The normalization has a defensible resolution-based interpretation, but the written rule does not establish it.  
   **Fix:** Specify the intended statistic explicitly in the methods and make the implementation and regression test use that definition.

10. **CONFIRMED — Mie opacity can remain enabled after every MIRI bin disappears.**  
    `build_survey.py:241–248,319–325`  
    Giving HAT-P-12b a MIRI spectrum containing only 10.5 and 11.5 µm bins produced a valid generated spec with `combo=[NIRISS,G395M]` and `cloud_model=powerlaw_mie`. The wavelength limits follow surviving products, while the cloud selection follows the original planet metadata. This conflicts with `extensive_methods.md:818–819`.  
    **Fix:** Select the Mie model and its priors only when the final product mapping contains MIRI.

11. **CONFIRMED — The outlier record can claim a removed bin was kept.**  
    `build_survey.py:102–110,298–303`  
    A seven-bin NRS1 product with a 10σ excursion at 2.9 µm and a more precise overlapping PRISM product produced a header saying the excursion was “kept”, although the overlap rule removed it. The diagnostic is calculated before the final bin selection.  
    **Fix:** Compute outlier diagnostics on the final surviving spectrum or record each flagged bin’s actual disposition.

12. **CONFIRMED — The MIRI edge tolerance admits bins outside the stated limits.**  
    `build_survey.py:28,290–291`  
    A bin whose upper edge is 10.0000005 µm passes the filter, despite `extensive_methods.md:372` requiring complete containment. This is a small boundary discrepancy and affects none of the four current published files.  
    **Fix:** Apply strict containment after accounting only for floating-point representation error, or document the permitted numerical tolerance.

13. **CONFIRMED — The ESS test does not establish that the guard works independently.**  
    `tests/test_run_nautilus_main.py:349–360`  
    The current fixture produces ESS share **0.0600** and mean shift **−0.4526σ**, so both guards fire. Removing the ESS warning fails the test, but changing the guard to fire only when another warning already exists passes it. Moving the favoured row from `z[7]` to `z[10]` produced ESS share 0.0600 and mean shift +0.0676σ, isolating the ESS failure.  
    **Fix:** Use the isolated fixture and assert that the ESS warning alone causes `raise_if_failed()` to raise.

14. **CONFIRMED — The negative-tilt test does not catch a one-sided mean-shift guard.**  
    `tests/test_run_nautilus_main.py:194–236,327–346`  
    The positive end-to-end tilt catches removal of mean-shift judgement, but the new negative tilt produces only −0.0871σ. Replacing the absolute-value comparison with a positive-only comparison still passes those checks. Using `TILT=-1.5` with the same six rows produced −0.1623σ and ESS share 0.9695.  
    **Fix:** Add the stronger negative tilt as a separate failure case and assert the mean warning and run failure.

15. **CONFIRMED — The report contradicts its own rejected-row results.**  
    `warm_checks.py:328–331,354–358`, `tests/test_nautilus_report.py:421`  
    The report fixture says 100 step-cap rejections were solved cold and 61 certified, while the preceding caveat states that step-cap rejections are not solved cold per run. The test explicitly requires that inaccurate statement.  
    **Fix:** State that the check re-solves a sample of up to 100 warm step-cap rejections and update the test accordingly.

### Checked and found correct

#### Part 1

- **Sample membership:** Exact agreement with both sample tables and the local visit catalogue. All 15 planets, 21 in-house visits and 10 published visits match. No missing, extra or incorrectly numbered visits, wrong instruments or incorrect published source files.
- **Readers:** All 11 published source files resolve. I checked their headers, units and numerical values. The percentage-depth tables, Chubb leaf-three columns, Radica half-widths and ppm, Bell half-widths, and radius-ratio CSVs are read correctly. The radius-ratio conversion and averaged uncertainty propagation are correct for the actual files.
- **MIRI:** Before overlap removal, the current edge filter retains 20 WASP-39b, 19 HD 209458b, 25 HAT-P-12b and 20 WASP-80b bins. The HD 209458b bin centred at 9.89883 µm is correctly excluded using its inferred upper edge of 10.02255 µm.
- **Offsets:** The bluest surviving group is the reference, with one integrated ±600 ppm offset per other group. The two Kepler-12b visits remain distinct. WASP-39b SOSS order two correctly disappears below the blue cutoff. I found no duplicate or missing offset among surviving groups.
- **Missing spectra:** All ten currently incomplete cases returned without attempting output writes. There is no published fallback for an absent in-house spectrum.
- **Filename stems:** No mismatch for implemented modes. `compare.py:64–71` writes the final `G395H_NRS1`, `G395H_NRS2` and `G395M_NRS1` products. The driver does not yet produce `F322W2`, `F444W`, `PRISM_NRS1`, `PRISM_NRS1_v1` or `PRISM_NRS1_v2`. Those five stems remain prospective.
- **Opacity and settings:** All 15 molecules, including CS2, passed the forward model’s table-layout, coefficient and grid checks. The generated specs have 1,000 live points, 3,000 effective samples, a 100–700 K Tint prior, the 10,000-step chemistry cap and the intended cloud settings when MIRI survives. Several literal template values are obsolete, but the builder overrides them correctly.

#### Part 2

- Reviewed both requested commits with `git show`. The ESS formula uses exactly the matched, cold-certified posterior draws, including replacement multiplicities and excluding rejected, frozen and uncertified rows. The strict `< 0.1` comparison is correct.
- **Zero certified rows cannot pass.** I reproduced the warning and resulting `WarmCheckError`.
- Removing the ESS guard fails the new guard test. Removing mean-shift judgement defeats the earlier positive-tilt run test, which has a +1.236σ shift and ESS share 0.233. The new moderate-tilt and ESS tests alone would miss that removal.
- The report correctly distinguishes judged mean shifts from diagnostic percentile shifts and handles older percentile-only records. The certificate preserves the ESS measurement.

I exercised the reader, builder, retrieval validation and spot-check paths with intercepted writes, including in-memory mutation checks. I did not run the filesystem-writing pytest suite or a full atmospheric retrieval.

### The brief this review answered

You are an independent code reviewer. Read-only: change no file. Two pieces of code have had no independent read. Review both for correctness bugs, and for places where the code does not do what the rules say. Do not review style.

Workspace: the VULCAN_Project root

PART 1. The retrieval spec builder of a JWST transmission-spectrum survey.
Files: sulfur_survey_paper/code/retrieval_spec_builder/planets.py, build_survey.py, spec_template.yaml.
Rules it must follow: sulfur_survey_paper/methods.md (the sample table and the sections on data, the fit input and MIRI) and sulfur_survey_paper/extensive_methods.md (same headings, more detail).
Check, each against the primary files:
 a. Does planets.py list exactly the planets and visits of the methods.md sample table (15 planets; in-house NIRSpec and NIRCam visits; published NIRISS SOSS and MIRI LRS visits)? Report every visit that is in one and not the other, and every wrong program/observation number, instrument or source file.
 b. load() in build_survey.py: for each source kind, are the columns read correctly, and is the conversion from radius ratio to depth and its error right (depth = r^2, error = 2 r e, with the two one-sided errors averaged)? Check each published file format against the file on disk where the path resolves (sulfur_survey_paper/data/published_spectra/, vulcan-retrieval/data/survey/).
 c. The MIRI rule (only bins that lie wholly inside 5.0 to 10.0 um), the overlap rule between groups, the choice of the reference group for offsets, and the handling of a product with no bin left: any case where a bin is wrongly kept or dropped, or where a group gets no offset parameter or two?
 d. A case with a missing in-house spectrum must be refused with nothing written. Is there any path that writes a partial case, or silently falls back to a published spectrum?
 e. The in-house file names that planets.py expects (the stems, for example G395H_NRS1) against what sulfur_survey_paper/code/reduction_pipeline/reduce.py writes today. List every mismatch.
 f. spec_template.yaml: is every molecule in its list backed by an opacity table that the forward model can load (vulcan-forward/src/vulcan_forward, vulcan-retrieval/data)? Is any setting in the template in conflict with methods.md (live points, effective samples, Tint prior floor, step cap, cloud model)?

PART 2. The end-of-run cold spot-check of the retrieval.
Repository: vulcan-retrieval. Commits b222a6c and 7cca28e (git show them). Files: src/retrieval_framework/warm_checks.py, constants.py (SPOT_CHECK_*), tests/test_run_nautilus_main.py, tests/test_nautilus_report.py, docs/method.md "Warm starts".
An earlier review covered the statistic of b222a6c. Review what came after it: the guard on the reweighting's effective sample share (SPOT_CHECK_MIN_ESS_FRAC), the new tests, and the report line. Is the guard computed on the right rows? Can a run pass with zero certified rows, or with NaN in a shift? Do the new tests fail if the guard or the mean-shift judgement is removed?

Answer format: a numbered list of findings, most severe first. For each: file and line, what is wrong, a concrete input that shows it, and the fix in one sentence. Mark each as CONFIRMED (you ran or traced it) or SUSPECTED. End with a short list of what you checked and found correct. If you find nothing in a part, say so.

## Outside review: a referee pass through the methods, and the open decisions

The brief is `methods_pass_review_brief.md`. The answer below is as returned, unedited. Nothing in the method was changed on it.

**I would hold the survey launch.** The largest risks are incorrect fit inputs, chemistry-dependent rejection of posterior support, and insufficient validation of the inferred S/O. The stopped WASP-39b run is valuable diagnostic evidence, but it does not establish readiness.

I inspected both repositories, the reduction products, the saved posterior and the published data archive. I made no file changes.

### Part 1 — Referee review

The **first five** are the objections I would expect a referee to pursue first. Below, M means `methods.md`, E means `extensive_methods.md`, VR means `vulcan-retrieval`, and P means `records/retrieval_method_checks/pre_final_review/`.

1. **Building the fit input — Blocks the survey.** The reduction writes `spectrum/*_R100.csv` containing radius ratios and asymmetric errors. The builder expects `spectra/*.txt` containing depths. Missing files can trigger regeneration using published inputs. All 14 existing survey YAMLs retain interim settings. Implement one tested conversion, require accepted reductions and an immutable input manifest, and prohibit production fallback. `compare.py:64–72`, `build_survey.py:75–86,290–335`.

2. **Sample / The 15 planets — Blocks the survey.** `planets.py:36–76` requests extra G395H visits for WASP-39b, HAT-P-26b and TOI-1130b, omits WASP-39b PRISM and F322W2, includes two HD 189733b eclipses, retains WASP-127b and hardwires four published G395H reductions. Reconcile every observation against `all_jwst_visits.csv`. Moreover, the local Zenodo 25105532 archive contains `Bell_WASP80b_LRS_spot.txt`, 28 bins including 6.5 µm. M:52 is obsolete. Verify release provenance and include that transit under the stated selection rule.

3. **Sampler and warm starts — Blocks the survey.** A history-dependent likelihood threatens nested sampling. Two certified states differ by 39–69 ppm. Reweighting surviving posterior points cannot detect missing modes, and `P/reject_bias.out` assumes locally representative rejected draws. Benchmark against independent cold, higher-cap solves and repeat seeds. Re-solve stratified rejected draws with their sampling-volume weights. Test tighter convergence tolerances and shuffled batches. E:825–849.

4. **Chemistry, radiative transfer, temperature — Blocks the survey.** E:735 claims ≤10 ppm bottom sensitivity above 300 K, contradicted by E:751–753 showing 398–628 ppm at 300 K in the low-opacity, high-mixing corner. At 200 K even the less extreme test reaches 146 ppm. The 100 K floor remains unvalidated there. Demonstrate posterior convergence against deeper columns or restrict the physically validated domain. Report the resulting effective priors.

5. **Checks / Reporting — Blocks the survey.** Changing S/O at fixed atmospheric parameters measures contrast, not recoverability. E:946–976 leaves injections undone and classification thresholds until after fitting. Establish recovery, interval coverage and false detections using noisy injections across hot G395-only, cool methane-rich and broad-coverage cases. Freeze measurement/limit criteria using the surviving physical prior, with prior-extension tests.

6. **Light curves — Blocks the survey.** The implemented driver is behind M:118–131. `templates/S4.ecf:14–17` still specifies 15/20 rather than 7/21. `reduce.py:157–161,332–339` lacks the complete masked-column coverage calculation, ramp selection and crossing treatment. Implement and validate the final recipe before accepting spectra. Include HAT-P-12b's documented SOSS crossing (E:886).

7. **Building the fit input — Blocks the survey.** I reproduced the WASP-39b empty-array crash in `overlap_rule` after the 1.02 µm cut removes SOSS order 2. The builder selects centres despite E:363 requiring whole MIRI bins, and chooses its reference from a restricted subset. Remove empty products before comparisons, use actual bin intervals and select the actual bluest group. `build_survey.py:127–134,329–349`.

8. **Accepting a spectrum — Should fix.** The reductions share photons, so quadrature errors do not calibrate discrepancy significance. A known defective WASP-15b reduction passes; WASP-166b retains an unexplained 38–42 ppm offset. The earlier WASP-96b discrepancy remains unresolved. Freeze comparison products and uncertainties, test slopes and sulfur-band differences explicitly, and resolve discrepancies as required by `oracle.md`. E:260–287,622–687.

9. **Orbit / Light curves / Tilt events — Should fix.** Independently fixed white-light geometry, circular orbits, fixed limb darkening, partial transits and diagonal errors omit coherent uncertainty. Propagate plausible geometry and limb-darkening perturbations, test alternative tilt intervals, and measure time and wavelength covariance. Check dilution for HAT-P-26b. E:222,453–584,611–619.

10. **Atmospheric model / Reporting — Should fix.** The metallicity parameter scales O/H. Independent sulfur enrichment permits S/H up to 30,000 times solar, potentially outside the assumed hydrogen-rich regime. State the elemental parameterization, validate that corner and distinguish input gas elemental ratios from local photospheric and bulk compositions. `config_schema.py:204–222`, E:964–976.

11. **Stellar UV / Limitations — Should fix.** HD 189733b is H₂S-dominated, making it a weak validation of SO₂ photochemistry. Geometry changes SO₂ by approximately four band standard deviations. Fixed mass also has appreciable leverage. Repeat retrieval sensitivities with plausible UV activity, limb structure and mass uncertainties propagated consistently through chemistry and transmission. E:934–945,981–1001.

12. **Sample / Starspots — Should fix.** The unconditional claim of selection before seeing sulfur results conflicts with the evolving pilot programme and subsequent additions. Published spot tests are heterogeneous, and Kepler-12b's epoch-dependent evidence straddles the exclusion threshold. Date the final freeze, identify pilots and specify how epoch evidence counts. M:14–23, E:879–897, VR `notes.md:189–206,1501–1545`.

13. **Sampler and reporting — Should fix.** Equal-weight MultiNest output counts do not establish equivalent nautilus precision. The 1% missed-mode result is experiment-specific. Validate 3,000 effective samples by repeats and require `finished:true` plus recorded successful checks before releasing any report. `warm_checks.py:45–70`, E:813–825.

### Part 2 — Decisions

#### A. Cosmic rays

**Choose (i), with 6σ for NIRSpec and NIRCam, 7σ for MIRI. Retain the pipeline's normal switch.**

Moderate confidence. Published precedents include [2507.18722](https://arxiv.org/abs/2507.18722), [2405.11018](https://arxiv.org/abs/2405.11018) and [2407.07965](https://arxiv.org/abs/2407.07965). Validate SOSS and PRISM separately.  
The two-point rerun has finished through Stage 4, at **15/10**, not 10/10. My least-squares comparison gives −32.8/−76.1 ppm against publication.  
Require all three recuts in `recut_test.sh:19–20` to agree within 0.1σ in white depth and predefined sulfur-band contrasts, with no boundary step, and recover injected transits and jumps. This tolerance is my proposal. Choose (ii) if only it passes. Hold if neither passes.

#### B. CS₂

**Include the existing HITRAN opacity universally and retain WASP-80b.**

High confidence on inclusion, moderate on abundance accuracy. [2604.13168](https://arxiv.org/abs/2604.13168) reports ln B 8.06 for NIRCam alone and 17.89 combined, using HITRAN.  
I found no publicly available comprehensive hot list in [ExoMol](https://www.exomol.com/data/molecules/), [HITEMP](https://hitran.org/hitemp/) or [NASA Ames](https://ahed.nasa.gov/datasets/da8a6d50dff204e167f08acf4292).  
The existing table is temperature-dependent but missing hot transitions. Calling it a strict lower bound is unjustified. Report S/O sensitivity to omission. The 420 ppm example is a 1,000 K test, not a WASP-80b prediction.

#### C. Cold spot-check

**Use the maximum paired standardized mean shift across log O/H, log C/O, log Kzz and log S/O, with a 0.125σ limit.**

Moderate confidence. Keep the 15% certification-loss stop and report quantile shifts and reweighting ESS separately.  
I simulated 10,000 duplicate-aware draws using the saved posterior, empirical certified likelihood differences and approximately 10% random loss. False alarms were 0.86%, with 94% detection of an imposed 0.2σ log-S/O tilt.  
This is project-specific calibration. `P/spot_sim_dups.out:2` gives 21.8% passing the old shift test alone. Neither statistic detects missing posterior support.

#### D. Four settled choices

**Keep all four.**

High confidence on retaining bins and solar normalization, moderate on activity and MIRI. Use visit-specific spot coverage in the sensitivity fit and avoid double correction. Flag activity-sensitive conclusions.  
The 10 µm cutoff is defensible if disclosed as data-informed. The WASP-39b diagnostic improves from χ² 47.1/28 to 25.5/20. `P/miri_cut.out:1–6`, `starspot_term_review.md:1–25`.

#### E. Clouds

**Keep power law everywhere and add Mie for every MIRI planet, with a power-law-only sensitivity fit.**

Moderate confidence. Silicate structure extends below 10 µm and overlaps SO₂. I measure a 265–294 ppm rise from 5–8 to 8–9.8 µm across the four HD 209458b reductions. [2606.00177](https://arxiv.org/abs/2606.00177).  
The WASP-39b numbers are conditional medians within one model. They do not measure the effect of removing Mie. `P/post_edges.out:14–15`.

#### F. Unmodelled species

**Treat HSO as an unresolved opacity systematic. Atomic S and S₂ are probably negligible at R=100.**

Moderate confidence for S and S₂ given sparse atomic transitions and dipole-forbidden S₂ vibrations. Quantitative upper bounds are **not verified**.  
[NIST](https://webbook.nist.gov/cgi/cbook.cgi?ID=C62470717&Mask=800) lists HSO gas bands at 4.30, 9.27 and 9.91 µm. Hot strengths are **not verified**. Report the abundances and repeat inference excluding those regions. Mixing ratio alone cannot establish spectral importance.

#### G. Launch decision

**Require three end-to-end pilots before committing the remaining GPU budget.**

High confidence. Use WASP-39b, WASP-80b and one hot G395-only planet. Complete the final absorber screen including CS₂ and C₂H₄, injection recovery, independent chemistry benchmarks and input audits.  
The stopped WASP-39b run had ESS 3,538 and failed certification checks. It cannot serve as a successful pilot regardless of the revised stopping target.

### The brief this review answered

You are an independent expert reviewer of a JWST exoplanet atmosphere survey: transit data reduction (Eureka!), and photochemical-kinetics retrievals (a JAX port of VULCAN inside a nested sampler). Read-only. Check things yourself in the files; do not take any statement of mine as given.

##### What to read (all under sulfur_survey_paper unless noted)
- `oracle.md` (the goal), `methods.md` (the main rules), `extensive_methods.md` (the detail), `errors_found.md`, `notes.md` (methods tried).
- `records/retrieval_method_checks/pre_final_review/findings.txt` and the `.out` files beside it (a review of a stopped 46 h WASP-39b run).
- `records/reduction_recipe_notes/reviews/jump_rule_review.md` (your earlier answer on the cosmic-ray step).
- `records/retrieval_method_checks/spots/starspot_term_review.md`.
- The retrieval repo: vulcan-retrieval (`notes.md` sections "Design records", "Warm starts", "Sampler", "Runs"; `src/retrieval_framework/`; `runs/survey/*.yaml`; the spec builder at sulfur_survey_paper `code/retrieval_spec_builder/`).

##### Part 1: a pass through the full methods
Read `methods.md` and `extensive_methods.md` end to end as a referee would. List anything that is weird, wrong, internally inconsistent, unusual for the field without a stated reason, or likely to draw a referee's objection. For each: where it is (heading), why it is a problem, how serious (blocks the survey / should fix / minor), and the fix you would make. Also list the three to five things a referee would attack first. Do not list style points.

##### Part 2: straggling decisions before the survey runs
The maintainer wants every open choice closed with the simplest option the field supports, and nothing custom. Give one recommendation each, with your confidence and the precedent:

A. **Cosmic-ray (jump) step.** No custom Stage 1. Only in-pipeline options: (i) the default sigma clipping at a lower threshold (which value, one for all modes or one per instrument as published files do: NIRCam 6, MIRI 7-8, G395 6-10); (ii) two-point difference forced on every file (`minimum_sigclip_groups` above the file length) at threshold 10; (iii) skip the step and rely on later outlier rejection. Tests in hand on WASP-15b G395H (44 groups): sigma clipping at 15 flags 0.0023/0.0023/0.0014 of pixels by file; two-point difference at 15 flags 0.0051/0.0051. A rerun of the whole visit with two-point difference is in progress. What pass criterion should decide between (i) and (ii)?

B. **CS2.** The kinetics network makes CS2, but no fit has CS2 opacity (the only table is 296 K HITRAN, air-broadened). WASP-80b (824 K) is in the sample with NIRCam F322W2 and F444W; its paper (arXiv:2604.13168) reports CS2 at 4.6 and 6.5 um with ln B 17.9. A CS2 mixing ratio of 1e-5 adds about 420 ppm at 4.5-4.7 um in our forward model. Options: add the room-temperature table to every fit; leave CS2 out of every fit and state it; leave CS2 out and drop WASP-80b (it was left out once before for this reason). Is a hot CS2 line list available (ExoMol, HITEMP, other) that we missed?

C. **The cold spot-check** (end of each run: about 1484 posterior rows re-solved from a cold start; the run is a hard error if any of 13 parameters x 3 quantiles moves by more than 0.1 sigma, or if more than 15 % of the weight fails to certify). The review's simulation (`spot_sim_dups.out`) says that with no real bias a WASP-39b-like posterior passes only 22 % of the time, driven by rare rows that fit better cold. What statistic and limit would you use so that the check stops real warm-start bias and not its own sampling noise? Keep it simple.

D. **Outlier bins** are now listed and never dropped; **reference abundances** are solar (Lodders 2020); **no spot term** in the main fit with a sensitivity test per planet; **MIRI bins only from 5 to 10 um**. Say if any of these four is a mistake.

E. **Mie cloud on MIRI planets only**, power-law haze elsewhere; the review finds the Mie parameters unconstrained on WASP-39b and S/O 1.55 against 2.03 between Mie bins. With MIRI cut at 10 um, should every planet use the same cloud (power law), for "one method for every planet"?

F. **Unmodelled species.** On the WASP-39b best-fit column the kinetics gives S 1.2e-4, S2 6.6e-5 and HSO 5.9e-6 mean mixing ratio at 1e-5 to 1e-2 bar, none with opacity in the fit (SO2 is 4.9e-6). Does any of these matter at 1-10 um at R 100, and what should be stated?

G. Anything else that must be decided or tested before 15 planets x about 46 GPU-hours are spent.

##### Form of the answer
Plain technical English. Part 1 as a numbered list, most serious first. Part 2 as A-G, each: recommendation in one line, then at most five lines of reasons, confidence, sources (arXiv ids, URLs, file:line). Under about 1500 words in total. Say "not verified" where you could not check.
