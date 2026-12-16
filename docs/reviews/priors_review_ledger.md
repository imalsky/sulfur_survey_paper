# Referee review of the survey priors: evidence ledger

Labels: [R] read in the paper text this session (file and line given). [M] measured this session. [I] inferred.
Local texts: `L/` = `scratch/survey_decisions/literature/pdf/`. Fetched this session: `F/` = `scratch/survey_priors/review/fetched/`
(arXiv PDF, converted with pdftotext). Line numbers are lines of the `.txt` file.

## Papers opened (arXiv id, file)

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

## Ledger

### Metallicity
- Dubey: grid -2 <= log10[M/H] <= 2 (L/dubey.txt 1917). [R]
- BOWIE-ALIGN survey Table 2: log(M/H) -1 to 2 (F/ahrer26_survey.txt 245). [R]
- Kirk 2025: "log uniform prior of -2 to 3 on metallicity" (F/kirk25_w15.txt 653-654). [R]
- Claringbold 2026: pRT [M/H] -2 to 3 (L/hatp30.txt 799-800); BeAR "log-uniform prior of 0.1-1000x solar" (1009-1010). [R]
- Welbanks 2024 Ext. Data Table 1: [M/H] (0.5, 2.0) (F/welbanks24.txt 1043). Bell 2023: [M/H] -0.5 to 2.0 (F/bell23.txt 619).
  Beatty 2024: 0 <= [M/H] <= 3.0 (L/beatty.txt 1945). Fu 2024 Ext. Data Table 2: [M/H] -0.5 to 2.25 (F/fu24_hd189.txt). [R]
- Mukherjee Table S: [M/H] U(-1.0, +3.0) (L/mukherjee_l.txt 2243). Schmidt Table: POSEIDON log[M/H] U(0.5, 4.0), pRT U(-1.0, 3.0). [R]

### C/O (all linear-uniform unless stated)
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

### S/O
- No paper opened fits S/O with a prior. Fu 2024: a free H2S scaling in the grid retrieval gives S/H (F/fu24_hd189.txt 1288-1294).
  Kirk 2025: free sulfur species in a hybrid retrieval (F/kirk25_w15.txt 654-660). Tsai 2023: solar S, varied metallicity and C/O. [R]

### Kzz
- Dubey: log10 Kzz U[6, 10] (L/dubey.txt 1918, 14318). Welbanks: (7, 10), "vertically constant", posterior 8.62 +0.42/-0.22
  (F/welbanks24.txt 1047-1050). Beatty: 7-10, "vertically constant eddy mixing" (L/beatty.txt 1946-1947). [R]
- Sing 2024 (same planet, WASP-107b): Kzz = 10^(11.6 +/- 0.1), grid log Kzz 11 to 13 (F/sing24.txt 43, 642-643). [R]
- Mukherjee: log Kzz U(7, 14) (cloud model) (2248). Louie/Grant pRT cloud Kzz U(5, 13). [R]
- Tsai 2023 uses a pressure-dependent Kzz profile, eq. 2 (F/tsai23.txt 711-723). [R]

### Guillot T-P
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

### Radius and mass
- BOWIE-ALIGN survey Table 2: R_ref 0.8-1.2 Rp; planet mass 0.95-1.05 Mp, free (F/ahrer26_survey.txt 259-261). [R]
- Kirk 2025: Gaussian prior on log g, mean 2.828, sd 0.041 (F/kirk25_w15.txt 926-927). Claringbold: Gaussian log g, sd 0.03
  (L/hatp30.txt 987-989). [R]
- Dubey: gravity fixed as baseline, freed for 3 planets by evidence (L/dubey.txt 1816-1819). [R]
- Welbanks: xRp (0.5, 1.5). Louie POSEIDON: Rp,ref U(1.5895, 2.1505) RJ. [R]
- Masses in BOWIE-ALIGN Table 1: NGTS-2b 0.74 +/- 0.13 MJ (18%), WASP-15b 0.542 +/- 0.054 (10%), WASP-17b 0.512 +/- 0.037 (7%). [R]

### Clouds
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

### H-
- Louie Table 5: pRT log H- U(-14.6, 0.4) mass fraction; POSEIDON log H- U(-12, -0.3) [I: scrambled table]; posterior -10.19 +0.30/-0.23; H- favoured
  5.1 sigma; over a grey deck 3.1 sigma, "solely due to a dip in the spectrum after 1.5 um"; data include STIS and SOSS from 0.6 um
  (L/louie.txt 2543-2575, 3480). [R]
- Dubey: H- only for WASP-121b and WASP-17b, "H- opacity for ultra-hot planets"; prior [1e-14.6, 1e0.4] (1784, 1846-1855). [R]
- Schmidt KELT-7b: "we do not detect H- opacity" (L/ahrer26.txt 2512-2513). [R]

### Stellar heterogeneity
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

### Offsets and errors
- Offsets: BOWIE-ALIGN NRS1/NRS2 +-200 ppm (survey Table 2; Claringbold +-200 and +-100). Mukherjee U(-250, 250). Louie SOSS and MIRI
  U(-500, 500); Fu U(-500, 500). Schmidt U(-750, 750) and U(-1000, 1000). Grant MIRI U(-1000, 1000). Grübel MIRI [-1000, 1000].
  Welbanks MIRI (-50, 500), posterior 282 +49/-41. Measured: PRISM -177 ppm (Carter & May 824), F322W2 163 +/- 34 ppm (Beatty 430),
  SOSS 434, MIRI 169 (Louie). [R]
- Errors: Dubey "without additional jitter, diagonal error inflation" and states the limit (1859, 2859-2862). Fu fits one error
  inflation term per mode, log-uniform -5 to 3 (432-437, tables). [R]

### Sampler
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
