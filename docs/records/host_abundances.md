# Host abundances and the solar vs host normalisation (scratch notes)

Read-only research. Primary texts read: saved paper texts under records/ (extract in extract_raw.txt, made by
tools/extract.py), and arXiv sources downloaded to downloads/ (JEWELS I 2512.04420, JEWELS II 2604.18115,
Sun+2024 2402.08292, Coria+2026 2611.08676, Polanski+2022 2207.13662, Kolecki & Wang 2022 2112.02031,
Biazzo+2022 2205.15796, Welbanks+2019 1912.04904, Crossfield 2023 2303.17622, Turrini+2021 2012.14315,
Polman+2023 2208.00469, Lothringer+ ExoComp 2510.26785). Shifts: tools/shifts.py.

## Code (vulcan-retrieval)
- Solar set: constants.LODDERS2020_LOG_EPS = C 8.47, N 7.85, O 8.73, S 7.15 (Lodders 2020, Table 8 present-day
  photosphere).
- Every survey case file (data/survey/*/..._survey.yaml) starts at 10x Lodders 2020: O_H 0.00537, C_H 0.00295,
  N_H 0.000708, S_H 0.000141 (use_solar false). Spec baseline_metallicity_solar 10.0.
- Model (vulcan-forward _elemental.py): X/H = baseline * exp(lnZ) for O, N; C also * exp(c_o); S also * exp(s_o).
- Report (nautilus_report.py derived_quantities): O/H x solar = 10 e^lnZ; C/O absolute = 0.549 e^c_o; S/O x solar =
  e^s_o. Priors: lnZ 0.1-300x solar; s_o 0.01-100x; C/O 0.025-0.70 absolute.
- So the posterior is in absolute X/H; "x solar" is a fixed divisor. Host-relative = divide by a host number:
  post-processing only, no rerun. The prior edges stay where they are in absolute terms (they move by the host
  offset, at most about 0.4 dex, when expressed host-relative).

## Shifts (dex): host-relative minus solar-relative
See tools/shifts.py output. WASP-39b interim 1 sigma half-widths: S/O 0.20, O/H 0.10, C/O 0.12 dex.
[Fe/H] scaling moves only O/H (by -[Fe/H]); S/O and C/O ratios cancel.
Source-to-source spread of host [S/H]-[O/H]: HD 189733 -0.18 (Sun+2024) vs +0.37 (Kolecki & Wang 2022);
HAT-P-26 +0.16, -0.32, +0.06, -0.28 (JEWELS II, Sun+2024, Biazzo, Kolecki).

## Counts (hand classification of 46 unique saved papers that report a planet composition)
- Solar only: 23. Solar plus a host [Fe/H] remark: 9. Metallicity as x stellar with [Fe/H] as host O/H: 3
  (ahrer26, lewis20, wasp79). Measured host C/O or C, O used: 11 (chubb, hd189, heinke, radica26, wasp96pan,
  2501.00609, 2505.11224, 2507.18722, 2509.16082, 2612.07154, 2612.07155). None normalises S to a measured host S.
- Excluded: methods/model papers, stellar/companion papers, rocky planets, 2407.13994 (mis-saved).
- Shifts with host errors: tools/shifts2.py. VizieR (JEWELS I table) was unavailable.
