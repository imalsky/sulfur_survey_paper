# Literature records

What the papers on the survey planets say, as read for each decision. Each part was written for one question and is left as written.

## JWST transit visits of the 20 survey planets: literature and data status

Checked 14 Dec 2026. Read-only census. Downloaded papers and search pages are in `scratch/data_census/web/` (on daw only, not in git)
(`web/papers/<arXiv id>.txt`, `web/s*_*.html`, `web/archive_jwst.csv`).

Status codes: **PUB-DATA** = PUBLISHED-DATA-PUBLIC; **PUB-NO-TABLE** = PUBLISHED-NO-TABLE; **NOT-PUB** = NOT-PUBLISHED;
**PROP** = PROPRIETARY; **UNVER** = UNVERIFIED. "Preprint" = arXiv only, with the arXiv comment on its status.
"In hand" = already in `data/published_spectra/` (manifest.csv or raw/). Contact names are as printed on the paper.
Emails are on each paper's first page and are not copied here.

### How the search was done (applies to every NOT-PUB row)

- NASA Exoplanet Archive TAP, table `spectra`, all JWST rows for the 20 planets (`web/archive_jwst.csv`, 64 rows).
  No JWST rows exist for HAT-P-1b, WASP-63b, WASP-131b, HATS-72b, WASP-6b or Kepler-12b.
- arXiv web search (all fields: title, abstract, comments, authors), newest first. Queries run, as quoted phrases:
  "X" + JWST for all 20 host names; "Xb" for HAT-P-26, HAT-P-12, HAT-P-30, NGTS-2, WASP-69, HAT-P-1, WASP-80,
  WASP-63, WASP-166, WASP-96, TOI-1130, Kepler-12, HATS-72, WASP-131, WASP-6, WASP-15, WASP-39, HD 189733,
  HD 209458; "X b" for HAT-P-12, HAT-P-30, NGTS-2, HAT-P-1, WASP-80, WASP-63, WASP-166, WASP-96, TOI-1130, HATS-72,
  WASP-131, WASP-15, WASP-39; "WASP-94Ab", "WASP-94 Ab", "WASP-94 A b"; "G140H"; "G235H"; "BOWIE-ALIGN",
  "Grand Tour", "JWST-TST DREAMS", "JWST-MEP"; author lists of Cubillos, Welbanks, Gascón.
  The arXiv API phrase search "X" (no JWST) was also run for every planet, back to 2023.
  The arXiv search splits hyphenated names and missed some known papers (for example Mukherjee+ on WASP-94Ab SOSS).
  So the NOT-PUB rows also rest on survey and later papers that say the data are unpublished or "in prep."
- Tables: for the PUB-NO-TABLE rows (Wang, Ashtari, Triantafillides, Dyrek) every table caption in the arXiv text
  was listed. None holds the transmission spectrum (they hold orbital fits, priors, retrieval results).
- Web search (general engine): HD 189733b MIRI 2001; WASP-69b Cubillos; WASP-63b SOSS; WASP-39b G140H/G235H;
  Grand Tour HAT-P-30b/NGTS-2b SOSS; BOWIE-ALIGN summary; HAT-P-1b MIRI 2950; HATS-72b/WASP-6b/WASP-131b.
- Zenodo refuses this machine (HTTP 403 for every record tried). One record (16276983) was read through a fetch tool.
  The other Zenodo records are listed by number and were not opened.

### A. NIRISS SOSS and MIRI LRS transits

| # | Planet | Mode | Prog/obs | Status | Citation | Where the numbers are | Contact | How confirmed |
|---|---|---|---|---|---|---|---|---|
| 1a | HAT-P-26b | MIRI LRS | 1177/6 | NOT-PUB | none. Announced: Alderson et al. in prep (full SOSS + G395H + MIRI spectrum) | none found | Alderson (paper in prep); MAST PI T. Greene | Gressier+ 2025 (arXiv 2509.16082, AJ accepted), Sec. 1: "full transmission spectrum including NIRISS SOSS, NIRSpec G395H, and MIRI LRS (Alderson et al., in prep.) will be presented in forthcoming papers"; Sec. 5: "A detailed analysis of the full transmission spectrum, including MIRI, will be presented in Alderson et al. (in prep)". The only MIRI transit of HAT-P-26b in MAST is 1177/6, so the tie is inferred. No archive row; searches "HAT-P-26", "HAT-P-26b" find no such paper. |
| 1b | HAT-P-26b | NIRISS SOSS | 1312/1 | NOT-PUB | none. Announced: MacDonald et al. in prep | none found | MacDonald (paper in prep); MAST PI N. Lewis | Gressier+ 2025: "Complementary analyses of the NIRISS SOSS (MacDonald et al., in prep.)". Program 1312 is the same program. Searches as above. |
| 2 | HD 189733b | MIRI LRS | 2001/1 | NOT-PUB | none | none found | MAST PI M. Min | No archive transmission row from MIRI (only Inglis+ 2024 eclipse rows). Calamari+ 2026 (arXiv 2603.12479; local `calamari26.txt`) compares "the JWST MIRI transit data of WASP-17 b, WASP-39 b and WASP-107 b" only. Finnerty+ 2023 (local `hd189.txt`) lists GO 2001 as data that "should provide" an estimate. Web search finds the proposal (2021jwst.prop.2001M) and no paper. |
| 3a | HD 209458b | NIRISS SOSS | 9709/13 | NOT-PUB | none (observed 2026-10-25) | none | MAST PI D. Sing | arXiv "HD 209458" newest hits (to 1 Dec 2026) contain no SOSS paper. My MAST query did not return a level-3 product for 9709/13, so its public status is UNVERIFIED by me (the visit CSV says public since 2026-10-28). Too recent to expect a paper. |
| 3b | HD 209458b | MIRI LRS | 2667/51 | PUB-DATA (in hand) | Chubb et al. 2026, arXiv 2606.00177, AJ, DOI 10.3847/1538-3881/ae75de | Zenodo 10.5281/zenodo.20089901 (in hand: `raw/HD209458b/hd209_ExoTiC_tree_four_leaf_spectra.txt`) | Chubb (first author) | Chubb Sec. 2 (local `chubb.txt`): "We observed one transit of HD 209458b in program GO 2667 (PI: H. R. Wakeford) ... carried out on 2023 July 14". 2667/51 is the only HD 209458 visit of 2667 in MAST, MJD 60139.648-60139.951 = 2023-07-14. CONFIRMED same visit. Partial transit: "only captured a partial transit: ingress plus 19% of full transit". |
| 4a | HAT-P-12b | MIRI LRS | 1281/1 | PUB-DATA (in hand), but see note | Heinke et al. 2026, arXiv 2604.01219, A&A 710, A305. The MIRI reduction itself is "Bouwman et al. (in prep.)" | NASA Exoplanet Archive, Heinke 2026, CASCADe and TEATRO rows (in hand: `raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_1.tbl`, `_2.tbl`) | Heinke (paper); Bouwman for the dedicated MIRI paper | Heinke Table 1 (local `heinke.txt`): MIRI LRS, 4.6-12.4 um, obs. date 2023-06-07, ref. [2] "Bouwman et al. (in prep.)". MAST 1281/1 = MJD 60102.41-60102.70 = 2023-06-07. The archive's `mintranmid` on these MIRI rows (2460115.95) is the SOSS epoch, not the MIRI one. |
| 4b | HAT-P-12b | MIRI LRS slit | 6219/1 | PUB-NO-TABLE | Dyrek et al. 2026, arXiv 2608.04110, Proc. SPIE 14145, DOI 10.1117/12.3101329 | figure only (Fig. 4: slit, slitless and joint spectra). No data statement found. | Dyrek (first author, STScI) | Dyrek Sec. 2.2: "observed a transit of the exoplanet HAT-P-12b ... from March 27 2025 00:54:32 UTC to March 27 2025 11:07:48 UTC"; MAST 6219/1 = MJD 60760.98-60761.46 (27 Mar 2025 UT). The text says "PID 6215" once and "PID 6219" elsewhere (typo in the paper). It also re-reduces slitless 1281/1. |
| 4c | HAT-P-12b | NIRISS SOSS | 1281/3 | PUB-DATA (in hand) | Heinke et al. 2026, arXiv 2604.01219, A&A 710, A305 | Zenodo 10.5281/zenodo.19356398 (not opened) and CDS; archive row in hand (`HAT_P_12_b_3.10993_6155_3.tbl`) | Heinke | Heinke Table 1: NIRISS SOSS, obs. date 2023-06-20, reduction [0] "This work". MAST 1281/3 = MJD 60115.26-60115.55 = 2023-06-20. Data statement: "all resulting transmission spectra, are publicly available via Zenodo (DOI: 10.5281/zenodo.19356398) ... additionally available through CDS". |
| 5 | HAT-P-30b | NIRISS SOSS | 5924/6 | NOT-PUB | none | none | MAST PI D. Sing | Ahrer+ 2026 (arXiv 2612.07155, MNRAS, 4 Dec 2026): "KELT-7b was observed with NIRISS/SOSS alongside NGTS-2b, WASP-94Ab (Mukherjee et al. 2026) and HAT-P-30b as part of JWST's cycle 3 (GO 5924)", citing a paper only for WASP-94Ab. Claringbold+ 2026: "NIRISS SOSS observations taken in March 2025 as part of JWST programme 5924". No archive row; searches as above. |
| 6 | NGTS-2b | NIRISS SOSS | 5924/5 | NOT-PUB | none | none | MAST PI D. Sing | Same Ahrer+ 2026 sentence. Fairman+ 2026 (arXiv 2603.18332): "NGTS-2b has since been observed with NIRISS/SOSS in Cycle 3 (GO 5924, PI: Sing)". No archive row. |
| 7 | WASP-94Ab | NIRISS SOSS | 5924/4 | PUB-DATA (in hand) | Mukherjee et al. 2026, arXiv 2505.10910, Science 392, 858, DOI 10.1126/science.adx5903. Also Fairnington+ 2026 (arXiv 2609.20923, ApJL accepted) and Mukherjee+ 2026b (arXiv 2610.22271, ApJL, DOI 10.3847/2041-8213/aeb6af) | NASA archive, Mukherjee 2026, FIREFLy (in hand: `raw/WASP-94Ab/WASP_94_A_b_3.11708_6047_1.tbl`); Zenodo 10.5281/zenodo.15085825 (dataset ref. in the paper, not opened) | Mukherjee | Mukherjee 2505.10910 methods: observed "on 11 to 12 October 2024. The observations started at 22:36:23 on 11 October". Mukherjee 2610.22271: "observation 4 of GO 5924". Fairnington: "NIRISS/SOSS transit observed on 2024 October 11 in GO 5924". |
| 8a | WASP-69b | MIRI LRS | 3712/2 | NOT-PUB | none | none | MAST PI P. Cubillos | Wang+ 2026 (arXiv 2608.19756, Aug 2026): "Joint analysis with the existing MIRI transmission observations (GO 3712, PI: P. E. Cubillos) may help identify the cloud composition". (Calamari+ 2026 also lists "WASP69 b (GO 3712 PI: Cubillos ...)" among planets "not yet discussed in this work", but that list also holds HD 209458b GO 2667, which Chubb published later, so it is not evidence.) Cubillos author search to Dec 2026: only Pyrat Bay 2.0 (arXiv 2608.07128), which uses SIMULATED WASP-69b spectra. Web search: no paper. |
| 8b | WASP-69b | NIRISS SOSS | 5924/2 | PUB-NO-TABLE (preprint) | Wang et al. 2026, arXiv 2608.19756, "submitted to ApJL" | figure only; no data statement or Zenodo for the spectrum found | Le-Chris Wang (corresponding author) | Wang Sec. 2: "We observed a transit of WASP-69b ... (GO: 5924, PI: D. K. Sing), between May 4th, 2025 23:25:24 UT and May 5th, 2025 05:05:08 UT". MAST 5924/2 = 2025-05-04. No archive row. |
| 9a | HAT-P-1b | NIRISS SOSS | 1201/3 | NOT-PUB | none. Announced: "Schmidt et al., in preparation" | none | S. Schmidt (paper in prep); MAST PI D. Lafrenière | Ashtari+ 2026 (arXiv 2608.28538): "higher-precision NIRISS SOSS data (e.g., Schmidt et al., in preparation)". The tie of that in-prep paper to 1201/3 is inferred (1201/3 is the only HAT-P-1b SOSS transit in MAST). Odd: Ashtari twice calls SOSS observations "future" ("Future NIRISS SOSS observations of HAT-P-1 b will be able to distinguish ..."), although 1201/3 was taken in July 2023. No archive row; searches "HAT-P-1", "HAT-P-1b", "HAT-P-1 b" find no SOSS paper. |
| 9b | HAT-P-1b | MIRI LRS | 2950/1 | NOT-PUB | none | none | MAST PI R. Waters; A. Dyrek leads the first SUPER paper | No archive row. arXiv "HAT-P-1" forms: only Ashtari+ 2026 (G395H). Web search finds the 2950 proposal and "JWST-SUPER I" on HD 106315 c (Dyrek+, arXiv 2609.09893), which names HAT-P-1 b as a SUPER target but analyses only HD 106315 c. |
| 10a | WASP-80b | MIRI LRS | 1177/1 | PUB-NO-TABLE (preprint) | Triantafillides et al. 2026, arXiv 2604.13168 v3 (25 Aug 2026), "revised based on the referee comments", no journal ref yet | figure only. Footnote: "Zenodo link to be created on final submission" | Anastasia Triantafillides (corresponding author) | Methods: "We observed the MIRI/LRS observations on UT 2022 September ..."; MAST 1177/1 = 2022-09-24. The Results section says "24 September 2023" (typo in the paper). Uses MIRI 1177/1 plus NIRCam F444W 1185/103 and F322W2 1185/2. |
| 10b | WASP-80b | NIRISS SOSS | 5924/3 | NOT-PUB for the full spectrum; morning/evening limb spectra public | Fu et al. 2025, arXiv 2507.15854 (ApJL accepted) used it; full analysis "Gascon in prep" | Zenodo 10.5281/zenodo.16276983 (Fig. 2 spectra of 9 planets, folders "unnormalized" and "H_normalized", read via fetch tool). Fig. 2's caption: "The morning (blue) and evening (red) limb spectra for the nine-planet sample", so the record holds limb spectra; a limb-combined spectrum is not expected (inferred; the zip contents were not listed) | C. Gascón (in prep); MAST PI D. Sing | Fu+ 2025 Table 1: "WASP 80 b, GO 5924, Gascon in prep". Fu's Fig. 2 shows morning and evening limb spectra. Sing+ 2026 (arXiv 2609.00263, AJ accepted) also fit this visit's white light curve (Table 2: WASP-80, 5924) for limb darkening, with no spectrum. |
| 11 | WASP-63b | NIRISS SOSS | 2113/5 | NOT-PUB | none | none | MAST PI N. Espinoza | Fu+ 2025 "collected all published JWST transmission spectra of giant exoplanets observed using NIRISS/SOSS" (July 2025); WASP-63b is not in its Table 1. No archive row. arXiv "WASP-63", "WASP-63b", "WASP-63 b": only a 2023 TESS paper. Web search finds the 2113 proposal only. |
| 12 | WASP-166b | NIRISS SOSS | 2062/4 | PUB-DATA (in hand) | Mayo et al. 2025, arXiv 2501.00609, AJ 170, 50 | NASA archive (two SOSS rows, in hand: `raw/WASP-166b/`); Zenodo 10.5281/zenodo.14503925 ("the reduced data are available on Zenodo"; not opened) | Mayo | Archive SOSS rows have T0 2460309.89 = 2023-12-31 = MAST 2062/4. Paper data note quoted. |
| 13 | WASP-96b | NIRISS SOSS | 2734/2 | PUB-DATA (in hand) | Radica et al. 2023, arXiv 2305.17001, MNRAS 524, 835. Also Taylor+ 2023 (2305.16887), Wang+ 2026 panchromatic (2511.16771, AJ 171, 147), Radica+ 2026 (2604.05049, AJ accepted) | NASA archive: Radica 2023 and Wang 2026 rows (in hand); Zenodo 17065171 folder in hand (source paper not re-checked) | Radica | Archive Wang 2026 row T0 2459751.5 = 2022-06-21 = MAST 2734/2, the only WASP-96b SOSS visit (ERO). Radica row tie is inferred (only SOSS visit). |
| 14 | TOI-1130b | NIRISS SOSS | 3385/4 (b). 3385/3 is NOT b | 3385/4: PUB-DATA (in hand). 3385/3: not a b transit (inferred: planet c), no paper found | Barat et al. 2026, arXiv 2605.02036, ApJL 1002, L32, DOI 10.3847/2041-8213/ae5f8b | NASA archive, Barat 2026 SOSS order 1 and 2 rows (in hand: `raw/TOI-1130b/`) | Barat | Barat Sec. 2.3: "Two consecutive transits of TOI-1130b were obtained using JWST NIRSpec/G395H (20th August 2024) and JWST/NIRISS SOSS (24th August 2024)". MAST: 3385/2 G395H MJD 60542.40-60542.68 (20 Aug), 3385/4 SOSS MJD 60546.47-60546.77 (24 Aug), 3385/3 SOSS MJD 60560.92-60561.20 (7 Sep), 3385/1 G395H MJD 60769.68-60769.94. Spacing of visit mid-times (computed): /2 to /4 = 4.075 d = 1.000 b periods; /4 to /3 = 14.44 d = 3.54 b periods; /3 to /1 = 208.75 d = 25.000 c periods (51.23 b periods). See flag 1. |
| 15a | WASP-39b | NIRISS SOSS | 1366/1 | PUB-DATA (in hand) | Feinstein et al. 2023, Nature 614, 670 (arXiv 2211.10493); also Carter+ 2024, NatAs 8, 1008 | NASA archive Feinstein and Carter rows (in hand) | Feinstein | Tie inferred: 1366/1 is the only WASP-39b SOSS visit in MAST and both papers are ERS 1366 (Fu+ 2025 Table 1: "WASP 39 b, ERS 1366, Feinstein et al. (2023)"). I did not open the Feinstein text. |
| 15b | WASP-39b | MIRI LRS | 2783/1 | PUB-DATA (in hand) | Powell et al. 2024, arXiv 2407.07965, Nature 626, 979, DOI 10.1038/s41586-024-07040-9 | NASA archive, three rows (SPARTA, Tiberius, Eureka; in hand) | Powell | Local `powell.txt`: "... Time PID 2783). The observation included the full 2.8-hour transit"; data "obtained ... JWST program DD-2783". |
| 15c | WASP-39b | NIRSpec G140H | 8017/1 | NOT-PUB | none | none | MAST PI L. Welbanks | arXiv "WASP-39" + JWST, "WASP-39b", "WASP-39 b", "G140H", "G235H" (to Nov 2026) and the Welbanks author list: no paper on these visits. Savel+ 2026 (2607.18409) uses archival G395H only (abstract). Web search finds the 8017 proposal only. |
| 15d | WASP-39b | NIRSpec G235H | 8017/2 | NOT-PUB | none (observed 2026-06-15) | none | MAST PI L. Welbanks | Same searches. |
| 16 | Kepler-12b | MIRI LRS | 7849/4, 7849/7 | PROP (until 2027-06-13 and 2027-07-29) | none | none | MAST PI S. Moran | arXiv "Kepler-12", "Kepler-12b": only Holmberg+ 2026 (PRISM). Calamari+ 2026 lists GO 7849 as coming data. Also 7849/2 is public but its 3.5 h window is labelled "neither" in the visit CSV. |
| 17 | HATS-72b | MIRI LRS | 7849/1 | PROP (until 2027-06-03) | none | none | MAST PI S. Moran | arXiv "HATS-72", "HATS-72b", "HATS-72 b": only Coria+ 2026 (2611.08676, host-star abundances). |

### B. NIRSpec and NIRCam transits the survey reduces itself

| # | Planet | Mode | Prog/obs | Status | Citation | Where the numbers are | Contact | How confirmed |
|---|---|---|---|---|---|---|---|---|
| 18 | WASP-69b | NIRSpec G395H | 3712/1 | NOT-PUB | none | none | MAST PI P. Cubillos | Same evidence as 8a: no archive row, no paper in Cubillos author list or "WASP-69", "WASP-69b" searches; Pyrat Bay 2.0 uses simulated data only. |
| 19 | HAT-P-1b | NIRSpec G395H | 5924/8 | PUB-NO-TABLE (preprint) | Ashtari et al. 2026, arXiv 2608.28538, "Accepted to The Astronomical Journal; final revision pending" | figure only; the paper points only to the MAST raw-data DOI 10.17909/va0w-hr48. No archive row. | Reza Ashtari (first author) | Paper: "HAT-P-1 b was observed with NIRSpec BOTS, using the G395H grating", GO 5924. No date is given; tie inferred because 5924/8 is the only HAT-P-1b G395H visit in MAST. |
| 20 | WASP-131b | NIRSpec G395H | 9709/10 | NOT-PUB | none (observed 2026-07-03) | none | MAST PI D. Sing | arXiv "WASP-131", "WASP-131b", "WASP-131 b": only 2023-2024 ground-based papers. |
| 21 | WASP-63b | NIRSpec G395H | 5924/9 | NOT-PUB | none | none | MAST PI D. Sing | Same searches as row 11. |
| 22 | HATS-72b | NIRSpec PRISM | 5924/10 | NOT-PUB | none | none | MAST PI D. Sing | Same searches as row 17. |
| 23 | WASP-6b | NIRSpec PRISM | 5924/16 | NOT-PUB; announced "Fu et al. 2026, in prep." | none | none | G. Fu (in prep); MAST PI D. Sing | Sing+ 2026 (arXiv 2609.00263, AJ accepted): Grand Tour data "including ... WASP-6 b (Fu et al. 2026, in prep.)"; it fit the white light curve (Table 2: WASP-6, 5924) for limb darkening only. arXiv "WASP-6b", "WASP-6 b": only a 2024 simulation paper (2411.07861). |
| 24a | NGTS-2b | NIRSpec G395H | 3838/3 | PUB-DATA (in hand) | Fairman et al. 2026, arXiv 2603.18332, MNRAS 548 (archive bibcode 2026MNRAS.548ag528F) | Zenodo 10.5281/zenodo.18864528 ("spectra and retrieval outputs"; not opened); NASA archive rows (in hand); BOWIE-ALIGN summary Zenodo 23244472 (in hand) | Charlotte Fairman | Fairman: "the NIRSpec/G395H grating on the 10th July 2024"; MAST 3838/3 = MJD 60501.15 = 2024-07-10. |
| 24b | WASP-15b | NIRSpec G395H | 3838/4 | PUB-DATA (in hand) | Kirk et al. 2025, arXiv 2410.08116, MNRAS 537, 3027, DOI 10.1093/mnras/staf208 | Zenodo 10.5281/zenodo.14779026 (not opened); NASA archive rows (in hand); Zenodo 23244472 (in hand) | James Kirk | Kirk: "We observed one transit of WASP-15b on January 26, 2024"; MAST 3838/4 = 2024-01-26. |
| 24c | WASP-94Ab | NIRSpec G395H | 3154/1 | PUB-DATA (in hand) | Ahrer et al. 2025, arXiv 2505.11224, MNRAS 540, 2535, DOI 10.1093/mnras/staf819 | Zenodo 10.5281/zenodo.15430203 (not opened); NASA archive rows (in hand); Zenodo 23244472 (in hand) | Eva-Maria Ahrer | Ahrer: "Our JWST observations of WASP-94A b (GO 3154, PI:Ahrer) took place on 7 June 2024"; MAST 3154/1 = 2024-06-07. |
| 24d | HAT-P-30b | NIRSpec G395H | 3838/5 | PUB-DATA (in hand) | Claringbold et al. 2026, arXiv 2601.13104, MNRAS 546 | Zenodo 10.5281/zenodo.18682265 (named in Kirk+ 2026, 2612.07154; not opened). Claringbold's own data note says only "will also be made available on Zenodo". NASA archive rows (in hand); Zenodo 23244472 (in hand) | Alastair Claringbold | Claringbold: "... 2024, 22:20:47 UT as part of the GO 3838 programme"; 3838/5 is the only HAT-P-30b G395H visit (MAST start MJD 60379.95, 2024-03-09 UT). |
| 24e | BOWIE-ALIGN summary (all four above) | G395H | 3838/3,4,5; 3154/1 | PUB-DATA (in hand) | Ahrer et al. 2026, arXiv 2612.07155, MNRAS, DOI 10.1093/mnras/stag2026; companion Kirk+ 2026, arXiv 2612.07154, DOI 10.1093/mnras/stag1933 | Zenodo 10.5281/zenodo.23244472 (in hand: `raw/zenodo_23244472/`, Eureka! and Tiberius, R=100 and 400, NRS1/NRS2) | Ahrer | Ahrer 2026 data note: "under program numbers #3838 (for WASP-15b, TrES-4b, KELT-7b, NGTS-2b, HAT-P-30b), #3154 (for WASP-94Ab) ... via Zenodo https://doi.org/10.5281/zenodo.23244472". README in hand names "Ahrer et al. 2026, MNRAS". |
| 25a | Kepler-12b | NIRSpec PRISM | 3969/1, 3969/5 | PUB-DATA (in hand) | Holmberg et al. 2026, arXiv 2611.41912, ApJL accepted | OSF 10.17605/OSF.IO/T654A (in hand: `raw/osf_t654a/`) | Holmberg | Holmberg Sec. 2: "Kepler-12 b using JWST/NIRSpec PRISM on 22 April 2024 and 2 July 2024"; MAST 3969/5 = 2024-04-21/22 UT (MJD 60421.97-60422.46), 3969/1 = 2024-07-01/02 UT (MJD 60492.98-60493.47). Data note: "transmission spectra ... are available on the Open Science Framework at doi:10.17605/OSF.IO/T654A". |
| 25b | WASP-80b | NIRCam F322W2 | 1185/2 | PUB-DATA (in hand) | Bell et al. 2023, Nature 623, 709 (arXiv 2309.04042) | NASA archive, Bell 2023 transmission row (in hand: `raw/WASP-80b/WASP_80_b_3.11585_5432_1.tbl`) | Bell | Tie inferred: only WASP-80b F322W2 transit in MAST; Triantafillides+ 2026 calls it the earlier JWST F322W2 transit "[22]". Bell text not opened. |
| 25c | WASP-80b | NIRCam F444W | 1185/103 | PUB-NO-TABLE (preprint) | Triantafillides et al. 2026, arXiv 2604.13168 v3 | figure only; Zenodo "to be created on final submission" | Anastasia Triantafillides | Results: "two new transits of WASP-80 b on 06 October 2023 and 24 September ..." with NIRCam F444W (GTO 1185); MAST 1185/103 = 2023-10-06. |
| 25d | HD 189733b | NIRCam F322W2, F444W | 1633/4, 1633/5 | PUB-DATA (in hand) | Fu et al. 2024, Nature 632, 752; also Zhang et al. 2025, AJ 169, 38 (archive transmission row); Taylor et al. 2026, arXiv 2607.06491, MNRAS (data "available on request") | NASA archive Fu 2024 and Zhang 2025 rows (in hand: `raw/HD189733b/`) | Fu | Tie inferred: these are the only HD 189733b NIRCam transits in MAST (1185/1 and 1274/1 are eclipses). The Fu and Zhang texts were not opened, so which visits Zhang's transmission row uses is UNVERIFIED. |
| 25e | HD 209458b | NIRCam F322W2, F444W | 1274/2, 1274/3 | PUB-DATA (in hand) | Xue et al. 2024, ApJL 963, L5 (archive rows, in hand); also Maguire et al. 2026, arXiv 2609.16834, ApJ accepted (limb spectra; no data link found) | NASA archive Xue 2024 rows (in hand) | Xue | Maguire Sec. 2.1: "two transits of HD 209458 b taken with JWST NIRCam on November 10 and 16, 2022 (JWST program GTO 1274)". MAST: 1274/2 = 2022-11-10, 1274/3 = 2022-11-06 (the paper's "16" disagrees with MAST). Xue text not opened; tie inferred. |

### Flags

1. **TOI-1130.** Barat's SOSS transit of b is 3385/4 (24 Aug 2024), not 3385/3. The visit CSV has the labels
   swapped: it marks 3385/2 and 3385/4 "neither" and 3385/3 "transit". Computed from the MAST windows and the
   archive `pscomppars` ephemerides (b: T0 2458658.74627, P 4.074554 d; c: T0 2458841.60130, P 8.3501898 d):
   b phase 0.454 at both 3385/2 and 3385/4, 0.999 at 3385/3 and 0.231 at 3385/1; c phase 0.978 at both 3385/1
   and 3385/3 (visit mid 4.5 h and 4.4 h before the predicted c mid-transit). So the archive b ephemeris does not
   reproduce Barat's dates. The visit spacing supports Barat: /2 to /4 is exactly one b period, and /3 to /1 is
   exactly 25 c periods, so /1 and /3 are c visits (inferred). With Barat's b transit in /4, the 14.44 d (3.54 b
   period) gap to /3 puts /3 near b phase 0.54, so /3 holds no b transit unless the timing shifts by about 1.9 d.
   No paper on 3385/3 or 3385/1 was found.
2. **HD 209458b 2667/51** is a partial transit (Chubb: "ingress plus 19% of full transit"). The visit CSV calls it
   "neither". The Chubb spectrum in hand is this visit.
3. **HAT-P-12b MIRI 1281/1.** The archive rows are credited to Heinke+ 2026, but Heinke's Table 1 credits the
   reduction to "Bouwman et al. (in prep.)". The archive T0 on those rows is the SOSS epoch. Dyrek+ 2026 also
   re-reduced 1281/1 (figure only).
4. **Papers that used a visit without publishing its spectrum:** Sing+ 2026 (arXiv 2609.00263) fit the white light
   curves of WASP-80b SOSS 5924/3 and WASP-6b PRISM 5924/16 for limb darkening. Fu+ 2025 (2507.15854) published
   WASP-80b SOSS morning and evening limb spectra; the full spectrum is "Gascon in prep".
5. **Typos in the papers:** Triantafillides gives the MIRI date as 2023 in Results and 2022 in Methods (MAST: 2022).
   Dyrek writes "PID 6215" once (MAST: 6219). Maguire writes "November 10 and 16, 2022" (MAST: 10 and 6).
6. **Preprints, not yet in a journal as far as seen:** Wang+ 2026 WASP-69b SOSS (submitted), Triantafillides+
   2026 WASP-80b (revised after referee), Ashtari+ 2026 HAT-P-1b (accepted, final revision pending), Holmberg+
   2026, Maguire+ 2026 (accepted). Fairman+ 2026 is published (archive bibcode 2026MNRAS.548ag528F).
7. **Zenodo records named but not opened** (HTTP 403): 19356398 (Heinke), 15085825 (Mukherjee), 14503925 (Mayo),
   18864528 (Fairman), 14779026 (Kirk), 15430203 (Ahrer 2025), 18682265 (Claringbold). 20089901 and 23244472 are
   already in hand. 16276983 (Fu 2025) was read through a fetch tool.

### Visits where the maintainer could write to someone (most useful first)

Here "useful" means the visit gives SOSS or MIRI coverage the survey can only use as a published spectrum,
for a survey planet, on public data.

1. **WASP-80b MIRI LRS 1177/1** (and F444W 1185/103): Triantafillides (corresponding author). The paper has had a
   referee round; its Zenodo link is promised "on final submission". This is the only MIRI transit with a paper and
   no table.
2. **WASP-69b MIRI LRS 3712/2** (and G395H 3712/1): MAST PI Cubillos. Public since Oct 2025, no paper found.
3. **WASP-69b NIRISS SOSS 5924/2**: Le-Chris Wang (corresponding author). Preprint, figure only.
4. **HAT-P-26b MIRI LRS 1177/6 and SOSS 1312/1**: Alderson (full spectrum, in prep) and MacDonald (SOSS, in prep),
   with MAST PIs Greene and Lewis.
5. **HAT-P-1b MIRI LRS 2950/1**: MAST PI Waters, or Dyrek (lead of the first SUPER paper). No paper. **HAT-P-1b SOSS 1201/3**: S. Schmidt
   (in prep), MAST PI Lafrenière. **HAT-P-1b G395H 5924/8**: Ashtari, for a comparison table (figure only).
6. **HD 189733b MIRI LRS 2001/1**: MAST PI Min. Public since Sep 2023, no transmission paper found.
7. **WASP-80b SOSS 5924/3**: Gascón (in prep) or MAST PI Sing. Fu's limb spectra are on Zenodo 16276983.
8. **HAT-P-30b SOSS 5924/6 and NGTS-2b SOSS 5924/5**: MAST PI Sing. No paper by 4 Dec 2026.
9. **WASP-63b SOSS 2113/5**: MAST PI Espinoza. Public since Sep 2024, no paper found.
10. **HAT-P-12b MIRI slit 6219/1**: Dyrek (SPIE paper, figure only). The slitless 1281/1 numbers are already public.

Comparison only (part B, the survey reduces these itself): WASP-6b PRISM 5924/16 (Fu, in prep), WASP-63b
G395H 5924/9, HATS-72b PRISM 5924/10, WASP-131b G395H 9709/10 (MAST PI Sing); WASP-39b G140H/G235H 8017/1-2
(MAST PI Welbanks). Not worth a letter yet: HD 209458b SOSS 9709/13 (observed Oct 2026), and the proprietary
7849 visits (Kepler-12b, HATS-72b).

### Archive rows not used

- Eclipses are outside the sample.
  - They are: WASP-39b 5634/1 G395H; HAT-P-26b 1312/6 MIRI LRS and 1312/104 G395H; HD 189733b 1185/1 F444W,
    1274/1 F322W2, and 2021/1, 2021/2, 2021/11 MIRI LRS; WASP-69b 1177/3 MIRI LRS, 1185/6 F322W2, 1185/7 F444W;
    HAT-P-1b 1201/4 SOSS; WASP-80b 1177/2 MIRI LRS, 1185/4 F322W2, 1185/5 F444W, 1201/7 SOSS.
  - The phase record confirms WASP-39b 5634/1, HAT-P-26b 1312/104 and HD 189733b 1185/1 and 1274/1 as eclipses
    [M, `candidates.csv`].
- Short-wave images taken beside a NIRCam grism exposure (F210M, WLP4, WLP8) are not downloaded.
- The MIRI IFU visits of HD 189733b, 1633/1, 1633/2 and 1633/3 (CH12 and CH34; SHORT, MEDIUM, LONG), are not LRS
  spectra. No published transmission spectrum is in hand (not searched).
- Kepler-12b 7849/2 MIRI LRS is flagged `neither` by the catalogue.

## Literature answers for the survey decisions (Q1, Q3, Q5, Q7, Q9)

Labels: [V] = verified, I read the primary text this session (PDF from arXiv, converted to text, in `pdf/`).
[I] = inferred or from a search snippet / fetched summary, not read in the primary text.
Quotes are verbatim from the text. Papers are named with their arXiv ID. The files are in
`/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/literature/pdf/`.
POSEIDON source read from GitHub main (`POSEIDON/core.py`), saved in `src/`.

---------------------------------------------------------------------------------------------------

### Q1. Mie silicate material for the five MIRI LRS planets

#### What each paper says [V]

| Planet | Paper | Material reported |
|---|---|---|
| WASP-17b | Grant+ 2023, 2310.08637 | SiO2 (quartz), crystalline alpha-quartz |
| HD 209458b | Chubb+ 2026, 2606.00177 | Mg silicates: Mg2SiO4 or Mg2SiO4 + MgSiO3, not SiO2 |
| WASP-107b | Dyrek+ 2024, 2311.12515 | Silicate, material not fixed: SiO, SiO2, MgSiO3 all fit |
| WASP-39b | Powell+ 2024, 2407.07965 | No condensate feature detected |
| HAT-P-12b | Heinke+ 2026, 2604.01219 | No silicate feature (one line, see below) |

- WASP-17b. "We find that SiO2 (s) is favoured as the dominant cloud species, and is statistically preferred over
  no clouds by 3.5σ in our POSEIDON free retrievals and at 4.2σ in our PICASO equilibrium-chemistry forward models."
  They also tried MgSiO3 and Mg2SiO4: "But, these cloud species could not match the observed mid-infrared
  spectroscopic features." Amorphous SiO2 fits worse (reduced chi2 0.98 to 1.05).
- HD 209458b. Abstract: "The observations indicate the presence of magnesium silicates, most likely Mg2SiO4 or a
  mixture of Mg2SiO4 and MgSiO3." Section 4: "we do not significantly prefer Mg2SiO4 (i.e., forsterite) over
  amorphous MgSiO3 (i.e., enstatite) (Δln(Z)=1.4) when considering the LRS spectra only." SiO2 mixes are not
  preferred (Table 3). Crystalline vs amorphous cannot be separated at the given S/N.
- WASP-107b. "all setups including any silicate component (either SiO, SiO2 or MgSiO3) are preferred over
  simplified setups." Their ARCiS fit uses a mixture: "amorphous MgSiO3, SiO2, SiO and amorphous carbon". Silicates
  are favoured at about 7 sigma. So the data do not pick one species.
- WASP-39b. The Mie retrieval (PyratBay) "did not detect spectral signatures of any condensates in the data";
  "the assumption of a patchy gray cloud was the most suitable for the quality of the observations." Forward models
  (PICASO + Virga) used Na2S, MnS and MgSiO3 clouds. Calamari+ 2026 (2603.12479) reads Powell as: "Despite the
  inability of Mie-scattering cloud models to detect spectral signatures in the transit data, Powell et al. (2024)
  do require a grey cloud prescription". Later papers (Arfaux & Lavvas 2024; Ma+ 2025, both cited by Calamari+ 2026)
  found Na2S + enstatite (NIR) and quartz + enstatite (MIR) clouds [I, via Calamari+ 2026].
- HAT-P-12b. Heinke+ 2026 has no silicate retrieval. One sentence: "it does not exhibit any strong MIRI-specific
  features (e.g. SO2 and silicate clouds; Dyrek et al. 2024)". They also state: "no attempt was made to characterize
  unocculted stellar heterogeneities."
- Dubey+ 2026 (2611.26548) does NOT use one silicate for all planets. "Most planets used a gray cloud deck";
  "WASP-17 b was treated separately with the Ackerman and Marley [66] cloud model and crystalline SiO2 Mie
  scattering, following Louie et al. [67]." SiO2 prior: log-uniform mass fraction [1e-11, 1e0], particle radius
  fixed at 0.06 um, cloud-base pressure 1e-6 to 1e3 bar. They say the SiO2 treatment is "used to avoid forcing a
  gray or power-law cloud description onto a planet for which dedicated analyses have already reported condensate
  cloud opacity."

#### Is there a published basis for one material for all planets? [V]

No paper I found does a homogeneous multi-planet MIRI silicate analysis with one fixed material. The only published
rule that picks the material from a system property is the Mg/Si rule:

- Calamari+ 2024 (2401.11038), abstract (so MgSiO3 is the only material common to both branches): "atmospheres with bulk Mg/Si ≲ 0.9 will form enstatite (MgSiO3) and quartz
  (SiO2) clouds and atmospheres with bulk Mg/Si ≳ 0.9 will form enstatite and forsterite (Mg2SiO4) clouds." In the
  text: "If Mg/Si = 1, no forsterite condenses and the only oxygen-rich condensate is enstatite."
- Calamari+ 2026 (2603.12479): "current silicate cloud species determinations of WASP-17 b, WASP-107 b, WASP-39 b
  and HD 189733 b are in line with predictions laid out in Calamari et al. (2024) based on each system's host star
  Mg/Si ratio". Host Mg/Si in their Table 1: WASP-17 0.90±0.03, HD 189733 0.90±0.03, WASP-39 1.05±0.03,
  WASP-107 1.08±0.18.
- Chubb+ 2026 applies it to HD 209458 (Mg/Si ~ 1): "we would not expect SiO2 and Mg2SiO4 together, while SiO2 and
  MgSiO3 are unfavored", and "the two other confirmed cloud detections on hot Jupiters, HD 189733 b ... and WASP-17 b
  ..., orbit stars with Mg/Si < 0.9 and have SiO2 clouds".
- The rule assumes the planet inherits the stellar Mg/Si and that sequestration at depth holds at the terminator
  (Chubb+ 2026 says so). Host Mg/Si for HAT-P-12 was not found in my sources.

Other temperature-based statements [V]:
- Gao+ 2020 as quoted by Grant+: "below 950 K aerosols are dominated by hazes, and above this temperature silicate
  clouds dominate with minor contributions from other oxygen-rich species."
- Parmentier+ 2016 (1602.03088): "We suggest that a transition occurs between silicate and manganese sulfide clouds
  at a temperature near 1600 K". That is silicate vs MnS, not between silicates.
- Grant+ 2023 Eq. 4 (SiO2 condensation curve): 10^4/Tcond(SiO2) ≈ 6.14 − 0.35 log PT − 0.70[Fe/H]. At solar [Fe/H]
  this is about 1390 K at 1 mbar, 1460 K at 10 mbar, 1540 K at 0.1 bar, 1630 K at 1 bar (my arithmetic from the
  equation). Both Mg silicates "have similar condensation profiles" (Chubb+ 2026, Fig. 7), so T alone does not
  separate MgSiO3 from Mg2SiO4. [V for the quotes, my arithmetic for the numbers]
- Moran+ 2024 (2408.00698): "at the high temperatures of brown dwarf and hot Jupiter upper atmospheres, quartz is not
  the stable crystalline form of silica ... both α- and β-quartz form below 1143 K at 1 bar". So crystalline SiO2
  above that is tridymite/cristobalite, not quartz. This matters if one picks "quartz" refractive indices.

#### Options and recommendation

1. One fixed material for all (e.g. SiO2 as in Dubey for WASP-17b, or amorphous Mg2SiO4). Simple, but no paper does
   it for a sample, and it contradicts the per-planet fits (Grant: Mg silicates fail on WASP-17b; Chubb: SiO2 not
   preferred on HD 209458b).
2. Rule by host Mg/Si (Calamari 2024/2026): SiO2 + MgSiO3 if Mg/Si ≲ 0.9, MgSiO3 + Mg2SiO4 if ≳ 0.9. One rule for all
   planets, published, and it reproduces 4 of 4 tested planets (WASP-17b, HD 189733b, WASP-39b, WASP-107b) per
   Calamari 2026, plus HD 209458b per Chubb 2026. Weak point: WASP-17b and HD 189733b sit at 0.90, right on the edge.
3. Nested mixture: Mg2SiO4 (or MgSiO3) base, with a free fraction of a second species that collapses to zero. Precedent:
   Chubb+ 2026 "MgSiO3 fraction" = MgSiO3 / (MgSiO3 + Mg2SiO4) and the Dyrek+ mixture.
4. Generic opacity (gray/power-law) on planets whose MIRI data show no feature (WASP-39b, HAT-P-12b): precedent is
   Powell and Dubey.

Strongest precedent for "one rule": option 2 (Calamari+ 2024, applied in Calamari+ 2026 and Chubb+ 2026). Strongest
precedent for "extra freedom only where data can constrain it": option 3 or 4 (Dubey: SiO2 only on the one planet
with a dedicated detection; Powell: no Mie detection on WASP-39b).

---------------------------------------------------------------------------------------------------

### Q3. Unocculted spots across visits

#### Formula [V]

Rackham+ 2018 (1711.05691), Eq. 1 (one heterogeneity):

    D_λ,obs = D_λ / [ 1 − f_het ( 1 − F_λ,het / F_λ,phot ) ]

with D the nominal transit depth, f_het the fraction of the projected stellar disk covered, F the spectra of the
heterogeneity and of the photosphere. With spots and faculae:

    ε_λ,s+f = 1 / [ 1 − f_spot (1 − F_λ,spot/F_λ,phot) − f_fac (1 − F_λ,fac/F_λ,phot) ]

Pinhas+ 2018 (1808.10017), Eq. 9 has the same form (S_u over S_o, with δ for the covering fraction). The same
"contamination factor" appears as Eq. 16 in Rathcke+ 2021 (2104.10688).

#### Priors [V]

| Source | Covering fraction | Heterogeneity T | Photosphere T | Grid |
|---|---|---|---|---|
| Pinhas+ 2018, Table 1 | δ uniform 0–0.5 | Thet uniform 0.5 Tphot – 1.2 Tphot | Gaussian, planet specific (their Table 2) | PHOENIX (Husser 2013), DRIFT-PHOENIX below ~2300 K |
| POSEIDON defaults (`core.py`) | f_het, f_spot, f_fac: [0, 0.5] | T_het [0.6, 1.2] Tphot; T_spot [0.6, 1] Tphot; T_fac [1, 1.2] Tphot; log g_het ± 0.5 around photosphere | Gaussian, T_eff_error default 100 K, log g error 0.1 | pysynphot (`cbk04` or `phoenix`) or PyMSG (Goettingen-HiRes) |
| Rackham & de Wit 2024 (2303.15418), Table 2 | filling factors: joint Dirichlet, sum to 1, ordered f1>f2>f3>f4 | component T uniform 2300–5500 K | not separate; all component T uniform | PHOENIX, MPS-ATLAS, SPHINX |
| Rackham+ 2023 (SAG21 review, 2201.09905) | no priors of its own | – | "Some studies ascribe Gaussian priors to T*,phot (e.g., Pinhas et al. 2018; Rathcke et al. 2021) ..., while others use uniform priors (e.g., Iyer & Line 2020)" | "Many model stellar grids are available" |
| Rackham+ 2018 / 2019 (forward models) | from variability: for a 1% I-band amplitude, M-dwarf f_spot_mean about 0.01 (giant spots) or 0.09–0.20 (solar-like spots), max up to 0.5 (their Table 3) | Tspot = 0.86 Tphot (M); Tspot = 0.418 Tphot + 1620 K (FGK); Tfac = Tphot + 100 K | Teff from spectral type | PHOENIX (+ DRIFT-PHOENIX for M5–M9) |
| Rathcke+ 2021 (WASP-79b) | f_het uniform 0–0.5 | not read in detail | Gaussian, 100 K (POSEIDON, ATMO), 500 K (NEMESIS) | Castelli-Kurucz 2004 via pysynphot |
| Kepler-12b (2611.41912) | uniform 0–1 | uniform 6100 ± 2000 K | normal 6100 ± 100 K | not stated in the lines read |
| TRAPPIST-1c (2409.19333) | uniform 0–50% each for spots and faculae | ΔT: spots ≥100 K and ≤1000 K cooler, faculae 0–1000 K hotter | Gaussian 2566 ± 50 K | PHOENIX via PyMSG (also SPHINX) |
| KELT-7b (Schmidt+ 2026, 2607.06708) | f_het U(0, 0.5) | T_het U(4738, 8122) K | N(6632, 60²) K | PHOENIX via PyMSG |

Common choices: 3 parameters (f_het, T_het, T_phot), fixed log g = photosphere log g, PHOENIX (Husser+ 2013) as the
grid. Fournier-Tondreau+ 2024 (2310.14950) say "the most common being a three-parameter model that fits for the
temperature and covering fraction of a single heterogeneity (Pinhas et al. 2018)" and add free log g_het and two
populations. Their POSEIDON priors: f_het U[0, 0.5], T_het U[3500, 1.2 T*], T_phot Gaussian (σ 80 K).

#### One covering fraction per visit or shared? [V unless marked]

There is no consensus. The evidence splits by how far apart the visits are and whether the retrieval is
multi-instrument:

Shared across visits / instruments:
- Kepler-12b (2611.41912, two visits "separated by approximately two months"): the baseline is one static
  heterogeneity for both visits. Letting T_het and f vary per visit was tested: "allowing for temporal changes in
  unocculted stellar heterogeneities yields a more modest increase in evidence (ln B = 2.2 − 3.3)", smaller than for
  varying cloud fraction (ln B = 6.5). Heterogeneities in the base fit were not favoured (ln B = −1.6).
- WASP-79b (Rathcke+ 2021): one set (f_het, T_het, T_phot) fitted to the whole near-UV to IR spectrum (STIS, WFC3,
  Spitzer, ground; epochs differ) [I: abstract says "from the full near-UV to infrared transmission spectrum ...
  using three independent retrieval codes"; the sentence "We adopt a consistent prescription for stellar heterogeneity
  across all three codes" is about the codes, not about visits].
- KELT-7b (Schmidt+ 2026): one f_het, T_het, T_phot for NIRISS + NIRSpec + WFC3/UVIS, plus three free offsets
  U(−750, 750) ppm between data sets. They note the inferred 25% faculae "is likely unphysical".
- HATS-6b (2608.16990): two PRISM transits fitted as a co-added spectrum with a single spot fraction and
  temperature (PHOENIX via PyMSG) [I: from the methods lines read; spot parameters of the co-added fit]. They find
  "HATS-6 b is not as deeply affected by the TLS".

Separate per visit:
- TRAPPIST-1c (Radica+ 2025, 2409.19333): "We perform independent fits to the spectrum of each visit, as they are
  separated by about one year and should not, a priori, be affected by the same TLS contribution." The retrieved
  parameters were consistent: "Despite being separated by 367 days, the retrieved spot and faculae..." (abstract).
- TOI-5205b (GEMS, 2502.06966): three visits fitted individually and as a co-added spectrum; "slight differences in
  the TLS contamination ... intrinsic to each visit propagate through the planet reference radius and cloud-top
  pressure covariances".
- TRAPPIST-1c four-transit framework (2609.37722): "a Gaussian process per epoch modelling the time-varying stellar
  contamination and a single atmospheric model shared across epochs."
- TRAPPIST-1 e (Espinoza+ 2025) is the same GP-per-epoch approach (as quoted in 2609.37722) [I].

Do not combine at all:
- WASP-52b (MEP, 2609.21810): "the combined NIRISS/SOSS and NIRSpec/G395H spectrum shows the stellar contamination
  slope varies across different epochs ... standard atmospheric+stellar retrieval approaches are not suitable for the
  combined JWST NIRISS/SOSS + NIRSpec/G395H dataset. We verified this by attempting a combined retrieval ..., which
  resulted in an unphysically high H2O abundance (≳ 10%)." The NIRISS paper (2412.17072) fitted spots + faculae on
  one visit: f_spot ≈ 30 ± 10%, f_fac ≈ 20 ± 10%, 3.6 sigma.

Single JWST visit (no multi-visit precedent):
- HAT-P-18b (Fournier-Tondreau+ 2024): the JWST retrieval uses the one NIRISS visit; HST/WFC3 and Spitzer were
  compared separately. Unocculted spots 5.8 sigma; preferred solution f_spot = 12 +5/−3 %, f_fac > 4 % (2σ lower limit), T_spot = 4045 K, T_fac about 4950 K.
- WASP-107b (Krishnamurthy+, 2505.20588, the 2025 arXiv paper; I found no 2026 version): spots only in the NIRISS
  SOSS retrieval (5.2 sigma, SCARLET); "stellar contamination is not considered in the NIRSpec/G395H retrievals".
  Murphy+ 2025 (2505.13602) says the effects "should be considered when combining multiple instruments or visits".
- GJ 1214b (Porqueras-León+ 2026, 2609.35721): not a retrieval; correction from contemporaneous monitoring; the JWST
  visit was at "a favourable rotation phase with low stellar contamination".
- HAT-P-12b (Heinke+ 2026): no unocculted-spot model.

Strength of the precedents: the three shared-set cases are weak. Kepler-12b found no evidence for heterogeneities
(ln B = −1.6); Schmidt+ call their 25% faculae "likely unphysical"; WASP-79b did not test per-visit freedom. The only
paper that gives a reason for the choice (TRAPPIST-1c) fits per visit, and WASP-52b shows a combined fit failing.

Reading for the survey: for visits months to years apart, the literature either fits one set with data offsets
(Kepler-12b, WASP-79b, KELT-7b) or avoids combining (WASP-52b) or fits per visit (TRAPPIST-1c, a high-contamination
M dwarf). A per-visit f_het is only precedented where contamination is strong and the visits are about a year apart.
For giant planets around quiet FGK stars, one shared set with per-instrument offsets has the most precedent
(Rathcke, Kepler-12b, Schmidt). A nested option that collapses to the shared case: shared f_het as base, per-visit
f_het added only for stars with a detection (WASP-52 is the cautionary case).

---------------------------------------------------------------------------------------------------

### Q5. H- opacity

#### Which papers include H-, and how n_e is obtained [V]

| Paper (planet, Teq) | H- included? | How |
|---|---|---|
| Louie+ 2025 (2412.03675), WASP-17b, Teq 1755 K, NIRISS SOSS + HST + Spitzer + MIRI | Yes, detected | POSEIDON "H− bound-free absorption (for models with H− included, John 1988)"; H- is a free constant-in-altitude mixing ratio. log H- = −10.19 +0.30/−0.23. "a nested Bayesian model comparison using Model B with and without H− favors its inclusion at 5.1σ". Free-free is not included. Also pRT retrieval consistent. vs gray cloud: 3.1σ. With SOSS alone, H- vs no H-: 4σ (POSEIDON) and 3.3σ (pRT) |
| Schmidt+ 2026 (2607.06708), KELT-7b, Teq 2025 K, NIRISS + NIRSpec + UVIS | Included, NOT detected | "In our free retrievals we include H− bound-free absorption using the line list from John (1988)". Free VMR: log X_H- = −10.11 +1.20/−1.16, "within an order of magnitude of the equilibrium value". Abstract: "but not H− or clouds". The equilibrium-chemistry runs: H- in the grid chemistry |
| Ahrer+ 2025 (2509.12479), KELT-7b G395H | not retrieved (mentioned as "unknown H- opacity") | cloud-deck discussion only |
| Mukherjee+ (2505.10910), WASP-94Ab | No | opacity list: CO, CO2, CH4, H2O, SO2, H2S, HCN, NH3, K, OCS + CIA + Rayleigh |
| Radica+ 2023 (2305.17001), Taylor+ 2023 (2305.16887), Radica+ 2026 (2604.05049), Wang+ 2026 panchromatic (2511.16771), WASP-96b, Teq about 1300 K [I] | No (no mention in the text, searched "H−", "bound-free", "hydrogen anion", "John") | blue slope fit with scattering aerosols |
| Claringbold+ 2026 (2601.13104), HAT-P-30b (BOWIE-ALIGN) | No mention | – |
| Fournier-Tondreau+ 2024, HAT-P-18b | No | – |
| Rathcke+ 2021 (2104.10688), WASP-79b, HST | Yes, 3.3σ | "treat the mixing ratios of H−, H, and e− as independent free parameters"; includes bound-free and free-free (κ = n_H- σ_bf + n_H n_e α_ff). log X_H- ≈ −8.0 ± 0.7 |
| Lewis+ 2020 (2010.08551), HAT-P-41b, 1940 K | Yes, 2.6–2.9σ (jitter 5.1σ for "H-, CrH, AlO or VO") | free; log(H−) = −8.65 ± 0.62. "Under equilibrium thermochemistry, H− is not expected to exist in appreciable (≥10−9 mole fraction) quantities for T ≲ 2500 K (Kitzmann et al. 2018)." Photochemistry (Lavvas+ 2014): electron densities "roughly an order of magnitude higher than predictions from thermal ionization only" |
| Welbanks+ 2022 (2212.03872) | tests HAT-P-41b | the H- claim depends on a few data points (leave-one-out) |
| Alderson+ 2022 (2203.02434), WASP-17b HST+Spitzer | Yes, "H− (John 1988)" in the model | H- free; statistically comparable to the model without |
| Lothringer+ 2025 (2503.15472), WASP-178b, Teq 2470 K, pRT | Yes | "H− (Gray 1992), which is calculated in chemical equilibrium in all cases" (n_e from the equilibrium chemistry) |
| Dubey+ 2026 (2611.26548), 20 planets | Only WASP-121b and WASP-17b | "bulk composition includes atomic H (2%), molecular H2 (74%), and He (4%), along with free electrons represented by a fixed mass fraction of 10−10"; H- bound-free; H- prior log-uniform [1e-14.6, 1e0.4] "motivated from Louie et al." |

Notes:
- Electron density: no read paper computes n_e from Saha ionization of Na and K. The cases are (a) a free H- abundance
  (POSEIDON), (b) free H-, H, e- (Rathcke), (c) full equilibrium chemistry (pRT, Lothringer), (d) fixed e- fraction
  (Dubey). Saha for Na and K is [I]: it is the standard route to an equilibrium n_e at 1500–2000 K but I did not find
  a JWST retrieval that does it. Equilibrium H- stays below 1e-9 for T ≲ 2500 K (Lewis 2020 quoting Kitzmann 2018), so
  the e- from alkali ionization or photochemistry sets the answer.
- Two parametrizations of John 1988 exist. POSEIDON (Louie, Schmidt, Dubey via pRT-style mass fractions) takes a free H-
  abundance: bound-free uses n_H- σ_bf (Rathcke Eq. 14 writes both terms). ExoJAX instead takes n_e and n_H, with the
  Saha factor for H- inside the bound-free coefficient, and has no n_H- input. So a published free log X_H- (Louie,
  Dubey) cannot be passed to ExoJAX without a conversion through n_e and n_H.
- Lowest Teq with a reported H- signal: WASP-79b (HST, 3.3σ bound-free) has Teq about 1700 K [I, literature value; the
  paper's text does not state it], slightly below WASP-17b at 1755 K (JWST, 5.1σ nested vs no H-; 3.1σ vs a gray
  cloud; Louie 2025), so WASP-17b is the lowest-T JWST case. HAT-P-41b 1940 K is 2.6–2.9σ and fragile.
  I found no H- claim at Teq ≲ 1500 K; the 1300–1500 K planets I read (WASP-96b, WASP-94Ab) do not fit H-. The
  physical reason given for the low-T cases is non-equilibrium (photochemistry, H2 dissociative attachment).
  Louie also notes that a sigmoid cloud (Constantinou & Madhusudhan 2024) can mimic the H- shape; they check with
  updated SiO2 indices that "log H− ∼ −10 is still needed".

#### Na2S and KCl condensation [V]

- Visscher+ 2006 (astro-ph/0511136), Eq. 28: 10^4/Tcond(Na2S) ≈ 10.05 − 0.72 (log PT + [Na/H] + 0.5[S/H]) ≈ 10.05
  − 0.72 log PT − 1.08[M/H]. They say: "The L dwarf and the Pegasi planet HD209458b are too warm for Na2S
  condensation (assuming [M/H] ≈ 0 ...) and Na remains in the gas." Visscher 2006 has no KCl.
- Morley+ 2012 (1206.4313), Eq. 20: 10^4/Tcond(KCl) ≈ 12.479 − 0.879 log pt − 0.879[Fe/H], "yielding a
  condensation temperature near ∼ 800 K at 1 bar in a solar-metallicity gas". Na2S: they use Visscher's curve.
- My arithmetic from those equations (solar [M/H] = 0, [Na/H] = [S/H] = [M/H]):

| P (bar) | Na2S Tcond, solar | KCl Tcond, solar | Na2S, 100x | KCl, 100x |
|---|---|---|---|---|
| 1e-3 | 819 K | 662 K | 995 K | 749 K |
| 1e-2 | 870 K | 702 K | 1072 K | 801 K |
| 1e-1 | 929 K | 749 K | 1161 K | 862 K |
| 1 | 995 K | 801 K | 1267 K | 933 K |
| 10 | 1072 K | 862 K | 1395 K | 1016 K |
| 100 | 1161 K | 933 K | 1550 K | 1116 K |

  So for terminator pressures of 1e-3 to 1e-1 bar, Na2S needs T ≲ 820–930 K (solar) and KCl T ≲ 660–750 K. Na and K
  stay in the gas (and can ionize) in the terminator of planets with Teq ≳ 1300–1500 K, unless the night side or the
  deep layer is cold. Chemistry-wise, "Sodium sulfide condensation effectively removes all sodium" below the Na2S
  cloud base (Visscher 2006). Powell+ 2024 includes Na2S, MnS and MgSiO3 in Virga grids for WASP-39b (Teq 1100 K).

#### ExoJAX H- (`exojax.database.hminus`, `exojax.opacity.opacont`, `exojax.rt.layeropacity`) [V, installed exojax 2.6.0]

- Reference: John (1988) bound-free and free-free coefficients. Bound-free valid for 0.125 < λ ≤ 1.6419 um
  (photodetachment threshold); free-free in two wavelength ranges (0.1823–0.3645 um and > 0.3645 um). The code note:
  "alpha has a value of 1.439e4 micron-1 K-1, the value stated in John (1988) is wrong".
- `log_hminus_continuum(nu_grid, temperatures, number_density_e, number_density_h)`:
  - `nu_grid`: wavenumber, cm^-1, [Nnu]
  - `temperatures`: K, [Nlayer]
  - `number_density_e`: electron number density, cm^-3, [Nlayer]
  - `number_density_h`: H atom number density, cm^-3, [Nlayer]
  - returns log10 of the absorption coefficient in cm^-1, [Nlayer, Nnu]. Computed as
    (κ_bf + κ_ff) × P_e × n_H, with κ in cm^4 dyne^-1 and P_e = n_e kB T (dyne cm^-2).
- `OpaHminus(nu_grid).logahminus_matrix(temperatures, number_density_e, number_density_h)` wraps it; it takes cm^-3 and K.
- `layer_optical_depth_Hminus(nu_grid, temperature, pressure, dParr, vmre, vmrh, mmw, gravity)`: pressure in bar,
  `vmre` and `vmrh` volume mixing ratios of e- and H atoms (number densities = vmr × P/(kB T)), gravity in cm s^-2.
  Returns dtau [Nlayer, Nnu].
- ExoJAX has no electron-density or Saha routine (grep for "saha" and "electron" found none); n_e and n_H must be
  supplied. The Saha factor for H- is inside the bound-free coefficient, so H- itself is not an input.
- Not used in `vulcan-forward/src` or `vulcan-retrieval/src` (grep for hminus / Hminus: no hits).

---------------------------------------------------------------------------------------------------

### Q7. Guillot (2010) priors in published retrievals [V]

In every paper in the table, κIR and γ (γ = κ_v/κ_IR) are fitted as log10 values; T and α are linear. The pRT docs
example uses a linear `gamma` and `log_kappa_IR` in its built-in model, so pRT itself does not force log γ.

| Source | T (Teq or Tirr) | log10 κIR (cm² g⁻¹) | log10 γ | Tint |
|---|---|---|---|---|
| Line+ 2013 (1304.5561), two visible streams: κIR, γ1, γ2, α, β | – (β = Tirr factor, 0 to 2) | κIR from 1e-4 to 10 (log fit) | γ1, γ2 from 1e-4 to 10 (log fit); α 0–1 | fixed 100 K |
| POSEIDON defaults (`core.py` on GitHub main) | T_equ [400, 3000] K | [-5, 0] | [-4, 1] | T_int [400, 3000] K |
| Lothringer+ 2025 (2503.15472), pRT, WASP-178b, "3TP" | Teq [1000, 4000] K | [-3, 2] | [-2, 2] | not fitted |
| Grübel+ 2026 (2607.19579), pRT, WASP-39b, NIRISS+NIRCam+G395H+MIRI+PRISM | Tequ [100, 2000] K uniform | [-6, 2] log-uniform | [-3, 3] log-uniform | [100, 2000] K uniform |
| Mukherjee+ (2505.10910), PICASO, WASP-94Ab | Teq U(800, 2100) K | U(−2.0, +0.5) | U(−2.0, +0.5) | U(30, 630) K; α U(0, 1) |
| Dubey+ 2026 (2611.26548), pRT | Guillot tested, rejected | – | – | – |

- Dubey+ 2026: "We further investigated two prescriptions for the T–P profile: a simple isothermal model and the
  parametric profile of Guillot [71] ... the isothermal profile provided higher Bayesian evidence for all planets
  and was therefore chosen for the analysis." (20 planets with JWST spectra.)
- pRT docs (read at petitradtrans.readthedocs.io, the `guillot` module page): units are "infrared mean opacity in
  units of cm^2/g", gamma "ratio between the visual and infrared mean opacities", T_int and T_equ in K,
  `redistribution_coefficient` 0.25 for the global average. The retrieval version `guillot_global_ret` takes
  `delta` = κ_ir/g instead of κ_IR and g. The docs examples I fetched use an isothermal T prior (300 + 2000 x K, i.e.
  300–2300 K) and fix the Guillot values (T_int 750, T_equ 600, log_kappa_IR −1, gamma 1) [I: fetched summary].
  The docs give no recommended prior ranges.
- Mollière+ 2019 (1904.11504) and the Nasedkin+ 2024 JOSS note (2309.06755) only name Guillot 2010 as one possible T-P profile
  ("Parametrized, e.g., Guillot (2010)"); they give no ranges for it.
- Possible slip in POSEIDON: the default prior dictionary key is `log_kappa_ir` while the parameter name used in the
  model is `log_kappa_IR` [I: seen in two files, not run]. Check before relying on the default.
- Typical ranges for the survey if copying precedent: T 400–3000 K or Teq-centred; log κIR about −3 to 2 (wider
  −6 to 2 in pRT, −5 to 0 in POSEIDON, tighter −2 to 0.5 in PICASO); log γ −2 to 2 (−4 to 1 POSEIDON; −3 to 3 pRT);
  Tint 100–2000 K or fixed 100 K (Line); the data usually do not constrain Tint (Mukherjee: 334 ± 180 K inside a
  30–630 K prior).

---------------------------------------------------------------------------------------------------

### Q9. GJ 3470b

#### Properties [V]

- Planet (Beatty+ 2024, 2406.04450): "a radius of 4.2 R⊕, a mass of 11.2 M⊕, and an equilibrium temperature of
  600 K (Bonfils et al. 2012)". The Bonfils+ 2012 abstract itself says m_p = 14.0 ± 1.8 M⊕ and R_p = 4.2 ± 0.6 R⊕, so
  the 11.2 M⊕ is a later value (Beatty does not say where from; the mass is not fitted in their paper) [V for both texts]. Their own values: Rp = 4.22 ± 0.09 R⊕. About 0.035 MJup, so a sub-Neptune, not a giant
  planet (my conversion).
- Host: M1.5 dwarf (Bonfils+ 2012, 1206.5307 abstract: "M1.5 dwarf"). Teff = 3650 ± 50 K (the Gaussian prior from
  Biddle+ 2014 used by Beatty+). R* = 0.50 ± 0.01 R⊙, M* = 0.44 ± 0.04 M⊙ (Beatty+).
- Calibration: it is NOT in the warm/hot giant regime of the survey (Teq 600 K, 4.2 R⊕). It is in the Dubey+ 2026
  sample of 20 planets.

#### JWST data [V]

- Beatty+ 2024: JWST NIRCam only: two transits, GTO 1185, F322W2 + F210M (31 Oct 2022) and F444W (second transit);
  plus two archival HST/WFC3 transits and fifteen Spitzer transits. No MIRI and no NIRSpec in this paper. I found no
  other JWST GJ 3470b spectrum in my searches (inferred from search results only, [I]).
- Detections: "we detect water, methane, sulfur dioxide, and carbon dioxide ..., each with a significance of > 3 σ";
  "the lowest mass – and coldest – exoplanet known to show a substantial sulfur dioxide feature". Metallicity about
  100x solar (grid: 125 ± 40x, C/O 0.35 ± 0.1).

#### Public data [partly verified]

- Eureka! control and parameter files: Zenodo doi 10.5281/zenodo.10779291 [V, stated in the paper].
- A table of the NIRCam spectrum: "The full machine-readable version of this table is available online" with the
  ApJL article [V, stated; I did not open the journal page].
- Data hosting in MAST HLSP: not verified. Raw data are GTO 1185 in MAST (exclusive period not checked) [I].
- Dubey+ 2026 used the published spectrum; their Data Availability says the spectra "were obtained from previously
  published observations".

#### Stellar contamination [V]

- Beatty+ fit stellar heterogeneity (Iyer & Line 2020 prescription) only in the grid-based retrieval: "Stellar
  heterogeneity also appears to play little role in the shape of the spectrum as the spot-covering fraction pushes
  towards the lower prior bound of zero." The free retrieval (Aurora, Madhusudhan & Seager T-P) has no
  heterogeneity term in the text I read.
- They measured the star's variability: "sinusoidal brightness modulations with an amplitude of 2545 ± 130 ppm at a
  period of P = 21.6239 ± 0.0014 days", about half the earlier value, and conclude "we do not expect the variability
  seen in the GJ 3470 system to affect our results significantly". Benneke+ 2019 estimated at most 20 ppm in WFC3
  and < 10 ppm in F322W2/F444W.
- So the published JWST analysis does not need a heterogeneity model. Two JWST visits are the same instrument
  (NIRCam), one epoch each (the F322W2 and F444W transits are separate visits, [V]).

---------------------------------------------------------------------------------------------------

### Notes on gaps

- Q1: Host Mg/Si of HAT-P-12 not found. No homogeneous multi-planet MIRI silicate study found. Dubey+ is a
  population study but takes SiO2 only for WASP-17b.
- Q3: "Krishnamurthy 2026" is not found; the 2025 arXiv paper (2505.20588) was read. HATS-6b spot details are
  from the methods lines, not from a full read.
- Q5: No multi-planet "Ahrer et al. 2026 BOWIE-ALIGN" paper was found. The KELT-7b NIRISS paper (2607.06708) is by
  Schmidt et al. 2026 (author line read; the text does not mention BOWIE-ALIGN). The BOWIE-ALIGN papers checked are
  Ahrer+ 2025 KELT-7b NIRSpec (2509.12479) and Claringbold+ 2026 HAT-P-30b (2601.13104): neither fits H-.
  No JWST retrieval with Saha n_e for Na and K was found.
- Q7: Mollière+ 2020 and the Nasedkin+ 2024 HR 8799 retrieval paper were not read. "Nasedkin 2024" in the table is the
  JOSS note on the pRT retrieval module (2309.06755), which has no Guillot ranges.
- Q7: no prior range is documented for Guillot in the pRT docs; ranges come from papers that used pRT.
- All JWST-era arXiv IDs with 26xx numbers resolved and were read from arxiv.org PDFs.

## Unocculted-spot check for the seven added planets

The rule drops a planet if its own JWST analysis prefers unocculted spots or faculae at about 3 sigma or more on
the data the survey fits. An occulted spot crossing does not trigger the rule. The rows are in
`added_planets_literature.csv`. Checked 14 Dec 2026.

**Result: no planet is dropped.**

- **WASP-80b:** the only one with a JWST paper that tested unocculted spots on the fitted visits. That paper found
  no preference.
- **WASP-69b:** tested only on its NIRISS SOSS visit, which the survey does not reduce. Contamination was
  disfavoured there.
- **The other five:** no test on the fitted data.

Labels: [read] the passage was read; [inferred] reasoning, not a passage; [figure] read off a figure, with no
number in the text. Page numbers are PDF pages.

### How the search was done

- Papers: arXiv 2604.13168, 2608.19756, 2608.28538, 2609.00263, 2507.15854, 2611.08676 and 2309.04042.
- The text was searched twice: as laid out, and with line breaks joined, which catches words split across lines.
  Search stems: spot, facul, contam, hetero, inhomog, unocc, TLS, Rackham, activ, crossing.
- arXiv API searches, newest first: title or abstract for each planet name; all fields for each name with and
  without a space before "b", and "Grand Tour"; authors Fu, Cubillos, Gascon, S. P. Schmidt, McCreery.
- Limit: the arXiv search splits hyphenated names and loses hits (the "WASP-80" query did not return Bell et al.
  2023). So each "no paper" result also rests on `docs/records/literature.md`, and on later papers
  that call the data "in prep".

### WASP-80b

1. Papers
   - Bell et al. 2023, arXiv 2309.04042: F322W2 transit and eclipse. [read]
   - Triantafillides et al. 2026, arXiv 2604.13168 v3, "The Identification of CS2 and Evidence for Carbon-Sulfur
     Chemical Coupling in a Warm Giant Exoplanet Atmosphere". It fits F322W2 and F444W (the fitted visits) jointly
     with MIRI LRS. [read] Its p.3 date "24 September 2023" is a typo: the methods give the MIRI date as "UT 2022
     September 24". [read]
   - Not on fitted data: Fu et al. 2025 (2507.15854) gives SOSS limb spectra; Sing et al. 2026 (2609.00263) fits
     only the SOSS white light curve. [read]
2. Test for unocculted spots
   - Bell et al. 2023: no. [read; the joined-text sweep has no stellar-contamination hit] Free retrieval, Methods
     p.10: "a total of 17 parameters: 6 for the volume mixing ratios ..., 6 for the pressure-temperature profile,
     4 for the inhomogeneous clouds and hazes, and 1 for the reference pressure". Grid fit, p.12: "a total of 6
     parameters to fit the transmission spectrum".
   - Triantafillides et al. 2026: yes, as a trial in the grid retrieval of the joint spectrum. [read] Section 5,
     p.18: "We also experimented with power-law hazes and stellar heterogeneity, but these had virtually no impact
     on the nominal solutions, unsurprising as our data cover relatively long (> 2.5µm) wavelengths where these
     effects are minimal." Table 2, p.19: fspot = 0.01 +0.01/-0.01 (prior 0 to 0.5); Tspot = 3746 +271/-620 K.
3. Preference
   - None is stated: no Bayes factor or sigma for the spot term. [read] fspot is within about 1 sigma of zero.
     [inferred from Table 2]
   - The text says "for a total of 8 free parameters"; Table 2 lists ten. The eight non-spot rows match the text's
     list, so the nominal fit probably has no spot term, and fspot and Tspot come from the trial run. [inferred]
4. Occulted spots
   - Bell et al. 2023, F322W2 transit (1185/2), Methods p.8: "There is no evidence for stellar activity in either
     observation nor any starspot crossings in the transit observations". The only cuts are >10-sigma outliers,
     plus the first 110 integrations of the eclipse. There is no spot mask. [read]
   - Triantafillides et al. 2026, Section 3.5, p.12: "The NIRCam/F444W and simultaneous shortwave (F210M)
     observations show the signature of an occulted star-spot just before egress. Additionally, the MIRI/LRS
     broadband lightcurve also shows the signature of occulted star-spots just before egress. In the broadband
     joint transit model, we mask the occulted starspots in these lightcurves. However, for the NIRCam spectral
     lightcurves we fit a Gaussian shape to the signal of the occulted spots". The spot centre time and width were
     fitted to F210M, but no values are quoted, and the text gives no masked time window. [read]
   - Fig. 5 (p.20): the F210M bump spans about +0.01 to +0.03, peaking near +0.02, on an axis labelled "Phase".
     [figure] The axis is probably days from mid-transit: in Fig. 1 egress is near +0.04 d, and in Fig. 5 the flux
     is still in transit at +0.03. [inferred]
   - Spectroscopic fits: Eureka! fits F444W with a 3-spot fleck model (Section 3.7.2, p.14). MIRI: "three occulted
     starspots were favored" (Section 3.8.1, p.16). The F322W2 visit is not named as spotted; its Eureka! fit is a
     plain batman model (p.14). [read] Fig. 6: the F444W spot heights in the spectroscopic light curves are about
     100 to 1000 ppm. [figure]
   - Fu et al. 2025, Fig. 3 caption, p.5: "The spot crossings are removed from the light curves". This is the SOSS
     visit, and the caption does not say which of its nine planets have crossings. [read]
5. Host
   - Bell et al. 2023: "cool K7–M0 V star" (p.2); "the star has previously been estimated to have a ∼3%
     spot-covering fraction" (p.8). [read]
   - Triantafillides et al. 2026: Teff = 4143 K (p.13); TESS rotation period 3.15 ± 0.01 d, "a roughly sinusoidal
     signal ... consistent with starspot-induced modulation" (Section 4.1, p.17); Lx = 8.0e28 erg/s, in the
     saturated regime; age < 195 Myr. log R'HK is cited with no value printed. [read] TESS modulation is about 0.3
     to 0.4 % peak to peak in Fig. 7. [figure]
6. Verdict: keep (tested, no preference). Flag: the host is young and spotted. The fitted F444W visit has an
   occulted spot, which the paper fits out. The fitted F322W2 visit has none.

### WASP-69b

1. Papers: no JWST paper analyses the fitted G395H visit (3712/1). [read] Wang et al. 2026 (2608.19756) analyses
   the SOSS visit 5924/2. [read] Schlawin et al. 2024 (2406.15543) is emission [title read]; 2601.02621, 2611.34720
   and 2608.11881 use WASP-69b only as a model case [abstracts read].
2. Test: none on the fitted data. On SOSS, Wang et al. Section 5.2, p.10: "In retrievals that considered impacts
   on the transmission spectra from the transit light source effect (TLSE ...), we marginalized over possible
   stellar contamination from unocculted starspots or faculae". The fhet prior is U(0, 0.5) (Table 4). [read]
3. Preference (SOSS only, each limb separately): Section 5.3.2, p.14: "the models without stellar contamination
   are favored by ∆BIC = 10.3 and 8.2 for the evening and morning limbs". The same passage: "the inferred spot
   covering fractions are 0.12±0.02 and 0.03±0.02 for the evening and morning spectra ..., differing by more than
   3σ". [read] That ">3σ" is the gap between the two limbs, not a preference for spots. Flag: the evening-limb
   fraction is about 6 sigma from zero [inferred], inside a model that delta BIC disfavours, and on SOSS only, so
   it does not trigger the rule. No limb-combined spectrum was tested. [inferred] Delta BIC was not converted to
   sigma.
4. Occulted spots: Wang et al. report none. A "facular crossing" appears only as a citation of the ground-based
   work of Petit dit de la Roche et al. 2024 (Section 7.1). [read]
5. Host (Wang et al.): "an active K dwarf" (p.2); Teff = 4920 +60/-40 K (Table 2). No log R'HK and no rotation
   amplitude are given. [read]
6. Verdict: keep (untested on the fitted G395H). The one JWST test, on SOSS, disfavours contamination.

### HAT-P-1b

1. Papers: Ashtari et al. 2026, arXiv 2608.28538: G395H (5924/8) fitted jointly with HST STIS and WFC3. [read] No
   paper on SOSS 1201/3 or MIRI 2950/1. [read, the status tables at the top of this page]
2. Test: no. In the joined text the stems hit only "heterogeneous, cross-generational results" (about the
   literature) and "inhomogeneous cloud and haze". Table B1 (p.21) lists every POSEIDON and SANSAR prior; none is
   stellar. [read]
3. Preference: none.
4. Occulted spots: none reported. [read]
5. Host: "one of the stars of a binary pair of G-stars" (p.2); Teff = 5980 K, adopted for limb darkening. No
   activity index is given. [read]
6. Verdict: keep (untested).

### WASP-131b, WASP-63b, HATS-72b

No JWST paper was found for any of the three, so there is nothing to test. Verdict for each: keep (untested).

- WASP-131b: the arXiv hits are 2304.12163, 2001.08225 and 2001.08224, none from JWST. [titles read] Teff = 5990 K
  (`records/planet_parameters/reduction_params.csv`), about F9/G0. [inferred]
- WASP-63b: the only arXiv hit is Maciejewski et al. 2023 (2312.03319), a TESS paper. [title read] Teff = 5550 K,
  about G7. [inferred]
- HATS-72b: the only arXiv hit is Coria et al. 2026 (2611.08676), on host-star abundances. [abstract read] Teff =
  4656 K, about K4. [inferred]

### WASP-6b

1. Papers: no JWST spectrum paper. Sing et al. 2026 (2609.00263) fits the PRISM 5924/16 white light curve, for
   limb darkening only. [read] The spectrum is "Fu et al. 2026, in prep." [read, the status tables at the top of this page]
2. Test: none. Sing et al. 2026 has no spot, crossing or contamination hit. [read]
3. Preference: none.
4. Occulted spots: none reported in Sing et al. 2026. [read] Tregloan-Reed et al. 2015 (1503.09184) is titled
   "Transits and starspots in the WASP-6 planetary system", so ground-based crossings are known. [title read]
5. Host: Sing et al. 2026, Section 3, p.11: "WASP-6, which has a log[R'HK] = −4.741 (Sing et al. 2016; see Table
   2) making it the most active star in the current study where the classical activity measurement is defined".
   [read] Teff = 5438 K, about G8/G9. [inferred]
6. Verdict: keep (untested). Flag: the host is active, and crossings have been seen from the ground.

## Host abundances and the solar vs host normalisation (scratch notes)

Read-only research. Primary texts read: saved paper texts under records/ (extract in extract_raw.txt, made by
tools/extract.py), and arXiv sources downloaded to downloads/ (JEWELS I 2512.04420, JEWELS II 2604.18115,
Sun+2024 2402.08292, Coria+2026 2611.08676, Polanski+2022 2207.13662, Kolecki & Wang 2022 2112.02031,
Biazzo+2022 2205.15796, Welbanks+2019 1912.04904, Crossfield 2023 2303.17622, Turrini+2021 2012.14315,
Polman+2023 2208.00469, Lothringer+ ExoComp 2510.26785). Shifts: tools/shifts.py.

### Code (vulcan-retrieval)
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

### Shifts (dex): host-relative minus solar-relative
See tools/shifts.py output. WASP-39b interim 1 sigma half-widths: S/O 0.20, O/H 0.10, C/O 0.12 dex.
[Fe/H] scaling moves only O/H (by -[Fe/H]); S/O and C/O ratios cancel.
Source-to-source spread of host [S/H]-[O/H]: HD 189733 -0.18 (Sun+2024) vs +0.37 (Kolecki & Wang 2022);
HAT-P-26 +0.16, -0.32, +0.06, -0.28 (JEWELS II, Sun+2024, Biazzo, Kolecki).

### Counts (hand classification of 46 unique saved papers that report a planet composition)
- Solar only: 23. Solar plus a host [Fe/H] remark: 9. Metallicity as x stellar with [Fe/H] as host O/H: 3
  (ahrer26, lewis20, wasp79). Measured host C/O or C, O used: 11 (chubb, hd189, heinke, radica26, wasp96pan,
  2501.00609, 2505.11224, 2507.18722, 2509.16082, 2612.07154, 2612.07155). None normalises S to a measured host S.
- Excluded: methods/model papers, stellar/companion papers, rocky planets, 2407.13994 (mis-saved).
- Shifts with host errors: tools/shifts2.py. VizieR (JEWELS I table) was unavailable.
