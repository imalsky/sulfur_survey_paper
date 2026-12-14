# JWST transit visits of the 20 survey planets: literature and data status

Checked 14 Dec 2026. Read-only census. Downloaded papers and search pages are in `scratch/data_census/web/` (on daw only, not in git)
(`web/papers/<arXiv id>.txt`, `web/s*_*.html`, `web/archive_jwst.csv`).

Status codes: **PUB-DATA** = PUBLISHED-DATA-PUBLIC; **PUB-NO-TABLE** = PUBLISHED-NO-TABLE; **NOT-PUB** = NOT-PUBLISHED;
**PROP** = PROPRIETARY; **UNVER** = UNVERIFIED. "Preprint" = arXiv only, with the arXiv comment on its status.
"In hand" = already in `data/published_spectra/` (manifest.csv or raw/). Contact names are as printed on the paper.
Emails are on each paper's first page and are not copied here.

## How the search was done (applies to every NOT-PUB row)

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

## A. NIRISS SOSS and MIRI LRS transits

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

## B. NIRSpec and NIRCam transits the survey reduces itself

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

## Flags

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

## Visits where the maintainer could write to someone (most useful first)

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

## Archive rows not used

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
