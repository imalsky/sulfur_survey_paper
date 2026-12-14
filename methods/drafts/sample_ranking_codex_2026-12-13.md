# Recommended JWST sulfur survey

**I recommend 20 planets, retaining 12 of the current 14 and adding eight.** WASP-39b is the strongest benchmark. WASP-69b, HAT-P-1b and WASP-80b are particularly valuable additions now that an existing NIRSpec/NIRCam reduction is unnecessary and CS₂ opacity is available.

I would move **WASP-127b to reserve** because of its compromised observation, and **exclude NGTS-2b pending a better mass**. I found no verified ≥3σ unocculted-spot rejection among the current fourteen.

## Selection and interpretation

- **[I] Mass precision.** I propose a maximum mean fractional 1σ uncertainty of **15%**, with a separate rejection for seriously discrepant published masses. This threshold is my recommendation. The fixed-mass model makes it consequential (`scratch/paper_tests/plan/survey_prelaunch_handoff.md:96`).
- **[I] Temperature.** I use 700–1800 K inclusively, with \(T_{\rm eq}=T_\star/\sqrt{2a/R_\star}\), using the survey's preferred precise \(a/R_\star\) where available. I impose no additional stellar-temperature cut.
- **[V] Census.** The existing screen has 804 rows, 30 positive and four ambiguous matches. Its original cuts excluded hosts below 4000 K and allowed masses to 2 MJ and temperatures to 2000 K (`sample_check/apply_cuts.py:18-27`, `sample_check/build_out.txt:1`). I reopened those exclusions. The table includes all 63 rows with a matched observing program, additional cool-host candidates and relevant near misses. The other 741 have no matching program in this inventory.
- **[I] Information estimate.** I calculated \(H=k_BT_{\rm eq}/(2.3m_Hg)\), \(g=GM_p/R_p^2\), and \(\Delta D=10^6(2R_pH/R_\star^2)\). The information column gives **one scale height / approximate 1σ bin error**, both in ppm near 4 µm at R≈100. For existing spectra I converted radius-ratio errors into depth errors and scaled their bin widths to 0.04 µm. Forecasts marked `~` use \(70\,10^{0.2(K-10)}\sqrt{3/(Nt_{14})}\) ppm, 95 instead of 70 for PRISM, and a 20 ppm floor, using [STScI target magnitudes and durations](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html). These are comparative estimates. Clouds, chemistry, molecular overlap and stellar contamination can substantially reduce actual S/O information.

### Reading the table

**★** = current run file. **1–20** = recommended. **21–25** = reserves. **26 onward** = stop, with the exclusion or missing requirement stated.

**H** = G395H, **M** = G395M, **P** = PRISM, **32/44** = NIRCam F322W2/F444W. Numbers are program/observation. `X` means exclusive until the indicated date, `plan` means unobserved. Dates without a year are in **2027**. SOSS and LRS are listed separately as **pub** (published), **raw** (public observation, usable published spectrum unverified), or **—** (no qualifying visit found).

Activity flags are **A** (documented activity or spots), **L** (low activity), **!** (heightened concern), **?** (insufficient assessment). Approximate spectral classes are inferred where classifications are missing. Spot status **OK** means no disqualifying preference identified, **?** means the paper-level check remains open, **cross** means an occulted spot, and **FAIL** means the rejection rule applies. An open check is provisional eligibility.

**Evidence key.** `[V]` refers to the following local files. Each abbreviated reference in the table gives its line number. Web-linked measurements are separately sourced. Rankings, calculated depths, forecasts, activity-risk judgments and event interpretations are `[I]`.

- Relative to `scratch/survey_decisions/sample_check/`, **C** = `candidates.csv`, **A** = `pscomppars_transiting.csv`, **T** = `mast_timeseries_all.csv`, **E** = `ephem.csv`.
- Relative to `scratch/survey_decisions/`, **M** = `hosts_params/mass_most_precise.csv`, **R** = `hosts_params/ars/ars_most_precise.csv`, **L** = `literature/answers.md`, **D** = `literature/pdf/`.
- **S** = `scratch/paper_tests/plan/survey_table.md`, **P** = `scratch/paper_tests/plan/survey_methodology.md`, **N** = `notes.md`. Published-spectral error estimates use the corresponding `data/survey/<planet>/*.csv` files, with their sources recorded in S:94–111.

## Single ranked candidate table

| Rank | Planet | Mass MJ (precision) | Teq K | Host / Teff K / activity | Public NIRSpec or NIRCam transits | NIRISS SOSS | MIRI LRS | 1H / σ ppm | Spot rule | Ranking rationale and verified evidence |
|---:|---|---:|---:|---|---|---|---|---|---|---|
| **1** | **★ WASP-39b** | 0.280 (10.7%) | 1149 | G8 / 5485 ? | 1366/3 H, /4 P, /2 32 | pub | pub 2783/1 | **416/72** | OK | Best SO₂ benchmark, multiple modes. PRISM saturated below 2 µm. 5634/1 is eclipse. C:750 M:2 A:672 N:1739–49 |
| **2** | **★ WASP-94Ab** | 0.452 (7.4%) | 1618 | F8 / 6170 L | 3154/1 H | pub 5924/4 | — | **276/36** | OK | Exceptional precision, hot misaligned comparison. TESS contamination check. C:793 M:9 R:20 A:683 D/wasp94_arxiv.txt:121–123 |
| **3** | **WASP-69b** | [0.260 (6.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-69) | 971 | K5 / 4792 A | 3712/1 H | [pub](https://arxiv.org/html/2608.19756v1) 5924/2 | raw 3712/2 | **249/~25** | OK | Bright cool Saturn, excellent leverage. SOSS disfavors stellar contamination. Both NIRCam visits and 1177/3 are eclipses. C:776 A:684 T:1581,1660,2477 |
| **4** | **★ HD 209458b** | 0.685 (2.1%) | 1453 | G0 / 6091 L | 1274/2 32, /3 44 | raw 9709/13 | pub 2667/51 **partial** | **172/26** | OK | Excellent gravity and NIRCam precision. LRS captured ingress plus only 19% of full transit. C:133 M:6 A:663 T:55,2719 D/chubb.txt:207–230 |
| **5** | **★ HAT-P-26b** | 0.059 (11.9%) | 1015 | K1 / 5079 ? | 1312/3 H | raw 1312/1 | raw 1177/6 | **243/62** | [OK](https://arxiv.org/html/2509.16082v1) | Published SO₂ evidence, valuable low-mass extreme. TLS ΔlnZ=0.28. Check saturation margins. /104 and 1312/6 are eclipses. C:32 M:13 A:658 T:3060,3193 N:1394 |
| **6** | **★ HD 189733b** | 1.150 (3.4%) | 1200 | K2 / 5052 A | 1633/4 32, /5 44 | — | raw 2001/1, X 11301/1 Oct 4 | **114/18** | cross, OK | Bright high-mass anchor. Mask crossing, check wavelength calibration and stellar correction. 1185/1 and 1274/1 are eclipses. C:132 M:12 A:662 T:22,1512 N:1750–58 |
| **7** | **HAT-P-1b** | 0.524 (3.4%) | 1347 | G0 / 5980 ? | 5924/8 H | raw 1201/3 | raw 2950/1 | **183/~42** | OK | Three consistent reductions and tentative H₂S. Excellent mass. C:22 M:19 A:657 T:3219,2242 `hosts_params/downloads/arxiv/hatp1_pdf.txt:45-56` |
| **8** | **WASP-80b** | 0.562 (4.8%) | 813 | K7–M0 / 4143 A | 1185/2 32, /103 44 | raw 5924/3 | published analysis, table needed 1177/1 | **179/~39** | cross, OK | Important CS₂ case, now modelable. Use both grisms. Mask occulted spots. M:20 R:19 A:680 `wasp80b_inventory.csv:2-13`, P:97–98, [paper](https://arxiv.org/html/2604.13168v2) |
| **9** | **★ HAT-P-12b** | 0.208 (4.6%) | 958 | K4 / 4650 L | 1281/2 M | pub 1281/3 | pub 1281/1, raw 6219/1 | **353/88** | cross, OK | Large features and broad coverage. Cloud-muted sulfur likely. Paper tested a crossing, no unocculted-spot fit. C:24 M:4 A:652 T:2921 D/heinke.txt:772–780,1421–1425 |
| **10** | **WASP-131b** | [0.273 (7.0%)](https://www.astro.keele.ac.uk/jkt/tepcat/planets/WASP-131.html) | 1464 | F9 / 5990 ? | 9709/10 H | — | — | **173/~32** | ? | Bright inflated Saturn. Strong forecast, recent public observation. C:687 A:710 T:2310 |
| **11** | **★ WASP-15b** | 0.592 (3.2%) | 1649 | F7 / 6300 ? | 3838/4 H | — | — | **152/53** | OK | Precise mass, hot sulfur-chemistry comparison. C:700 M:17 A:667 S:89,110 |
| **12** | **WASP-63b** | [0.380 (7.9%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-63) | 1529 | G6 / 5550 ? | 5924/9 H | raw 2113/5 | — | **139/~39** | ? | Good forecast. Adopt Hellier's measured mass instead of composite 0.37±0.09. C:771 A:677 T:266,1576 |
| **13** | **★ HAT-P-30b** | 0.746 (2.7%) | 1713 | F7 / 6304 ? | 3838/5 H | raw 5924/6 | — | **171/59** | OK | Excellent reduction reference and mass. Sulfur weak in published retrievals. C:37 M:16 A:659 T:1466 N:1614–16 D/hatp30.txt:946–958 |
| **14** | **★ WASP-166b** | 0.101 (5.0%) | 1275 | F9 / 6050 ? | 2062/3 M | pub 2062/4 | — | **91/35** | OK | Useful intermediate mass. Three groups for brightness, [designed to avoid saturation](https://arxiv.org/html/2501.00609v1). C:712 M:8 A:741 S:103 |
| **15** | **★ WASP-96b** | 0.480 (6.3%) | 1288 | G8 / 5540 ! | 4082/1 H | pub 2734/2 | — | **180/92** | OK | Useful SO₂ regime. Spots can mimic optical slope, no decisive preference reported. C:795 M:7 A:682 D/radica26.txt:1905–1926 |
| **16** | **★ Kepler-12b** | 0.431 (9.4%) | 1479 | G0 / 5947 ? | 3969/1,5 P | — | 7849/2 raw incomplete, /4 X Jun 13, /7 X Jul 29 | **360/139** | OK | Two unsaturated PRISM visits. Cloud variability and antenna movement require care. C:220 M:11 A:896 L:141–144 T:1486,740,2103 D/kepler12.txt:125–134 |
| **17** | **HATS-72b** | [0.1254 (3.1%)](https://www.astro.keele.ac.uk/jkt/tepcat/planets/HATS-72.html) | 740 | K5 / 4656 ? | 5924/10 P. Hold 2594/1 M | Acquisition only found | X 7849/1 Jun 3 | **183/~84** | ? | Excellent cool low-mass comparison. G395M timing misses predicted transit, see below. C:123 A:758 E:758 T:471,1251,2316,3273 |
| **18** | **TOI-3757b** | [0.268 (10.3%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-3757) | 760 | M0 / 3913 ! | 3171/4,5 P | — | — | **386/~143** | ? | Large scale height and two visits. Cool-host contamination check essential. A:856 T:612,3550 `near_miss.txt:133` |
| **19** | **WASP-6b** | [0.467 (5.0%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-6) | 1149 | G8 / 5438 A | 5924/16 P | — | — | **236/~119** | ? | Valuable WASP-39 temperature match. [Known modest activity and haze](https://academic.oup.com/mnras/article/447/1/463/989512), inspect blue saturation. C:768 A:674 T:84 |
| **20** | **★ TOI-1130b** | 0.0623 (1.3%) | 831 | K6 / 4360 ! | 3385/2 H | pub 3385/4 | — | **41/26** | OK | Small signal but outstanding mass and published spectrum. [Barat confirms the actual transit dates](https://arxiv.org/html/2605.02036v1). C:436 M:10 A:760 T:4099,2959 S:105 |
| **21** | **★ WASP-127b** | 0.180 (11.1%) | 1422 | G5 / 5620 ? | 2437/1 H | raw 1201/6 | X 9101/1 May 7 | **428/254** | OK | **Reserve.** Approximately 10% of flux captured in slit. Stable pointing, poor precision. C:683 M:14 A:712 T:1725,1135 N:1315 [Fu](https://arxiv.org/html/2501.02081v1) |
| **22** | **HAT-P-11b** | [0.0787 (6.1%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-11) | 805 | K4 / 4653 A | 4105/1,2 H | raw 5924/1 | raw 2950/3 | **55/~20** | ? | Two bright visits, strong activity concern. SOSS group-3 saturation anticipated in [proposal](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/5924/). C:23 A:907 T:32,3837,1101,2500 P:174 |
| **23** | **TOI-3714b** | [0.700 (4.3%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-3714) | 763 | M1 / 3660 ! | 3171/13,14,15 P | — | — | **185/~109** | ? | Good mass, three visits. Check visit-to-visit stellar effects. A:826 T:372,1593,192 |
| **24** | **TOI-4010c** | [0.0639 (10.4%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4010) | 905 | K3 / 4960 ! | 5894/2 P | — | — | **130/~106** | ? | One correct visit. [Proposal](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/5894/) predicts blue saturation. /1=b, /3=d. C:567 A:859 E:859–861 T:1275 |
| **25** | **HATS-75b** | [0.491 (7.9%)](https://exoplanetarchive.ipac.caltech.edu/overview/HATS-75) | 773 | M0 / 3790 A | 3171/9,10,19 P | — | — | **136/~142** | caution | [Paper](https://arxiv.org/html/2604.07268v1) favors stellar interpretation physically, statistical evidence favors haze. No clear ≥3σ spot preference. Weak leverage. A:813 T:812,338,819 |
| **26** | **★ NGTS-2b** | **0.740 (16.9%)** | 1649 | F5 / 6478 ? | 3838/3 H | raw 5924/5 | — | **133/55** | OK | **STOP.** Mass ±0.12–0.13 MJ, only one measured solution. Restore with better RV mass. C:398 M:15 A:648 T:679 `runs/survey/ngts2b_all.yaml:34` |
| 27 | HAT-P-65b | [0.554 (16.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-65) | 1824 | G1 / 5872 ? | 3969/4,6 P | — | — | 212/~113 | ? | Slightly hot and imprecise mass, despite two visits. C:70 A:709 |
| 28 | TOI-2031 Ab | [0.800 (28.8%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-2031) | 1357 | F5 / 6490 ? | 9025/4 H | — | — | 96/~60 | ? | Poor fixed-mass candidate. C:482 A:848 |
| 29 | HATS-6b | [0.319 (21.9%)](https://exoplanetarchive.ipac.caltech.edu/overview/HATS-6) | 713 | M1 / 3724 A | 3171/6,7 P | — | — | 292/~143 | strong concern | Poor mass. Strong contamination-model evidence with physically problematic spot temperatures. A:687 T:1025,9 D/hats6.txt:1988–2002,2154–2187 |
| 30 | WASP-107b | 0.104 (3.8%) | 734 | K6 / 4425 A | 1185/8 32, /9 44, 1224/3 H | pub | pub 1280/1 | 572/— | **FAIL 5.2σ** | Exceptional potential signal. Exclude under the common spot rule. C:671 M:3 A:722 L:176–178 S:96–97 |
| 31 | WASP-52b | [0.460 (4.3%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-52) | 1301 | K2 / 5000 A | 3969/3 H | pub 1201/501 | — | 397/~94 | **FAIL 3.8σ** | Both G395H reductions meet threshold, SOSS 3.6σ. PRISM eclipse. C:762 A:678 L:167–171 D/wasp52_g395h.txt:754–755 |
| 32 | HAT-P-18b | [0.1747 (3.0%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-18) | 847 | K3 / 4870 A | 5844/1 M | pub 2734/1 | raw 5844/2 | 351/~82 | **FAIL 5.8σ** | Explicit unocculted-spot detection on SOSS. C:28 A:656 L:174–175 T:2654 |
| 33 | TOI-5205b | [1.080 (5.6%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-5205) | 733 | M4 / 3430 A | 3171/16,17,18 P | — | — | 204/~128 | **FAIL** | Atmosphere plus haze without stellar contamination disfavored at 20σ. A:866 T:340,923,1116 D/toi5205.txt:1779–1845 |
| 34 | WASP-17b | 0.486 (6.6%) | 1737 | F4 / 6550 ? | 1353/3 H | pub | pub 1353/5, X 8309/3 Aug 1 | 450/— | — | **H⁻ detected at 5.1σ.** /4 is eclipse. C:715 M:5 R:17 A:668 L:202 T:1157 |
| 35 | TrES-4b | 0.498 (6.5% formal) | 1798 | F8 / 6200 L | 3838/1 H | — | — | 234/— | OK | Mass solutions 0.498–0.92 MJ. Unacceptable fixed-gravity ambiguity. Older Teq 1826 K. C:663 M:18 R:12 A:665 P:51–52 N:1554–55 |
| 36 | WASP-25b | [0.564 (4.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-25) | 1197 | G4 / 5697 ? | X 9025/1 H May 29 | — | — | 217/— | ? | Attractive future addition. C:742 A:671 T:934 |
| 37 | HATS-48 Ab | [0.243 (10.7%)](https://exoplanetarchive.ipac.caltech.edu/overview/HATS-48) | 955 | K4 / 4546 ! | X 11779/12 P Aug 13 | — | — | 168/— | ? | Promising cool Saturn, await release. C:104 A:757 T:2246 |
| 38 | HAT-P-17b | [0.580 (3.3%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-17) | 778 | K0 / 5246 ? | X 9942/1 H Oct 2 | — | — | 88/— | ? | Good future cool-Jupiter control. C:27 A:655 T:1043 |
| 39 | HAT-P-13b | [0.851 (4.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-13) | 1647 | G4 / 5653 ? | X 8233/2 M Mar 29 | X Mar 14 | — | 55/— | ? | Future broad coverage, small signal. C:25 A:653 T:2552,2234 |
| 40 | TOI-677b | [1.234 (6.8%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-677) | 1064 | F7 / 6295 ? | X 9025/5,6 H Mar 21, May 18 | — | — | 36/— | ? | High-gravity endpoint, weak transmission. C:639 A:762 T:3844,36 |
| 41 | WASP-193b | [0.112 (28%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-193) | 1248 | F9 / 6080 ? | X 9101/3 M Apr 24 | — | X 9101/2 Feb 16 | 743/— | ? | Magnificent scale height, inadequate gravity precision. C:732 A:876 T:2320,703 |
| 42 | KOI-94d | [0.334 (10.5% formal)](https://exoplanetarchive.ipac.caltech.edu/overview/KOI-94) | 896 | F8 / 6182 ? | X 10674/5 P Sep 27 | — | — | 50/— | ? | Discrepant masses. /1–4 target c per [STScI](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html). C:211 A:869 T:2627 |
| 43 | TOI-674b | [0.0743 (14%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-674) | 695 | M3 / 3514 ! | X 9095/3 M May 12 | X May 10 | X Jan 8, Jun 4,14,30 | 233/— | ? | Just cool, exclusive suite. A:800 T:83,2146,86,3070,3199,2609 |
| 44 | TOI-5293 Ab | [0.540 (13%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-5293%20A) | 675 | M2 / 3586 ! | 3171/11,20 P | — | — | 235/— | ? | Below adopted temperature floor. A:868 T:126,546 `near_miss.txt:147` |
| 45 | TOI-1130c | [1.057 (1%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-1130) | 654 | K6 / 4360 ! | 3385/1 H | raw 3385/3 | — | 85/— | ? | Cooler outer giant. Keep separate from b. A:761 T:462,1108 [Program](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/3385/) |
| 46 | TOI-4010d | [0.120 (8.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4010) | 648 | K3 / 4960 ! | 5894/3 P | — | — | 56/— | ? | Too cool. A:860 T:951 |
| 47 | GJ 3470b | 0.0437 (10.8%) | 681 | M1.5 / 3600 ! | 1185/16 32, /17 44, 4536/1 H | — | — | 151/— | OK | Below mass and temperature floors despite sulfur detection. A:675 T:507,434,1243 L:315–349 |
| 48 | HIP 67522b | [0.0434 (7% formal)](https://exoplanetarchive.ipac.caltech.edu/overview/HIP67522%20b) | 1175 | G5 / 5675 A | 2498/1 H | — | — | 430/— | ! | Young, disputed mass below cutoff. A:773 E:773 T:958 N:1553 |
| 49 | V1298 Tau b | [0.0412 (40%)](https://exoplanetarchive.ipac.caltech.edu/overview/V1298%20Tau) | 688 | K2 / 4970 A | 2149/2 H | X Sep 8 | — | 242/— | ! | Young, low and poorly determined mass. A:739 T:3500,741 `near_miss.txt:214` |
| 50 | TOI-4010b | [0.0346 (12%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4010) | 1440 | K3 / 4960 ! | 5894/1 P | — | — | 50/— | ? | Below mass floor. A:861 T:571 |
| 51 | DS Tuc Ab | **<1.30** | 851 | G6 / 5428 A | 6670/1 H | — | — | >4/— | ! | Archive mass is an upper limit. C:19 A:740 P:180 |
| 52 | HIP 67522c | [<0.069](https://exoplanetarchive.ipac.caltech.edu/overview/HIP67522%20b) | 917 | G5 / 5675 A | — | — | — | >106/— | ! | 2498/1 observes b. Mass limit also fails. C:143 A:891 E:773,891 |
| 53 | WASP-47b | [1.177 (4.4%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-47) | 1263 | G8 / 5565 ? | — | — | — | 52/— | ? | 3615/1,2 are eclipses of e per [STScI](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html). C:758 A:676 |
| 54 | HD 149026b | [0.380 (16%)](https://exoplanetarchive.ipac.caltech.edu/overview/HD%20149026) | 1676 | G0 / 6179 ? | — | — | — | 38/— | ? | Both 1274 grism visits are eclipses. C:129 A:661 |
| 55 | TOI-824b | [0.0581 (10%)](https://www.astro.keele.ac.uk/jkt/tepcat/planets/TOI-824.html) | 1254 | K4 / 4600 ! | — | — | — | 34/— | ? | 4102/1,2 are eclipses. C:646 A:778 |
| 56 | GJ 436b | [0.070 (10%)](https://exoplanetarchive.ipac.caltech.edu/overview/GJ-436) | 684 | M2 / 3586 ! | — | — | — | 104/— | ? | 1185 and 1177 observations are eclipses. A:651 T:918,665,2427,476 |
| 57 | TOI-849b | [0.132 (6%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-849) | 1933 | K0 / 5257 ? | — | — | — | 23/— | ? | Too hot. 5967 visits target eclipses. C:648 A:769 |
| 58 | LTT 9779b | [0.0923 (2.7%)](https://exoplanetarchive.ipac.caltech.edu/overview/LTT-9779) | 1955 | G8 / 5443 ? | 3231/1 H phase curve | phase curve | — | 75/— | ? | Too hot regardless of transit extraction. C:390 A:777 T:294,2656 |
| 59 | KELT-7b | [1.39 (16%)](https://exoplanetarchive.ipac.caltech.edu/overview/KELT-7) | 2041 | F2 / 6768 ! | 3838/2 H | pub | — | 78/— | concern | Too hot, TiO and SOSS nonlinearity. A:688 T:253,2178 D/ahrer26.txt:2684–2700 |
| 60 | WASP-19b | [1.154 (7%)](https://exo.mast.stsci.edu/exomast_planet.html?planet=WASP-19b) | 2113 | G8 / 5616 ! | 5924/12 P | — | — | 219/— | ? | Too hot. A:670 T:563 |
| 61 | WASP-76b | [0.894 (1.8%)](https://www.astro.keele.ac.uk/jkt/tepcat/planets/WASP-076.html) | 2216 | F7 / 6329 ? | 5268/1 H phase curve | raw | raw 6045/1 | 219/— | ? | Too hot, H⁻ risk. A:695 T:4255,631,2577 |
| 62 | WASP-121b | [1.170 (3.7%)](https://www.astro.keele.ac.uk/jkt/tepcat/planets/WASP-121.html) | 2409 | F6 / 6628 ? | 1729/1 H phase curve | phase curve | — | 218/— | ? | Ultra-hot. A:701 T:3897,2826 |
| 63 | WASP-103b | [1.49 (6%)](https://www.astro.keele.ac.uk/jkt/pubs/2014A%2BA...562L...3G.pdf) | 2504 | F8 / 6110 ? | 5022/1 P phase curve | — | — | 124/— | ? | Ultra-hot. A:681 T:402 |
| 64 | WASP-12b | [1.47 (5%)](https://exo.mast.stsci.edu/exomast_planet.html?planet=WASP-12b) | 2558 | F9 / 6265 ? | 5924/13 P | — | — | 198/— | ? | Ultra-hot. A:666 T:608 |
| 65 | WASP-43b | [1.78 (5.6%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-43) | 1411 | K7 / 4400 ! | 1224/2 H phase curve | — | phase curve | 76/— | ? | Over mass ceiling. C:754 A:673 T:655 |
| 66 | WASP-77Ab | [1.665 (0.03% formal)](https://exoplanet.ipac.caltech.edu/overview/WASP-77%20A) | 1695 | G8 / 5617 ? | — | — | — | 93/— | ? | Too massive. 1274/10 eclipse. C:781 A:679 |
| 67 | NGTS-10b | [2.16 (4.6%)](https://exoplanetarchive.ipac.caltech.edu/overview/NGTS-10) | 1508 | K5 / 4567 ! | 2158/1 P phase curve | — | — | 116/— | ? | Too massive. A:759 T:307 |
| 68 | HAT-P-14b | [3.44 (18%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-14) | 1564 | F5 / 6600 ? | 1118/5 H, 1442/1 32 | pub | — | 17/— | ? | Too massive across published solutions. A:654 T:3191,2186,1502 N:1548 |
| 69 | WASP-178b | [1.66 (7%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-178) | 2472 | A2 / 9360 ? | 2055/1 H | — | — | 135/— | ? | Too hot and massive. A:747 T:1806 |
| 70 | KELT-20b | [<3.382](https://exoplanetarchive.ipac.caltech.edu/overview/KELT-20) | 2264 | A3 / 8720 ? | — | — | — | >62/— | ? | Too hot, mass limit, eclipse. A:726 T:2602 |
| 71 | TOI-1420b | [0.079 (15.1%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-1420) | 958 | G8 / 5510 ? | plan 9709/1 H | — | — | 727/— | ? | Outstanding future prospect if mass improves. C:456 A:841 |
| 72 | WASP-20b | [0.311 (5.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-20) | 1363 | G0 / 5940 ? | plan 9709/12 H | — | — | 319/— | ? | High-priority future target. C:737 A:686 |
| 73 | TOI-1173b | [0.089 (3.7%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-1173%20b) | 945 | G9 / 5350 ? | plan 9709/3 H | — | — | 250/— | ? | Strong prospective low-mass target. C:438 A:839 |
| 74 | WASP-139b | [0.117 (14.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-139) | 906 | K0 / 5310 ? | plan 11779/1 M | — | — | 265/— | ? | Good forecast, borderline mass. C:693 A:711 |
| 75 | KELT-11b | [0.205 (8.3%)](https://www.astro.keele.ac.uk/jkt/tepcat/planets/KELT-11.html) | 1703 | G8 / 5375 ? | plan 9709/16 H | — | — | 121/— | ? | Future hot low-gravity comparison. C:199 A:720 |
| 76 | TOI-2374b | [0.194 (7.5%)](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-2374) | 927 | K2 / 5002 ! | plan 11779/6 M | — | — | 120/— | ? | Await observation. C:503 A:851 |
| 77 | TOI-181b | [0.145 (11%)](https://api.openexoplanetcatalogue.com/planet/TOI-181%20b/) | 895 | K2 / 4994 ! | plan 11779/4 M | — | — | 121/— | ? | Await observation. C:472 A:828 |
| 78 | K2-232b | [0.427 (8.8%)](https://exoplanetarchive.ipac.caltech.edu/overview/K2-232%20b) | 1016 | F9 / 6100 ? | plan 9025/2 H | — | — | 77/— | ? | Await observation. C:160 A:729 |
| 79 | WASP-84b | [0.692 (8.4%)](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-84) | 800 | K0 / 5280 ? | plan 9025/3 H | — | — | 73/— | ? | Await observation. C:786 A:685 |
| 80 | WASP-148b | [0.287 (6.6%)](https://exoplanetarchive.ipac.caltech.edu/overview/wasp-148) | 893 | G8 / 5555 ? | plan 9942/7 H | — | — | 69/— | ? | Await observation. C:698 A:767 |
| 81 | K2-287b | [0.315 (8.6%)](https://exoplanetarchive.ipac.caltech.edu/overview/K2-287) | 824 | G3 / 5695 ? | plan 9942/6 H | — | — | 59/— | ? | Await observation. C:170 A:732 |
| 82 | HAT-P-32b | [0.680 (15.4%)](https://exoplanetarchive.ipac.caltech.edu/overview/HAT-P-32) | 1836 | G0 / 6001 ? | plan 10786/6 M | — | X 7849/6 Feb 3 | 479/— | ? | Above temperature and precision cuts. C:38 A:660 T:2587 |
| 83 | KELT-4Ab | [0.902 (6.6%)](https://exoplanetarchive.ipac.caltech.edu/overview/KELT-4) | 1823 | F8 / 6206 ? | plan 9709/15 H | — | — | 165/— | ? | Too hot, unobserved. C:206 A:696 |
| 84 | IRAS 04125+2902b | 0.254 estimated | 854 | K7 / 4080 ! | plan 8597/2 M | — | — | 60/— | ? | Mass-radius estimate, young host. C:146 A:890 |
| 85 | TOI-6109b | 0.0664 estimated | 1126 | G5 / 5660 ? | plan 10047/2 H | plan | — | 57/— | ? | Mass-radius estimate. C:624 A:880 |
| 86 | TOI-6109c | 0.0655 estimated | 983 | G5 / 5660 ? | plan 10047/4 H | plan | — | 49/— | ? | Mass-radius estimate. C:625 A:874 |
| 87 | TOI-1670b | [<0.130](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-1670) | 1062 | F8 / 6170 ? | — | — | — | >1/— | ? | Mass limit. Planned 7982/6 targets c per [STScI](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html). C:465 A:822 |

## Decisions that matter before launch

**[V/I] The archive phase classification needs three corrections.** Its ±0.1 orbital-phase criterion (`sample_check/build.py:19-28`) is too permissive for some systems and misses large timing variations.

- **TOI-1130b stays.** Its paper explicitly identifies 20 and 24 August 2024 as consecutive b transits. The catalog's eclipse label is incorrect. The giant c has its own visits and is outside the temperature range.
- **HATS-72b stays on PRISM.** G395M ends at MJD 60263.295, whereas predicted ingress is 60263.484, about 4.5 hours later. I would withhold that visit until the light curve establishes otherwise. PRISM covers the expected transit.
- **Kepler-12b's public LRS /2 is insufficient.** Its 3.46-hour recorded span ends before predicted ingress, and the transit itself lasts 4.70 hours. Wait for the two longer observations.

**[V] The inventory is a download list, not a transit list.** In particular, `mast_inventory/inventory.md:7-14,24-35` includes secondary eclipses. The builder also lists both HD 189733b eclipses among its intended reductions (`scratch/survey_build/planets.py:66-68`). Exclude those products from transmission.

**[I] Selection bias.** Freeze the sample before looking at retrieved sulfur significance. Retain upper limits and unconstrained results. The ranking prioritizes expected information, measured gravity, wavelength coverage and population coverage. It does not require sulfur detection. The proposed mass threshold removes one of the few aligned F-star controls, NGTS-2b (`obliquity/obliquity.csv:17`), making a better RV mass particularly worthwhile.

**Limitations.** Raw visit availability is verified against the supplied December 10 snapshot. I have not inspected pixel-level data or independently repeated every published retrieval. `?` spot entries require completion of the paper check specified in `survey_prelaunch_handoff.md:13-17,65`. Forecast errors could change substantially after reduction. No files were edited.

## Final sample

**Recommended 20, in order**

WASP-39b, WASP-94Ab, **WASP-69b**, HD 209458b, HAT-P-26b, HD 189733b, **HAT-P-1b**, **WASP-80b**, HAT-P-12b, **WASP-131b**, WASP-15b, **WASP-63b**, HAT-P-30b, WASP-166b, WASP-96b, Kepler-12b, **HATS-72b**, **TOI-3757b**, **WASP-6b**, TOI-1130b.

Bold names are additions.

**Next five reserves**

1. WASP-127b
2. HAT-P-11b
3. TOI-3714b
4. TOI-4010c
5. HATS-75b

**MIRI data to request or wait for**

- **Use existing published spectra** for WASP-39b, HAT-P-12b and HD 209458b, explicitly documenting the latter's partial transit.
- **Request published numerical spectra now**, in priority order, for WASP-80b 1177/1, HAT-P-26b 1177/6, WASP-69b 3712/2, HAT-P-1b 2950/1 and HD 189733b 2001/1. Also investigate HAT-P-12b 6219/1 and reserve HAT-P-11b 2950/3. Public raw files alone do not satisfy the LRS rule.
- **Wait for release and subsequent publication** of WASP-127b on May 7, HATS-72b on June 3, Kepler-12b on June 13 and July 29, and HD 189733b's phase curve on October 4, all in **2027**. Do not delay the initial survey for these.