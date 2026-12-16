"""Write obliquity.csv: the best published stellar obliquity of each sample planet, with its sources and notes.

The measurements are typed in below, one `add` call per planet; the script checks that each row has every column.
"""

import csv

O = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/obliquity/obliquity.csv"
cols = [
    "planet",
    "in_19_list",
    "lambda_best_deg",
    "lambda_err_plus",
    "lambda_err_minus",
    "psi_deg_published",
    "method",
    "reference_best",
    "other_measurements",
    "host_teff_K",
    "teff_source",
    "above_kraft_6100K",
    "class",
    "notes",
]
R = []


def add(*a):
    """Append one planet row; the values follow the order of `cols`."""
    R.append(a)


add(
    "WASP-39b",
    "yes",
    0,
    11,
    11,
    "none found",
    "RM (HARPS-N)",
    "Mancini 2018, arXiv:1802.03859",
    "none found",
    "5485",
    "NASA pscomppars (Albrecht 2022 table: 5485)",
    "no",
    "aligned",
    "Only one measurement and a wide error. Aligned by the rule but weak (|lambda|+1sigma = 11 deg).",
)
add(
    "WASP-107b",
    "yes",
    -158.0,
    15.2,
    18.5,
    "103.5 +1.7/-1.8 (Bourrier 2023); 109.81 +28.17/-13.64 (Rubenzahl 2021)",
    "RM Revolutions / Doppler-shadow (HARPS, CARMENES)",
    "Bourrier 2023, arXiv:2301.07727",
    "Rubenzahl 2021 RM Keck |lambda|=118 +38/-19 arXiv:2101.09371; Dai & Winn 2017 starspot crossings, obliquity "
    "40-140 deg arXiv:1702.04734",
    "4425",
    "NASA pscomppars; Bourrier 2023",
    "no",
    "misaligned",
    "Retrograde/polar. All three methods agree on high obliquity. Cool host; low-mass Neptune-size planet, so not a "
    "classic hot Jupiter.",
)
add(
    "HAT-P-12b",
    "yes",
    -54,
    41,
    13,
    "none found",
    "RM (HARPS-N)",
    "Mancini 2018, arXiv:1802.03859",
    "none found",
    "4650",
    "NASA pscomppars (Albrecht 2022 table: 4665)",
    "no",
    "ambiguous",
    "Error band -80 to +28 deg at 2 sigma includes 20 deg. Prograde/retrograde and aligned/polar not separated.",
)
add(
    "WASP-17b",
    "yes",
    -148.5,
    5.1,
    4.2,
    "none found",
    "RM (HARPS)",
    "Triaud 2010, arXiv:1008.2353",
    "Bayliss 2010 lambda=167.4+/-11.2 (MIKE) arXiv:1009.5061; Anderson 2010 preliminary lambda~-150 arXiv:0908.1553",
    "6550",
    "NASA pscomppars (Albrecht 2022 table: 6550)",
    "yes",
    "misaligned",
    "Retrograde in all three. Bayliss 2010 states its lambda differs from the earlier published value by 45 +/-13 "
    "deg; Triaud beta=+148.5 is lambda=-148.5 in the NASA/Albrecht convention, 44 deg from Bayliss +167.4 if signs "
    "are taken as printed. Errors on Triaud values are given for beta; they swap when written as lambda (Ahrer 2026 "
    "prints -148.5 +4.2/-5.4). Only the retrograde sense is firm.",
)
add(
    "HD 209458b",
    "yes",
    1.58,
    0.08,
    0.08,
    "28.2 +9.7/-13.5 (Albrecht 2022 table; derived from stellar rotation; not checked in primary)",
    "RM, reloaded RM (ESPRESSO)",
    "Casasayas-Barris 2021, arXiv:2101.04094",
    "Santos 2020 0.6+/-0.4 arXiv:2011.03746; Albrecht 2012 -5+/-7 (as quoted in Santos 2020); Winn 2005 -4.4+/-1.4 "
    "arXiv:astro-ph/0504555",
    "6091",
    "NASA pscomppars (Albrecht 2022 table: 6117)",
    "borderline (6091-6117 K, within 1 sigma of 6100)",
    "aligned",
    "All lambda values within 5 deg of 0. Teff sits on the Kraft break.",
)
add(
    "WASP-96b",
    "yes",
    "none found",
    "",
    "",
    "none found",
    "none found",
    "none found",
    "Searched NASA Exoplanet Archive, arXiv API, web. Southworth TEPCat page was unreachable (connection refused).",
    "5540",
    "NASA pscomppars",
    "no",
    "none",
    "No RM or tomography measurement found. A 2025 JWST reanalysis (arXiv:2511.16771) infers disc migration from "
    "composition, not from obliquity.",
)
add(
    "WASP-166b",
    "yes",
    -0.7,
    1.6,
    1.6,
    "<22 deg (1 sigma), <56.2 deg (3 sigma) (Bourrier 2023); Albrecht 2022 table: 10.1 +16.7/-5.9",
    "RM Revolutions (HARPS); reloaded RM (ESPRESSO)",
    "Bourrier 2023, arXiv:2301.07727",
    "Hellier 2019 lambda=3+/-5 arXiv:1811.05292; Doyle 2022 lambda=-15.52 +2.85/-2.76 arXiv:2207.10127",
    "6050",
    "NASA pscomppars; Hellier 2019",
    "no (6050 +/- 50 K, about 1 sigma below)",
    "aligned",
    "Three values, all |lambda|<20 deg. Doyle differs from Bourrier by about 4.6 sigma (my arithmetic from the quoted "
    "errors) but is still aligned. Super-Neptune.",
)
add(
    "WASP-94Ab",
    "yes",
    123.0,
    3.0,
    3.0,
    "116.6 +9.9/-9.1 (Albrecht 2022 table; not checked in primary)",
    "RM (HARPS)",
    "Ahrer 2024, arXiv:2404.06550",
    "Neveu-VanMalle 2014 lambda=151 +16/-23 (CORALIE/HARPS) arXiv:1409.7566",
    "6170",
    "NASA pscomppars (Albrecht 2022 table: 6170)",
    "yes",
    "misaligned",
    "Retrograde in both. Member of BOWIE-ALIGN-type sample (misaligned).",
)
add(
    "TOI-1130b",
    "yes (name issue)",
    "none found",
    "",
    "",
    "none found",
    "none found",
    "none found",
    "TOI-1130 b is the inner Neptune-size planet; the giant planet is TOI-1130 c (8.35 d). Obliquity exists only for "
    "c: lambda=4 +5/-6 (RM ESPRESSO), Knudstrup 2024, arXiv:2408.09793. Verified in the paper text.",
    "4360",
    "NASA pscomppars (Knudstrup 2024: 4250+/-67)",
    "no",
    "none (b); aligned (c)",
    "Counted as aligned in the 19-planet tally on the assumption that the giant planet c is meant. Check the intended "
    "planet. If b is meant, count it as none.",
)
add(
    "Kepler-12b",
    "yes",
    "none found",
    "",
    "",
    "none found",
    "none found",
    "none found",
    "NASA Exoplanet Archive pl_projobliq is empty. Do not confuse with KOI-12b = Kepler-448b (Bourrier 2015, "
    "lambda=12.6 +3.0/-2.9, arXiv:1504.04130); verified via NASA keplernames table that Kepler-12b = KOI-20.",
    "5947",
    "NASA pscomppars",
    "no",
    "none",
    "No RM or tomography paper found.",
)
add(
    "HD 189733b",
    "yes",
    -0.4,
    0.2,
    0.2,
    "7 +12/-4 (Cegla 2016); Albrecht 2022 table 2.3 +13.5/-1.6",
    "reloaded RM (HARPS)",
    "Cegla 2016, arXiv:1602.00322",
    "Winn 2006 -1.4+/-1.1 arXiv:astro-ph/0609506; Triaud 2009 0.85 +0.32/-0.28 arXiv:0907.2956; Collier Cameron 2010 "
    "Doppler tomography about -0.4+/-0.24 arXiv:0911.5361",
    "5052",
    "NASA pscomppars (Albrecht 2022 table: 5050)",
    "no",
    "aligned",
    "Consistent. Wide stellar companion exists (Kirk 2026 cites Bakos 2006).",
)
add(
    "WASP-80b",
    "yes",
    -14,
    15,
    14,
    "none found",
    "RM (HARPS)",
    "Triaud 2015, arXiv:1503.08152",
    "Triaud 2013 two solutions beta=+/-75+/-4 deg arXiv:1303.0254 (superseded by the same author in 2015 after a "
    "vsini prior was reconsidered)",
    "4143",
    "NASA pscomppars (Albrecht 2022 table: 4145)",
    "no",
    "aligned",
    "Weak: |lambda|+1sigma = 29 deg. 2013 and 2015 results disagree; 2015 is adopted by NASA and Albrecht 2022. Class "
    "could be ambiguous under a stricter rule.",
)
add(
    "HAT-P-26b",
    "yes",
    18,
    49,
    49,
    "none found",
    "RM (HARPS-N)",
    "Mancini 2022, arXiv:2205.10549",
    "none found",
    "5079",
    "NASA pscomppars",
    "no",
    "ambiguous",
    "Authors say prograde favoured but lambda unconstrained. Neptune-mass planet.",
)
add(
    "WASP-127b",
    "yes",
    -128.41,
    5.60,
    5.60,
    "none found",
    "reloaded RM (ESPRESSO); chromatic RM / CaRM (HARPS)",
    "Allart 2020, arXiv:2010.15143",
    "Cristo 2022 lambda=-150.6 +8.1/-8.7 arXiv:2201.06531 (TEPCat value quoted by Kirk 2026 is 150.6+/-8.7)",
    "5620",
    "NASA pscomppars (Albrecht 2022 table: 5750)",
    "no",
    "misaligned",
    "Retrograde in both; two values differ by 22 deg. Sub-Saturn mass, old cool host.",
)
add(
    "HAT-P-1b",
    "yes",
    3.7,
    2.1,
    2.1,
    "none found",
    "RM (HIRES)",
    "Johnson 2008, arXiv:0806.1734",
    "none found",
    "5980",
    "NASA pscomppars (Albrecht 2022 table: 5975)",
    "no",
    "aligned",
    "Single measurement.",
)
add(
    "NGTS-2b",
    "yes",
    -11,
    5,
    5,
    "none found",
    "Doppler tomography and RM (HARPS)",
    "Anderson 2018, arXiv:1809.07709",
    "Same paper: RM lambda=-19+/-6 deg; Albrecht 2022 table lists 11.3+/-4.8. NGTS-2b is also WASP-179b.",
    "6478",
    "NASA pscomppars (Raynard 2018: 6478 +94/-89)",
    "yes",
    "aligned",
    "RM value -19+/-6 is on the edge of the 20 deg rule; tomography -11+/-5 is comfortably inside. Aligned around a "
    "hot host.",
)
add(
    "HAT-P-30b",
    "yes",
    70.49,
    2.86,
    2.77,
    "none found",
    "reloaded RM (ESPRESSO)",
    "Cegla 2023, arXiv:2304.11022 (solid-body + white-noise model, the authors' preferred model; plain solid-body row "
    "gives 70.19 +2.54/-2.46)",
    "Johnson 2011 lambda=73.5+/-9.0 arXiv:1103.3825",
    "6304",
    "NASA pscomppars (Johnson 2011: 6304+/-88)",
    "yes",
    "misaligned",
    "Prograde, highly oblique (not polar or retrograde). The two measurements agree.",
)
add(
    "WASP-15b",
    "yes",
    -139.6,
    5.2,
    4.3,
    "none found",
    "RM (HARPS)",
    "Triaud 2010, arXiv:1008.2353",
    "none found",
    "6300",
    "NASA pscomppars (Albrecht 2022 table: 6573)",
    "yes",
    "misaligned",
    "Retrograde. Error pair is for beta; as lambda it swaps (Ahrer 2026 prints -139.6 +4.3/-5.2). Teff differs by 270 "
    "K between sources; above the Kraft break either way.",
)
add(
    "TrES-4b",
    "yes",
    6.3,
    4.7,
    4.7,
    "none found",
    "RM (Subaru HDS)",
    "Narita 2010, arXiv:1003.2268",
    "none found",
    "6200",
    "NASA pscomppars (Albrecht 2022 table: 6295)",
    "yes",
    "aligned",
    "Single measurement. Aligned around a hot host.",
)
add(
    "WASP-52b",
    "no (separate)",
    0.60,
    0.93,
    0.94,
    "20 +/-50 (Mancini 2017, starspot crossings; very uncertain)",
    "reloaded RM (ESPRESSO)",
    "Cegla 2023, arXiv:2304.11022 (solid-body + white-noise model, the authors' preferred model; plain solid-body row "
    "gives 0.64+/-0.62)",
    "Chen 2020 RM 1.1+/-1.1 arXiv:2002.08379; Mancini 2017 starspot crossing 3.8+/-8.4 arXiv:1608.02001; Hebrard 2013 "
    "RM 24 +17/-9 arXiv:1211.0810",
    "5000",
    "NASA pscomppars (Hebrard 2013: 5000+/-100)",
    "no",
    "aligned",
    "Hebrard 2013 is the outlier (24 +17/-9, about 1.5 sigma from 0); the three later measurements agree on alignment.",
)
with open(O, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    for r in R:
        assert len(r) == len(cols), (r[0], len(r))
        w.writerow(r)
print(len(R))
