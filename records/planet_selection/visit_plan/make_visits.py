"""Write visits.csv: every JWST visit the survey reduces in house outside NIRSpec G395 of the 13, plus every
public transit visit of the two sulfur-rule planets (WASP-107b, GJ 3470b), with the proof that each is a transit
of the named planet, its raw files, its published reference spectrum and the paper values a reduction needs.

Run from anywhere with the Eureka! Python (astroquery, astropy): `python -E -s make_visits.py` (metadata only, no
data product is downloaded; MAST takes a few minutes). Rerunnable: the MAST columns are queried each run.

Sources:
- MAST (JWST mission table, CAOM products): exposures, integrations, optical elements, uncal files and sizes.
  The query helpers and the transit test are those of `records/planet_selection/new_mode_visits/query.py`.
- Ephemeris, system and stellar numbers: `records/planet_parameters/reduction_params.csv` (the values of the G395
  targets in code/reduction_pipeline/targets.toml); WASP-107 b and GJ 3470 b from the Archive pscomppars download
  `records/planet_parameters/downloads/nasa/all.csv`. TOI-1130 b uses its measured mid-transit time (TTVs).
- Paper values (PAPER below): read by hand from the saved texts in records/planet_papers/pdf/ and
  records/reduction_recipe_notes/downloads/; each entry names its paper and section.
"""

import csv
import datetime
import importlib.util
import pathlib

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import ascii as asc
from astroquery.mast import Observations

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
RAW = "data/published_spectra/raw/"
PARAMS = REPO / "records/planet_parameters/reduction_params.csv"
ARCHIVE = REPO / "records/planet_parameters/downloads/nasa/all.csv"
QUERY = HERE.parent / "new_mode_visits/query.py"
BJD_MINUS_MJD = 2400000.5
GB = 1e9
S_PER_DAY = 86400.0
H_PER_DAY = 24.0

_spec = importlib.util.spec_from_file_location("new_mode_query", QUERY)
nmq = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nmq)  # helpers only: query.py runs nothing at import

# (planet as in the parameter tables, mode, program, observation, optical element that selects the science
# exposure in MAST `opticalElements`, primary detectors in the uncal file names)
VISITS = [
    ("WASP-39 b", "F322W2", "1366", 2, "F322W2;GRISMR", ["nrcalong"]),
    ("HD 209458 b", "F322W2", "1274", 2, "F322W2;GRISMR", ["nrcalong"]),
    ("HD 209458 b", "F444W", "1274", 3, "F444W;GRISMR", ["nrcalong"]),
    ("HD 189733 b", "F322W2", "1633", 4, "F322W2;GRISMR", ["nrcalong"]),
    ("HD 189733 b", "F444W", "1633", 5, "F444W;GRISMR", ["nrcalong"]),
    ("WASP-80 b", "F322W2", "1185", 2, "F322W2;GRISMR", ["nrcalong"]),
    ("WASP-80 b", "F444W", "1185", 103, "F444W;GRISMR", ["nrcalong"]),
    ("WASP-39 b", "MIRI_LRS", "2783", 1, "P750L", ["mirimage"]),
    ("HD 209458 b", "MIRI_LRS", "2667", 51, "P750L", ["mirimage"]),
    ("HAT-P-12 b", "MIRI_LRS", "1281", 1, "P750L", ["mirimage"]),
    ("WASP-80 b", "MIRI_LRS", "1177", 1, "P750L", ["mirimage"]),
    ("WASP-39 b", "SOSS", "1366", 1, "CLEAR;GR700XD", ["nis"]),
    ("HAT-P-12 b", "SOSS", "1281", 3, "CLEAR;GR700XD", ["nis"]),
    ("WASP-166 b", "SOSS", "2062", 4, "CLEAR;GR700XD", ["nis"]),
    ("WASP-96 b", "SOSS", "2734", 2, "CLEAR;GR700XD", ["nis"]),
    ("TOI-1130 b", "SOSS", "3385", 4, "CLEAR;GR700XD", ["nis"]),
    # Sulfur-rule planets: every public JWST visit in the survey's modes (MAST cone search, 17 Dec 2026).
    ("WASP-107 b", "G395H", "1224", 3, "F290LP;G395H", ["nrs1", "nrs2"]),
    ("WASP-107 b", "G395M", "1201", 502, "F290LP;G395M", ["nrs1", "nrs2"]),
    ("WASP-107 b", "F322W2", "1185", 8, "F322W2;GRISMR", ["nrcalong"]),
    ("WASP-107 b", "F444W", "1185", 9, "F444W;GRISMR", ["nrcalong"]),
    ("WASP-107 b", "MIRI_LRS", "1280", 1, "P750L", ["mirimage"]),
    ("WASP-107 b", "SOSS", "1201", 8, "CLEAR;GR700XD", ["nis"]),
    ("GJ 3470 b", "F322W2", "1185", 16, "F322W2;GRISMR", ["nrcalong"]),
    ("GJ 3470 b", "F444W", "1185", 17, "F444W;GRISMR", ["nrcalong"]),
    ("GJ 3470 b", "G395H", "1201", 10, "F290LP;G395H", ["nrs1", "nrs2"]),
    ("GJ 3470 b", "G395H", "4536", 1, "F290LP;G395H", ["nrs1", "nrs2"]),
]

# TOI-1130 b: transit timing variations make the Archive mid-time stale; the survey's measured mid-transit of
# 3385/2 (targets.toml t0_start_bjd), carried one period to 3385/4 by the transit test.
MEASURED_T0_BJD = {"TOI-1130 b": (2460543.0656, "measured from 3385/2 (code/reduction_pipeline/targets.toml)")}

T = "table"
F = "figure only"
N = "no paper"
# Per visit "program/obs": the published reference and the paper values. Keys:
#   paper, kind (table / figure only / no paper), files {detector: path from the paper folder}, split (how one file
#   divides between detectors), columns, ref_source (why this file is this visit's), trim_int / trim_s (removed at
#   the start), trim (text), tilt (first integration, number removed) or None, tilt_note, spot_phase (start, end
#   in orbital phase about the fitted mid-transit) or None, spot_note, src (paper and section of these values).
W39_TBL = RAW + "WASP-39b/WASP_39_b_3.11466_"
W107_TBL = RAW + "WASP-107b/WASP_107_b_3.12045_"
W80_EUREKA = (
    RAW + "zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults/EurekaSpectra/"
)
TBL_COLS = "CENTRALWAVELNG (um), BANDWIDTH (um), PL_TRANDEP and PL_TRANDEPERR1/2 (%), also PL_RATROR"
PAPER = {
    "1366/2": dict(
        paper="Ahrer et al. 2023 (Nature 614, 653)",
        kind=T,
        files={"nrcalong": W39_TBL + "5040_1.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table names Ahrer et al. 2023; the table's PL_TRANMID lies in the "
        "visit. Alternative: Carter et al. 2024 F322W2 R=100 (WASP_39_b_3.11466_5502_1.tbl)",
        trim_int=0,
        trim="none stated: a linear model in time was sufficient",
        tilt=None,
        tilt_note="none: 'No impactful tilt events were noted'",
        spot_phase=None,
        spot_note="none: NGTS/TESS monitoring shows no spot crossings",
        src="records/planet_papers/pdf/ahrer23_w39nircam.txt (main text; Extended Data Fig. 2 caption)",
    ),
    "1274/2": dict(
        paper="Xue et al. 2024 (ApJL 963, L5; arXiv:2310.03245)",
        kind=T,
        files={"nrcalong": RAW + "HD209458b/HD_209458_b_3.11218_5413_50.tbl"},
        split="one table for both filters (Eureka!, 69 rows): F322W2 = rows at or below 3.82 um; the six 0.02 um rows "
        "at 3.86-3.99 um (the filter overlap, 3.90-4.00 um in the paper) cannot be assigned to one filter",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table; the only HD 209458 b F322W2 transit on MAST",
        trim_int=1176,
        trim="first 1,176 integrations (about the first hour), exponential-like ramp",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/xue24_hd209.txt (Sec. 2: 'the second observation' is F322W2, 9,473 ints)",
    ),
    "1274/3": dict(
        paper="Xue et al. 2024 (ApJL 963, L5; arXiv:2310.03245)",
        kind=T,
        files={"nrcalong": RAW + "HD209458b/HD_209458_b_3.11218_5413_50.tbl"},
        split="same table as 1274/2: F444W = rows at or above 4.02 um; the 3.86-3.99 um rows are not assigned",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table; the only HD 209458 b F444W transit on MAST",
        trim_int=990,
        trim="first 990 integrations (about the first hour), exponential-like ramp",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/xue24_hd209.txt (Sec. 2: 'the first observation' is F444W, 7,107 ints)",
    ),
    "1633/4": dict(
        paper="Fu et al. 2024 (Nature 632, 752; arXiv:2407.06163), analysis A",
        kind=T,
        files={"nrcalong": RAW + "HD189733b/HD_189733_b_3.11185_5430_1.tbl"},
        split="one table for both filters (139 rows, two interleaved grids at 3.89-4.00 um): F322W2 = the grid of "
        "BANDWIDTH 0.0196x um running from 2.4046 to 3.9986 um (rows below 3.8961 um and the 3.9004-3.9986 um rows)",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table (Fu et al. 2024; Zhang et al. 2025 not checked "
        "per visit); the only HD 189733 b F322W2 transit on MAST",
        trim_int=0,
        trim="none in analysis A (exponential ramp fitted); analysis C trims the first 30 min, "
        "analysis D the first 100 integrations",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=(-0.0005947, 0.0068871),
        spot_note="spot crossing of about 30 min, masked in the white-light fit (analysis A; analysis B quotes the "
        "phase range); analysis C uses -0.000519 to +0.00695, analysis D integrations 6500-7200. The phases are "
        "anchored here on the catalogue-predicted tc: the paper gives no fitted mid-time for this visit (its "
        "analysis B phases with the Baluev et al. 2019 ephemeris), so the offset from their anchor is not measured",
        src="scratch download of arXiv:2407.06163, saved as records/planet_papers/pdf/fu24_hd189.txt (Methods, "
        "analyses A-D)",
    ),
    "1633/5": dict(
        paper="Fu et al. 2024 (Nature 632, 752; arXiv:2407.06163), analysis A",
        kind=T,
        files={"nrcalong": RAW + "HD189733b/HD_189733_b_3.11185_5430_1.tbl"},
        split="same table as 1633/4: F444W = the grid of BANDWIDTH 0.01959 um running from 3.8961 to 4.9737 um",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table; the only HD 189733 b F444W transit on MAST",
        trim_int=0,
        trim="none in analysis A (exponential ramp fitted); C trims 30 min, D 100 integrations",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="no visible spot crossing in the F444W visit",
        src="records/planet_papers/pdf/fu24_hd189.txt",
    ),
    "1185/2": dict(
        paper="Bell et al. 2023 (Nature 623, 709; arXiv:2309.04042)",
        kind=T,
        files={"nrcalong": RAW + "WASP-80b/WASP_80_b_3.11585_5432_1.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table; the only WASP-80 b F322W2 transit on MAST",
        trim_int=0,
        trim="none for the transit (110 integrations removed from the eclipse visit only)",
        tilt=None,
        tilt_note="none: 'No mirror tilt events were evident'",
        spot_phase=None,
        spot_note="none: 'nor any starspot crossings in the transit observations'",
        src="records/planet_papers/pdf/bell23_w80.txt (Methods, Eureka! reduction and fits)",
    ),
    "1185/103": dict(
        paper="Triantafillides et al. 2026 (arXiv:2604.13168)",
        kind=T,
        files={"nrcalong": W80_EUREKA + "Bell_WASP80b_F444W_dl015_Bell_v2.dat"},
        split="",
        columns="wavelength (um), bin_width (um, half width), depth (Rp/R*)^2, error",
        ref_source="the paper's Eureka! spectrum in its control-file record Zenodo 25105532 (77 bins from 3.8975 um); "
        "the only WASP-80 b F444W transit on MAST; paper date 2023-10-06 = MAST. Its Eureka! fits use a fleck spot "
        "model. The undocumented folder zenodo_24953069 holds a Gaussian-spot F444W spectrum of the same visit",
        trim_int=75,
        trim="first 75 and last 75 integrations (Eureka! reduction, poorly fitted trends)",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="occulted spot just before egress, fitted (Gaussian from F210M; fleck in Eureka!); no times given",
        src="records/reduction_recipe_notes/downloads/2604.13168.txt (Sec. 3.2.2, 3.5)",
    ),
    "2783/1": dict(
        paper="Powell et al. 2024 (Nature 626, 979; arXiv:2407.07965), Eureka! reduction",
        kind=T,
        files={"mirimage": W39_TBL + "5352_3.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="extensive_methods.md sample table; the paper's fiducial reduction is Eureka!; the only WASP-39 b "
        "MIRI LRS transit",
        trim_int=10,
        trim="first 10 integrations (strong exponential ramp); trimming 120 changed the spectrum <1 sigma",
        tilt=None,
        tilt_note="none: 'no evidence for mirror tilts'",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/powell.txt (Methods, Eureka!)",
    ),
    "2667/51": dict(
        paper="Chubb et al. 2026 (arXiv:2606.00177), ExoTiC-MIRI 1-leaf spectrum",
        kind=T,
        files={"mirimage": RAW + "HD209458b/hd209_ExoTiC_tree_four_leaf_spectra.txt"},
        split="",
        columns="col 1 wavelength (um); cols 6-7 leaf 3 (Rp/Rs)^2 and error (the 1-leaf spectrum); no bin widths",
        ref_source="the paper's Zenodo 20089901 Figure 4 data; the only HD 209458 b MIRI LRS visit; paper date "
        "2023-07-14 = MAST",
        trim_int=10000,
        trim="first 10,000 integrations (3.5 h) in the Eureka! comparison; the tree keeps 2,000 "
        "and 10,000; leaf 3 is the short baseline, i.e. 10,000 [I, Fig. 3 order]",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/chubb.txt (Sec. 2, 3; App. Eureka! comparison; Fig. 3)",
    ),
    "1281/1": dict(
        paper="Heinke et al. 2026 (A&A 710, A305; arXiv:2604.01219), CASCADe reduction (Bouwman et al. in prep.)",
        kind=T,
        files={"mirimage": RAW + "HAT-P-12b/HAT_P_12_b_3.10993_6155_1.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="the fit's MIRI input (planets.py); the only HAT-P-12 b MIRI LRS transit; the table's PL_TRANMID is "
        "the SOSS epoch, not this visit",
        trim_int=None,
        trim="not stated (the MIRI reduction is described in Bouwman et al. in prep.)",
        tilt=None,
        tilt_note="not stated",
        spot_phase=None,
        spot_note="not stated",
        src="records/planet_papers/pdf/heinke_raw.txt (Sec. 2)",
    ),
    "1177/1": dict(
        paper="Triantafillides et al. 2026 (arXiv:2604.13168), Eureka! reduction",
        kind=T,
        files={"mirimage": W80_EUREKA + "Bell_WASP80b_LRS_spot.txt"},
        split="",
        columns="wavelength (um), bin_width (um, half width), depth (Rp/R*)^2, +1sigma",
        ref_source="the fit's MIRI input (planets.py); the only WASP-80 b MIRI LRS transit",
        trim_int=200,
        trim="first 200 integrations (initial settling) in the joint broadband fit",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="occulted spots just before egress, three fleck spots fitted; no times given",
        src="records/reduction_recipe_notes/downloads/2604.13168.txt (Sec. 3.5, 3.6, 3.8.1)",
    ),
    "1366/1": dict(
        paper="Carter et al. 2024 (Nat. Astron. 8, 1008), SOSS R=100",
        kind=T,
        files={"order1": W39_TBL + "5502_2.tbl", "order2": W39_TBL + "5502_3.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="the fit's SOSS input (planets.py reads the same reduction, cm24); the only WASP-39 b SOSS visit. "
        "Alternative: Feinstein et al. 2023 (WASP_39_b_3.11466_5078_1.tbl)",
        trim_s=900.0,
        trim="first 15 min (exponential ramp), Feinstein et al. 2023; not restated by Carter et al.",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none mentioned",
        src="arXiv:2211.10493 saved as records/planet_papers/pdf/feinstein23_w39soss.txt (main text); "
        "records/reduction_recipe_notes/downloads/2407.13893.txt",
    ),
    "1281/3": dict(
        paper="Heinke et al. 2026 (A&A 710, A305; arXiv:2604.01219), exoTEDRF",
        kind=T,
        files={
            "order1": RAW + "HAT-P-12b/HAT_P_12_b_3.10993_6155_3.tbl",
            "order2": RAW + "HAT-P-12b/HAT_P_12_b_3.10993_6155_3.tbl",
        },
        split="one table, both orders: order 2 = rows below 0.85 um, order 1 = rows from 0.85 um",
        columns=TBL_COLS,
        ref_source="the fit's SOSS input (planets.py); PL_TRANMID 2460115.9479 lies in the visit",
        trim_int=1,
        trim="first integration (an outlier)",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="suspected spot crossing at integrations 164-179 (25 min after mid-transit); the paper keeps the "
        "spotless model, so no window is listed for the driver",
        src="records/planet_papers/pdf/heinke_raw.txt (Sec. 3, 5.1)",
    ),
    "2062/4": dict(
        paper="Mayo et al. 2025 (AJ 170, 50; arXiv:2501.00609), Ahsoka + Eureka!",
        kind=T,
        files={"order1": RAW + "WASP-166b/WASP_166_b_3.12399_5951_2.tbl"},
        split="order 1 only: SUBSTRIP96 does not hold the order 2 trace",
        columns=TBL_COLS,
        ref_source="the fit's SOSS input (planets.py, constant 0.018 um bins); PL_TRANMID 2460309.8909 in the visit",
        trim_int=0,
        trim="none: 'we did not manually clip any integrations'",
        tilt=None,
        tilt_note="none: no mirror tilt seen",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/mayo25.txt (App. A-B)",
    ),
    "2734/2": dict(
        paper="Radica et al. 2026 (arXiv:2604.05049), exoTEDRF SOSS R=300",
        kind=T,
        files={
            "order1": RAW + "zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/"
            "WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv",
            "order2": RAW + "zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/"
            "WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv",
        },
        split="one file, both orders (0.69-2.80 um): order 2 = rows below 0.85 um, order 1 = rows from 0.85 um",
        columns="csv with a commented header; first column wavelength (um); read the header for the others",
        ref_source="the fit's SOSS input (planets.py); the paper names Zenodo 17065171; the only WASP-96 b SOSS "
        "visit. The sample table names Radica et al. 2023 and Wang et al. 2026, both archive tables on disk",
        trim_int=0,
        trim="none stated",
        tilt=(200, 1),
        tilt_note="provisional integration: Radica et al. 2023 (Sec. 3.1) write 'approximately 1.4 hr after "
        "mid-transit (integration ~200)' and elsewhere '~1 hr after the transit midpoint'; integration 200 is about "
        "0.9 h after the predicted tc. The papers fit no step: no discontinuity in their 25-pixel box, a jump term "
        "was disfavoured; Radica et al. 2026 remove it by PCA",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/radica23.txt (Sec. 3.1, App. C); radica26.txt (Sec. 2.2)",
    ),
    "3385/4": dict(
        paper="Barat et al. 2026 (ApJL 1002, L32; arXiv:2605.02036), exoTEDRF",
        kind=T,
        files={
            "order1": RAW + "TOI-1130b/TOI_1130_b_3.12513_6013_1.tbl",
            "order2": RAW + "TOI-1130b/TOI_1130_b_3.12513_6013_2.tbl",
        },
        split="",
        columns=TBL_COLS,
        ref_source="the fit's SOSS input (planets.py); PL_TRANMID 2460546.5 (the date) is this visit",
        trim_int=None,
        trim="integrations before a pre-transit 'kink' are trimmed in the first fitting approach; "
        "the count is not given",
        tilt=None,
        tilt_note="a 'kink' in the pre-transit baseline, 'likely mirror tilt/HGA move'; no integration "
        "given, so none is listed for the driver",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/barat26.txt (Sec. 3.2)",
    ),
    "1224/3": dict(
        paper="Sing et al. 2024 (Nature 630, 831; arXiv:2405.11027), FIREFLy",
        kind=T,
        files={"nrs1": W107_TBL + "5452_1.tbl", "nrs2": W107_TBL + "5452_1.tbl"},
        split="one table, both detectors (576 bins, R~950): NRS1 = rows below the detector gap (3.72-3.82 um), NRS2 "
        "= rows above it",
        columns=TBL_COLS,
        ref_source="the only WASP-107 b G395H visit; Sing et al. date it 2023-06-23",
        trim_int=0,
        trim="none stated",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="spot crossing shortly after mid-transit, modelled empirically (masking gave equivalent results); "
        "no times given. Murphy et al. 2025 see a second one near third contact",
        src="arXiv:2405.11027 saved as records/planet_papers/pdf/sing24_w107g395h.txt (Methods); murphy.txt (4.2.2)",
    ),
    "1201/502": dict(
        paper="",
        kind=N,
        files={},
        split="",
        columns="",
        ref_source="an eclipse visit (Wu et al. 2026, "
        "arXiv:2601.00640, list 1201/502 as their one eclipse); no transmission spectrum",
        trim_int=None,
        trim="",
        tilt=None,
        tilt_note="",
        spot_phase=None,
        spot_note="",
        src="arXiv:2601.00640 saved as records/planet_papers/pdf/wu26_w107ecl.txt",
    ),
    "1185/8": dict(
        paper="Welbanks et al. 2024 (Nature 630, 836; arXiv:2405.11018), fiducial Eureka!",
        kind=T,
        files={"nrcalong": W107_TBL + "5453_2.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="the only WASP-107 b F322W2 visit; Murphy et al. 2025 date it 2023-01-14",
        trim_int=0,
        trim="none: 'We removed no further integrations from the NIRCam/F322W2 observations'",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none: no spot crossings in NIRCam",
        src="arXiv:2405.11018 saved as records/planet_papers/pdf/welbanks24_w107.txt (Methods)",
    ),
    "1185/9": dict(
        paper="Welbanks et al. 2024 (Nature 630, 836; arXiv:2405.11018), fiducial Eureka!",
        kind=T,
        files={"nrcalong": W107_TBL + "5453_3.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="the only WASP-107 b F444W visit; Murphy et al. 2025 date it 2023-07-04",
        trim_int=0,
        trim="none at the start; integrations 475-490 removed (a brief noise spike)",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none: no spot crossings in NIRCam",
        src="records/planet_papers/pdf/welbanks24_w107.txt (Methods)",
    ),
    "1280/1": dict(
        paper="Dyrek et al. 2024 (Nature 625, 51; arXiv:2311.12515), Eureka! reduction",
        kind=T,
        files={"mirimage": W107_TBL + "5285_1.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="the SO2 detection paper; the only WASP-107 b MIRI LRS visit (program 1280). Alternative: "
        "Welbanks et al. 2024 fiducial Eureka! (WASP_107_b_3.12045_5453_1.tbl)",
        trim_int=250,
        trim="first 250 integrations (persistence); CASCADe drops 744, TEATRO 1.4 h, Welbanks 800",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="none: no spot crossings in MIRI (Welbanks)",
        src="records/planet_papers/pdf/dyrek.txt (Methods 1.2); welbanks24_w107.txt",
    ),
    "1201/8": dict(
        paper="Krishnamurthy et al. 2026 (Nat. Astron. 10, 258; arXiv:2505.20588), exoTEDRF",
        kind=T,
        files={"order1": W107_TBL + "6189_2.tbl", "order2": W107_TBL + "6189_1.tbl"},
        split="",
        columns=TBL_COLS,
        ref_source="the only WASP-107 b SOSS visit; PL_TRANMID 2460107.5059 lies in the visit",
        trim_int=0,
        trim="none stated; no detrending of the spectroscopic light curves",
        tilt=None,
        tilt_note="none mentioned",
        spot_phase=None,
        spot_note="Murphy et al. 2025 see possible spot crossings near second and third contact; no times given",
        src="records/planet_papers/pdf/krishnamurthy.txt (Methods); murphy.txt (4.2.2)",
    ),
    "1185/16": dict(
        paper="Beatty et al. 2024 (arXiv:2406.04450)",
        kind="table in the paper only",
        files={},
        split="",
        columns="Tables 3 (F322W2) and 4 (F444W): bin range (um), depth (ppm). The paper and its arXiv source "
        "(ms.tex) print only the first and last 10 rows; the full machine-readable table is at the journal, not "
        "retrieved; no file on disk, none in the Archive. Table 3's note says its depths are offset by -163 ppm, "
        "the text says they are not",
        ref_source="the only GJ 3470 b F322W2 transit; the paper's Zenodo 10779291 holds control files only; the "
        "F322W2 depths are offset by -163 ppm in the paper's figure",
        trim_int=None,
        trim="not stated for NIRCam (the 250 points trimmed are Spitzer)",
        tilt=None,
        tilt_note="none: 'No mirror tilt events were evident in either observation'",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/beatty.txt (Sec. 2, App. A-B)",
    ),
    "1185/17": dict(
        paper="Beatty et al. 2024 (arXiv:2406.04450)",
        kind="table in the paper only",
        files={},
        split="",
        columns="Table 4 of the paper; see 1185/16",
        ref_source="the only GJ 3470 b F444W transit",
        trim_int=None,
        trim="not stated for NIRCam",
        tilt=None,
        tilt_note="none: 'No mirror tilt events were evident in either observation'",
        spot_phase=None,
        spot_note="none mentioned",
        src="records/planet_papers/pdf/beatty.txt",
    ),
    "1201/10": dict(
        paper="",
        kind=N,
        files={},
        split="",
        columns="",
        ref_source="an eclipse visit: Flagg et al. 2026 (arXiv:2612.25669) report no eclipse in this G395H visit of "
        "4 Nov 2023; no transmission spectrum",
        trim_int=None,
        trim="",
        tilt=None,
        tilt_note="",
        spot_phase=None,
        spot_note="",
        src="arXiv:2612.25669 saved as records/planet_papers/pdf/flagg26_gj3470ecl.txt",
    ),
    "4536/1": dict(
        paper="",
        kind=N,
        files={},
        split="",
        columns="",
        ref_source="no paper found (arXiv search for GJ 3470 b, 17 Dec 2026: only Beatty et al. 2024 and the "
        "eclipse paper Flagg et al. 2026 use JWST)",
        trim_int=None,
        trim="",
        tilt=None,
        tilt_note="",
        spot_phase=None,
        spot_note="",
        src="arXiv API search 'GJ 3470'",
    ),
}


def planet_params() -> dict[str, dict[str, str]]:
    """System and stellar numbers per planet: the survey table, then the Archive download for the two new planets."""
    for p in (PARAMS, ARCHIVE):
        if not p.is_file():
            raise SystemExit(f"parameter table not found: {p}")
    out = {r["pl_name"]: dict(r, source=str(PARAMS.relative_to(REPO))) for r in csv.DictReader(PARAMS.open())}
    for r in csv.DictReader(ARCHIVE.open()):
        if r["pl_name"] in ("WASP-107 b", "GJ 3470 b"):
            out[r["pl_name"]] = dict(r, source=str(ARCHIVE.relative_to(REPO)) + " (pscomppars)")
    keys = (
        "pl_orbper",
        "pl_tranmid",
        "pl_trandur",
        "pl_ratdor",
        "pl_orbincl",
        "pl_ratror",
        "st_teff",
        "st_logg",
        "st_met",
    )
    for planet, *_ in VISITS:
        if planet not in out or any(out[planet].get(k, "") == "" for k in keys):
            raise SystemExit(f"missing or empty parameters for {planet}: add it to {PARAMS.name} or {ARCHIVE.name}")
    return out


def science_exposure(program: str, obs: int, element: str):
    """The one level-1b science exposure of a visit whose optical elements hold `element`; others are listed."""
    rows = nmq.science_rows(program, obs)
    sci = [r for r in rows if "1b" in str(r["productLevel"]) and int(r["nints"]) > 1]
    hit = [r for r in sci if element in str(r["opticalElements"])]
    if len(hit) != 1:
        raise SystemExit(
            f"{program}/{obs}: {len(hit)} science exposures hold {element}; expected 1. Rows: "
            f"{[(str(r['fileSetName']), str(r['opticalElements'])) for r in sci]}"
        )
    name = str(hit[0]["fileSetName"])
    others = [
        f"{r['fileSetName']} {r['opticalElements']} {int(r['nints'])} ints"
        for r in sci
        if str(r["fileSetName"]) != name
    ]
    return hit[0], others


def uncal_files(program: str, obs: int, fileset: str, dets: list[str]) -> list[tuple[str, int]]:
    """Names and sizes of the uncal files of one exposure on the given detectors (selection as query_mast.py)."""
    caom = nmq.retry(lambda: Observations.query_criteria(obs_collection="JWST", proposal_id=program), f"CAOM {program}")
    l3 = caom[[str(i).startswith(f"jw0{program}-o{obs:03d}") for i in caom["obs_id"]]]
    prods = nmq.retry(lambda: Observations.get_product_list(l3), f"products {fileset}")
    seen = {}
    for r in prods:
        f = str(r["productFilename"])
        if f.startswith(fileset) and any(f.endswith(f"_{d}_uncal.fits") for d in dets):
            seen[f] = int(r["size"])
    if not seen:
        raise SystemExit(f"no uncal files for {fileset} on {dets}")
    return sorted(seen.items())


def pub_tranmid(path: str) -> list[float]:
    """Distinct PL_TRANMID values of an archive table (empty for other files or a null column)."""
    if not path.endswith(".tbl"):
        return []
    t = asc.read(REPO / path, format="ipac")
    return sorted({float(x) for x in np.ma.compressed(np.ma.masked_invalid(np.ma.asarray(t["PL_TRANMID"], float)))})


def bandwidth_ratio(path: str) -> str:
    """Median BANDWIDTH over median bin spacing of an archive table: 1 means full widths, 0.5 half widths."""
    if not path.endswith(".tbl"):
        return ""
    t = asc.read(REPO / path, format="ipac")
    spacing = np.median(np.diff(np.sort(np.asarray(t["CENTRALWAVELNG"], float))))
    return f"{np.median(np.asarray(t['BANDWIDTH'], float)) / spacing:.2f}"


def event_of(tt: dict) -> str:
    """Name the event from the transit test: full or partial transit, eclipse, or neither."""
    if tt["kind"] == "full":
        return "transit (full)"
    if tt["kind"] == "partial":
        return f"transit (partial: {tt['frac']:.2f} of T1-T4 covered)"
    return "eclipse (circular-orbit phase 0.5)" if tt["eclipse_frac"] > 0 else "neither"


def run_visit(
    planet: str, mode: str, program: str, obs: int, element: str, dets: list[str], par: dict, today: str
) -> dict:
    """One visit's row: MAST, transit test, published reference and paper values."""
    key = f"{program}/{obs}"
    print("==", planet, mode, key, flush=True)
    r, others = science_exposure(program, obs, element)
    fileset, nints = str(r["fileSetName"]), int(r["nints"])
    start, end = float(r["expstart"]), float(r["expend"])
    coord = SkyCoord(float(r["targ_ra"]) * u.deg, float(r["targ_dec"]) * u.deg)
    b0, b1 = nmq.to_bjd(start, coord), nmq.to_bjd(end, coord)
    cadence_s = (end - start) * S_PER_DAY / nints
    files = uncal_files(program, obs, fileset, dets)
    release = str(nmq.val(r["publicReleaseDate"]))[:10]
    public = "yes" if str(r["access"]) == "PUBLIC" and release <= today else "no"
    p = par[planet]
    per, dur = float(p["pl_orbper"]), float(p["pl_trandur"]) / H_PER_DAY
    t0, t0_src = MEASURED_T0_BJD.get(planet, (float(p["pl_tranmid"]), p["source"] + " pl_tranmid"))
    tt = nmq.transit_test(b0, b1, t0, per, dur)
    event = event_of(tt)
    d = PAPER[key]
    trim_int = d.get("trim_int")
    trim_s = d.get("trim_s", None if trim_int is None else trim_int * cadence_s)
    if trim_int is None and trim_s is not None:
        trim_int = round(trim_s / cadence_s)
    spot = d["spot_phase"]
    spot_bmjd = [tt["tc"] + ph * per - BJD_MINUS_MJD for ph in spot] if spot else ["", ""]
    tm = sorted({x for f in d["files"].values() for x in pub_tranmid(f)})
    tm_in = ["yes" if b0 <= x <= b1 else "no" for x in tm]
    reasons = []
    if public != "yes":
        reasons.append("not public")
    if not event.startswith("transit"):
        reasons.append(f"not a transit of {planet} ({event})")
    if d["kind"] == N:
        reasons.append(f"no published transmission spectrum: {d['ref_source']}")
    row = dict(
        planet=planet,
        mode=mode,
        program=program,
        observation=obs,
        verdict="dropped" if reasons else "used",
        verdict_reason="; ".join(reasons),
        event=event,
        transit_fraction_covered=f"{tt['frac']:.3f}",
        tc_pred_bjd_tdb=f"{tt['tc']:.5f}",
        tc_minus_exp_mid_h=f"{tt['tc_minus_mid_h']:+.2f}",
        baseline_before_t1_h=f"{tt['before_h']:+.2f}",
        baseline_after_t4_h=f"{tt['after_h']:+.2f}",
        eclipse_fraction_covered=f"{tt['eclipse_frac']:.3f}",
        ephem_t0_bjd=f"{t0:.5f}",
        ephem_period_d=f"{per:.8f}",
        ephem_t14_h=f"{dur * H_PER_DAY:.4f}",
        ephem_source=t0_src,
        public_today=public,
        release_date=release,
        fileset=fileset,
        exp_type=str(r["exp_type"]),
        optical_elements=str(r["opticalElements"]),
        subarray=str(r["subarray"]),
        readpatt=str(r["readpatt"]),
        ngroups=int(r["ngroups"]),
        nints=nints,
        segments=int(r["exsegtot"]),
        cadence_s=f"{cadence_s:.3f}",
        exp_start_mjd_utc=f"{start:.6f}",
        exp_end_mjd_utc=f"{end:.6f}",
        exp_start_bjd_tdb=f"{b0:.5f}",
        exp_end_bjd_tdb=f"{b1:.5f}",
        detectors="+".join(dets),
        uncal_n=len(files),
        uncal_gb=f"{sum(s for _, s in files) / GB:.3f}",
        uncal_files=";".join(f for f, _ in files),
        other_exposures="; ".join(others),
        mast_source=f"MAST JWST mission table and CAOM product list, queried {today}",
        pub_paper=d["paper"],
        pub_kind=d["kind"],
        pub_file="; ".join(f"{k}: {v}" for k, v in d["files"].items()),
        pub_split=d["split"],
        pub_columns=d["columns"],
        pub_bandwidth_over_spacing=";".join(sorted({bandwidth_ratio(f) for f in d["files"].values()} - {""})),
        pub_tranmid_bjd=";".join(f"{x:.5f}" for x in tm),
        pub_tranmid_in_visit=";".join(tm_in),
        pub_source=d["ref_source"],
        trim_start_integrations="" if trim_int is None else trim_int,
        trim_start_s="" if trim_s is None else f"{trim_s:.0f}",
        trim_note=d["trim"],
        tilt_first_integration=d["tilt"][0] if d["tilt"] else "",
        tilt_n_removed=d["tilt"][1] if d["tilt"] else "",
        tilt_note=d["tilt_note"],
        spot_start_bmjd=f"{spot_bmjd[0]:.5f}" if spot else "",
        spot_end_bmjd=f"{spot_bmjd[1]:.5f}" if spot else "",
        spot_note=d["spot_note"]
        + (f" (phase {spot[0]:+.7f} to {spot[1]:+.7f} about the predicted tc)" if spot else ""),
        paper_values_source=d["src"],
        period=p["pl_orbper"],
        t0_bjd=p["pl_tranmid"],
        t14_h=p["pl_trandur"],
        a_rs=p["pl_ratdor"],
        inc=p["pl_orbincl"],
        rp_rs=p["pl_ratror"],
        teff=p["st_teff"],
        logg=p["st_logg"],
        feh=p["st_met"],
        params_source=p["source"],
        t0_start_bjd=f"{tt['tc']:.5f}" if planet in MEASURED_T0_BJD else "",
    )
    print("  ", row["verdict"], row["event"], row["nints"], row["uncal_n"], row["uncal_gb"], flush=True)
    return row


def main() -> None:
    """Query every visit and write visits.csv beside this script."""
    today = datetime.datetime.now(datetime.UTC).date().isoformat()
    missing = [f"{p}/{o}" for _, _, p, o, _, _ in VISITS if f"{p}/{o}" not in PAPER]
    if missing:
        raise SystemExit(f"no PAPER entry for {missing}")
    par = planet_params()
    rows = [run_visit(*v, par, today) for v in VISITS]
    with (HERE / "visits.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("WROTE", len(rows), "visits", flush=True)


if __name__ == "__main__":
    main()
