"""Write results.csv: one row per planet, the reading of its JWST paper(s) joined to tls_residual.csv.

Reading basis, per row: "passage read" = the paper's own passage on stellar contamination was read in the full
text; "term sweep, no hit" = sweep.py and sweep_ci.py over the full text found no such passage. No paper was read
cover to cover. A sigma marked "converted" is from ln B through B = -1 / (e p ln p), which returns the paper's own
5.2 sigma for WASP-107b's delta ln Z of 11.62 (check_against_earlier.py).
"""

import csv
from pathlib import Path

HERE = Path(__file__).parent
MEAN, TWICE = "Rackham+2019 spots, mean", "2x Rackham mean"

res: dict = {}
with (HERE / "tls_residual.csv").open() as fh:
    for r in csv.DictReader(fh):
        res.setdefault(r["planet"], {})[r["case"]] = r


def chi2_cell(planet: str, extra: str = "") -> str:
    """Return the table cell of chi2 for the mean and the doubled spot case of a planet, with `extra` appended."""
    a, b = res[planet][MEAN], res[planet][TWICE]
    return (
        f"{float(a['chi2_after_group_constants']):.3g} / {float(b['chi2_after_group_constants']):.3g} of {a['n_bins']}"
        f" (f {a['f_spot_percent']}% / {b['f_spot_percent']}%, T_spot {a['t_spot_k']} K){extra}"
    )


def so2_cell(planet: str) -> str:
    """Return the table cell of the SO2-band residual for the mean and the doubled spot case of a planet."""
    a, b = res[planet][MEAN], res[planet][TWICE]
    return (
        f"{float(a['so2_4p0_4p1_residual_ppm']):+.1f} / {float(b['so2_4p0_4p1_residual_ppm']):+.1f}"
        f" (band-mean error {a['so2_band_mean_error_ppm']}, median bin error {a['so2_median_bin_error_ppm']};"
        f" band minus flanks {float(a['so2_minus_flanks_ppm']):+.1f} / {float(b['so2_minus_flanks_ppm']):+.1f})"
    )


def case_chi2(planet: str, start: str) -> str:
    """Return chi2 of the one case of a planet whose name starts with `start`."""
    (r,) = [v for k, v in res[planet].items() if k.startswith(start)]
    return f"{float(r['chi2_after_group_constants']):.3g}"


ROWS = [
    (
        "WASP-39b",
        "G8 (by Teff 5485 K)",
        "2407.13893 (fitted NIRISS + G395H); 2211.10493; 2211.10488; 2407.07965 (MIRI)",
        "no [term sweep, no hit in the four]",
        "none; 2407.13893 calls the host relatively inactive",
        "keep (untested)",
        "",
    ),
    (
        "HAT-P-12b",
        "K4",
        "2604.01219 (NIRISS, MIRI); 2507.18722 (G395M)",
        "unocculted: no, 2604.01219 says no attempt was made [passage read]; occulted: yes, NIRISS white light curve",
        "occulted spot crossing, delta ln Z = +8.85 (4.6 sigma, converted) on the NIRISS white light curve; the paper"
        " keeps the spotless reduction and calls the change in the spectrum minor",
        "keep by the rule's wording (unocculted spots untested); flag: the host is spotted",
        "",
    ),
    ("TOI-1130b", "K6-K7 (K7 row used)", "2605.02036", "no [term sweep, no hit]", "none", "keep (untested)", ""),
    (
        "WASP-166b",
        "F9",
        "2501.00609",
        "no fit; argued small from Rackham+2019 [passage read]",
        "none",
        "keep (untested)",
        "",
    ),
    (
        "WASP-94Ab",
        "F8",
        "2505.11224 (G395H); 2505.10910 (NIRISS); 2612.07155; 2612.07154",
        "estimate only, in 2505.10910: TESS variability 0.05% gives <= 6 ppm, no occulted spot [passage read];"
        " the other three [term sweep, no hit]",
        "none",
        "keep",
        "",
    ),
    (
        "WASP-96b",
        "G8",
        "2604.05049 (fitted NIRISS + G395H); also 2511.16771, 2305.17001, 2305.16887",
        "yes, on VLT + NIRISS + G395H with Aurora [passage read]",
        "no Bayes factor or sigma given: about 5% spots at about 3900 K can replace the aerosol slope; 'cannot"
        " completely rule out'",
        "keep (no stated preference); flag: the alternative is not quantified",
        "; at the paper's 5%, 3900 K: {wasp96}",
    ),
    (
        "Kepler-12b",
        "G0 (by Teff 5947 K)",
        "2611.41912",
        "yes, on the mean of the two visits (the spectrum the survey fits) and on the two visits jointly "
        "[passage read]",
        "mean spectrum: ln B = -1.6 (disfavoured); limb-resolved: -3.2; spots varying between visits: ln B = 2.2"
        " against a static atmosphere (2.6 sigma, converted) and 3.3 against static spots (3.1 sigma, converted); the"
        " paper gives no sigma and prefers varying clouds (ln B 5.7-6.5)",
        "keep; borderline (the varying-spot comparison is within 1 sigma of the cut, on the two visits the survey"
        " averages)",
        "",
    ),
    (
        "HAT-P-26b",
        "K1",
        "2509.16082",
        "yes, on G395H with POSEIDON [passage read]",
        "ln Z 459.41 against 459.13: ln B = 0.28, 'less than 1', no preference",
        "keep",
        "",
    ),
    (
        "HAT-P-30b",
        "F7",
        "2601.13104; 2612.07155; 2612.07154",
        "yes, on G395H, hot and cold spots [passage read]",
        "no contamination favoured in every case but Eureka! R100 (the reduction the survey fits), where the Bayes"
        " factor is 1.65, 'negligible' (a ratio Z1/Z2 as the paper writes its others: ln B 0.5)",
        "keep",
        "",
    ),
    ("NGTS-2b", "F5", "2603.18332; 2612.07155; 2612.07154", "no [term sweep, no hit]", "none", "keep (untested)", ""),
    ("WASP-15b", "F7", "2410.08116; 2612.07155; 2612.07154", "no [term sweep, no hit]", "none", "keep (untested)", ""),
    ("WASP-127b", "G5 (by Teff 5620 K)", "2501.02081", "no [term sweep, no hit]", "none", "keep (untested)", ""),
    (
        "HD 189733b",
        "K2",
        "2407.06163 (fitted file); 2410.22398 (second reduction, not fitted)",
        "not as a fit [passage read]: 2407.06163 applies a fixed unocculted-spot correction (1% F322W2, 2.7% F444W"
        " dimming, 4250 K) to the spectrum the survey fits, and models an occulted spot in F322W2",
        "no sigma; the correction comes from ground photometry",
        "keep by the rule's wording; flag: the paper needed a spot correction, and these bins are the most sensitive"
        " of the 14",
        "; the size of the paper's own correction: {hd189}",
    ),
    (
        "HD 209458b",
        "G0",
        "2310.03245 (NIRCam); 2606.00177 (MIRI)",
        "no [term sweep, no hit in either]",
        "none",
        "keep (untested)",
        "",
    ),
]

extras = {"wasp96": case_chi2("WASP-96b", "Radica"), "hd189": case_chi2("HD 189733b", "Fu")}
with (HERE / "results.csv").open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(
        [
            "planet",
            "host_sptype",
            "papers_arxiv",
            "stellar_contamination_tested",
            "preference",
            "verdict_under_rule",
            "residual_chi2_over_N (Rackham+2019 mean / 2x)",
            "so2_band_4.0-4.1um_residual_ppm (Rackham mean / 2x)",
        ]
    )
    for planet, sptype, papers, tested, pref, verdict, extra in ROWS:
        w.writerow(
            [planet, sptype, papers, tested, pref, verdict, chi2_cell(planet, extra.format(**extras)), so2_cell(planet)]
        )
