"""Pass bar of our production pub fits against CASCADe and against TEATRO (screens), and CASCADe against TEATRO.

usage: python -I bar_screen.py TOPDIR [TOPDIR ...]

For each TOPDIR (product layout: mirimage/Stage5_pub/..., bins_pub.txt, orbit.json) compare.group_bar is called
unchanged against: CASCADe pinned (production reference), TEATRO rebinned on our rows, TEATRO rebinned with
0006-midpoint edges. Then CASCADe vs TEATRO on the same rows with group_bar's formula (no fits involved).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
HERE = PAPER / "scratch/h12_miri_why"
sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
import compare  # noqa: E402

compare.MIN_CHAIN_OVER_TAU = 0.0  # report a short chain rather than refuse it; its value is printed
REFS = {
    "CASCADe": PAPER / "records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke_pinned.csv",
    "TEATRO_screen": HERE / "MIRI_LRS_TEATRO_on_ours.csv",
    "TEATRO_screen_0006": HERE / "MIRI_LRS_TEATRO_0006_on_ours.csv",
}
KEYS = (
    "n_bins",
    "offset_ppm",
    "median_abs_resid_sigma",
    "fraction_beyond_2sigma",
    "median_error_ratio_ours_over_published",
    "slope_ppm_per_um",
    "slope_err_scaled_ppm_per_um",
    "slope_over_scaled_err",
    "chi2_per_dof_about_line",
    "shortest_chain_over_tau",
    "pass",
)


def bar(d_o, e_o, d_p, e_p, wave):
    """group_bar's statistics on given arrays (compare.py lines 130-153)."""
    sigma = np.hypot(e_o, e_p)
    w = 1 / sigma**2
    off = np.sum(w * (d_o - d_p)) / np.sum(w)
    diff = d_o - off - d_p
    r = diff / sigma
    xx = wave - wave.mean()
    coef, cov = np.polyfit(xx, diff, 1, w=1 / sigma, cov="unscaled")
    chi = np.sum(((diff - np.polyval(coef, xx)) / sigma) ** 2) / (len(wave) - 2)
    se = np.sqrt(cov[0, 0] * chi)
    return {
        "n_bins": len(wave),
        "offset_ppm": off * 1e6,
        "median_abs_resid_sigma": np.median(np.abs(r)),
        "fraction_beyond_2sigma": np.mean(np.abs(r) > 2),
        "median_error_ratio_ours_over_published": np.median(e_o / e_p),
        "slope_ppm_per_um": coef[0] * 1e6,
        "slope_err_scaled_ppm_per_um": se * 1e6,
        "slope_over_scaled_err": abs(coef[0]) / se,
        "chi2_per_dof_about_line": chi,
    }


def own_slope(wave, d, e, band=(5.2, 10.0)):
    m = (wave >= band[0]) & (wave <= band[1])
    coef, cov = np.polyfit(wave[m], d[m], 1, w=1 / e[m], cov="unscaled")
    return coef[0] * 1e6, np.sqrt(cov[0, 0]) * 1e6


def main() -> None:
    rows = []
    for top in sys.argv[1:]:
        for name, ref in REFS.items():
            g = compare.group_bar(Path(top), "mirimage", str(ref), 50, 7000, [5.0, 10.0])
            wave, d_pub, e_pub, d_ours, e_ours, resid = g.pop("_plot")
            row = {"ours": Path(top).name, "reference": name, **{k: g[k] for k in KEYS}}
            row["own_slope_ours"], row["own_slope_ours_err"] = own_slope(wave, d_ours, e_ours)
            row["own_slope_ref"], row["own_slope_ref_err"] = own_slope(wave, d_pub, e_pub)
            rows.append(row)
    c = pd.read_csv(HERE / "MIRI_LRS_CASCADe_vs_TEATRO.csv", index_col=0)
    c = c[(c.wave_low >= 5.0 - 1e-6) & (c.wave_hig <= 10.0 + 1e-6)]
    for tname in ("teatro", "teatro0006"):
        b = bar(
            c.d_cascade.to_numpy(),
            c.e_cascade.to_numpy(),
            c[f"d_{tname}"].to_numpy(),
            c[f"e_{tname}"].to_numpy(),
            c.wave.to_numpy(),
        )
        rows.append(
            {
                "ours": "CASCADe (as 'ours')",
                "reference": tname,
                **b,
                "pass": b["median_abs_resid_sigma"] < 0.5
                and b["fraction_beyond_2sigma"] < 0.05
                and 0.7 <= b["median_error_ratio_ours_over_published"] <= 1.4
                and b["slope_over_scaled_err"] <= 3,
            }
        )
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print(t.round(3).to_string(index=False))
    t.to_csv(HERE / "bar_screen.csv", index=False)


if __name__ == "__main__":
    main()
