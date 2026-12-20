"""Pass-bar statistics of the lsq screens (Eureka! Stage 5 lsq on our production pub light curves).

usage: python -I lsq_stats.py OUT_CSV VARIANT [VARIANT ...]

Depths: each variant's lsq Rp/R* squared. Errors: the production emcee errors of the same bins (a screen: a variant
that changes the errors is not represented; the slope test scales its error by the scatter about the line, so a
common error scale cancels). Statistics: group_bar's formula (bar_screen.bar) against CASCADe pinned and TEATRO
rebinned on our rows. Also each variant's own 5.2-10 um slope and its depth change from L_control.
"""

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_miri_why")
sys.path.insert(0, str(HERE))
from bar_screen import REFS, bar, own_slope  # noqa: E402

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
PROD = PAPER / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage"


def emcee_err(top: Path) -> tuple[np.ndarray, np.ndarray]:
    rp, e = [], []
    for ch in range(len(np.atleast_2d(np.loadtxt(top / "bins_pub.txt")))):
        t = pd.read_csv(
            glob.glob(str(top / f"Stage5_pub/chunk{ch:02d}/S5_*/*/S5_emcee_fitparams_ch{ch:02d}.csv"))[0], index_col=0
        )
        r = t.loc["rp", "50th"]
        rp.append(r)
        e.append(2 * r * 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"]))
    return np.array(rp) ** 2, np.array(e)


def lsq_depth(top: Path, nch: int) -> np.ndarray:
    out = []
    for ch in range(nch):
        f = glob.glob(str(top / f"mirimage/Stage5_pub/chunk{ch:02d}/S5_*/*/S5_lsq_fitparams_ch{ch:02d}.csv"))
        if len(f) != 1:
            raise FileNotFoundError(f"{top.name} channel {ch}: {f}")
        out.append(pd.read_csv(f[0], index_col=0).loc["rp", "Mean"] ** 2)
    return np.array(out)


def main() -> None:
    d_prod, e_prod = emcee_err(PROD)
    bins = np.loadtxt(PROD / "bins_pub.txt")
    wave = bins.mean(1)
    refs = {}
    for name in ("CASCADe", "TEATRO_screen"):
        r = pd.read_csv(REFS[name], index_col=0)
        idx = [
            int(np.flatnonzero((np.abs(r.wave_low - a) < 1e-5) & (np.abs(r.wave_hig - b) < 1e-5))[0]) for a, b in bins
        ]
        r = r.loc[idx]
        refs[name] = (r["rp/rs"].to_numpy() ** 2, 2 * r["rp/rs"].to_numpy() * r["rp/rs_err_low"].to_numpy())
    rows = [
        {
            "variant": "production_emcee",
            "reference": n,
            **bar(d_prod, e_prod, dp, ep, wave),
            "own_slope": own_slope(wave, d_prod, e_prod)[0],
        }
        for n, (dp, ep) in refs.items()
    ]
    ctrl = lsq_depth(HERE / "runs/L_control", 25)
    perbin = {"wave": wave, "production_emcee": d_prod * 1e6, "e_prod": e_prod * 1e6}
    for v in sys.argv[2:]:
        d = lsq_depth(HERE / "runs" / v, 25)
        perbin[v] = d * 1e6
        for n, (dp, ep) in refs.items():
            rows.append(
                {
                    "variant": v,
                    "reference": n,
                    **bar(d, e_prod, dp, ep, wave),
                    "own_slope": own_slope(wave, d, e_prod)[0],
                    "mean_change_vs_L_control_ppm": np.mean(d - ctrl) * 1e6,
                    "slope_change_vs_L_control": np.polyfit(wave, (d - ctrl) * 1e6, 1, w=1 / e_prod)[0],
                }
            )
    t = pd.DataFrame(rows)
    keep = [
        "variant",
        "reference",
        "offset_ppm",
        "median_abs_resid_sigma",
        "fraction_beyond_2sigma",
        "slope_ppm_per_um",
        "slope_over_scaled_err",
        "own_slope",
        "mean_change_vs_L_control_ppm",
        "slope_change_vs_L_control",
    ]
    pd.set_option("display.width", 250)
    print(t[keep].round(3).to_string(index=False))
    t.to_csv(sys.argv[1], index=False)
    pd.DataFrame(perbin).to_csv(Path(sys.argv[1]).with_name(Path(sys.argv[1]).stem + "_bins.csv"), index=False)


if __name__ == "__main__":
    main()
