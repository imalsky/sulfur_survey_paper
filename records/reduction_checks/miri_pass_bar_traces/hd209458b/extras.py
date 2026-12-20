"""HD 209458b MIRI extras: the white-light t0 our light curves prefer, per-bin residuals of the key variants,
and the bar with the error sets swapped.

usage: python extras.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import minimize_scalar

from bins_and_leaves import NBIN, RAW, bar
from lsq import LC, OUR_ORB, THEIR_ORB, fit

HERE = Path(__file__).resolve().parent


def white_t0(cut: int, a: float) -> None:
    """Scan t0 on our white light curve (linear baseline, LD of bin 9) and print the chi-square minimum."""
    s4 = xr.open_dataset(LC)
    keep = np.logical_not(s4.mask_white.values)
    t, f, e = s4.time.values[keep], s4.flux_white.values[keep], s4.err_white.values[keep]
    c = int(np.sum(np.flatnonzero(keep) < cut))
    ld = s4["exotic-ld_quad_white"].values[0] if s4["exotic-ld_quad_white"].values.ndim > 1 else [0.06, 0.07]

    def chi2(t0):
        r = fit(t, f, e, ld, {"t0": t0, "a": a}, c)
        return r["rms_ppm"]

    res = minimize_scalar(chi2, bounds=(60139.975, 60139.992), method="bounded", options={"xatol": 1e-6})
    r = fit(t, f, e, ld, {"t0": res.x, "a": a}, c)
    rq = fit(t, f, e, ld, {"t0": OUR_ORB["t0"], "a": a}, c)
    rt = fit(t, f, e, ld, {"t0": THEIR_ORB["t0"], "a": a}, c)
    print(
        f"white light, cut {cut}, a/R* {a}: best t0 {res.x:.5f} BMJD_TDB (ours {OUR_ORB['t0']:.5f}, theirs "
        f"{THEIR_ORB['t0']:.5f}); rms {r['rms_ppm']:.2f} ppm beta {r['beta']:.2f} | at our t0 rms "
        f"{rq['rms_ppm']:.2f} beta {rq['beta']:.2f} | at theirs rms {rt['rms_ppm']:.2f} beta {rt['beta']:.2f}"
    )


def main() -> None:
    for cut in (2000, 10000):
        white_t0(cut, OUR_ORB["a"])
    b = pd.read_csv(HERE / "lsq_bins.csv")
    leaves = np.loadtxt(RAW / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)[:NBIN]
    wave = b["wave_um"].to_numpy()
    pd_, pe = leaves[:, 5], leaves[:, 6]
    out = pd.DataFrame({"wave_um": wave})
    for n in ("O_control", "O_cut10k", "O_theirs_short", "O_theirs_long", "T_cut10k"):
        r = bar(b[f"{n}_depth_ppm"].to_numpy() / 1e6, b[f"{n}_err_ppm"].to_numpy() / 1e6, pd_, pe, wave)
        out[n] = r["resid"]
    print(out.to_string(index=False, float_format="%.2f"))
    out.to_csv(HERE / "extras_resid.csv", index=False, float_format="%.3f")
    d, e = b["prod_ppm"].to_numpy() / 1e6, b["prod_err_ppm"].to_numpy() / 1e6
    for label, e1, e2 in (
        ("production", e, pe),
        ("their errors set to ours", e, e),
        ("our errors set to theirs", pe, pe),
        ("our errors x 1/0.791 (10000-cut baseline)", e / 0.791, pe),
    ):
        r = bar(d, e1, pd_, e2, wave)
        print(f"{label:42s} median {r['median']:.3f} frac2 {r['frac2']:.2f} slope sig {r['slope_sig']:.2f}")


if __name__ == "__main__":
    main()
