"""The survey's channel baseline (exp ramp with r0 and r1 free, plus a line), r1 profiled on a grid, on our Stage 3
light curves: W80 and W39 bands and the W80 rows around 218. Bounds 5-100 per day (the survey) and 5-500.
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, VISITS, Fitter  # noqa: E402

R1GRID = np.geomspace(5, 500, 60)


def load(key):
    """Stage 3 optimal spectrum of a visit with masked pixels filled from the row median times the white series."""
    fn = glob.glob(f"{PAPER}/data/inhouse_reductions/{VISITS[key]['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[
        0
    ]
    with h5py.File(fn, "r") as f:
        op = f["optspec"][:].astype(float)
        mk = f["optmask"][:].astype(bool)
        w = f["wave_1d"][:].astype(float)
        x = f["x"][:]
        t = f["time"][:].astype(float)
    op[mk] = np.nan
    white = np.nansum(op[:, (w > 5) & (w < 10)], 1)
    white /= np.nanmedian(white)
    op = np.where(np.isfinite(op), op, np.nanmedian(op, 0)[None, :] * white[:, None])
    return t, w, x, op


def free_r1(fit, t, lc, hi):
    """Profile r1 over the grid up to hi; return chi2, r1, depth and error of the best value."""
    best = None
    ts = fit.t - t[0]
    tm = fit.t - fit.t.mean()
    for r1 in R1GRID[R1GRID <= hi]:
        fit.A = np.vstack([np.ones_like(tm), tm, np.exp(-r1 * ts)]).T
        d, e, rms = fit.fit(lc)
        f = np.asarray(lc, float)[fit.keep]
        f = f / np.nanmedian(f)
        chi = fit.chi2(np.sqrt(d / 1e6), f, np.isfinite(f))
        if best is None or chi < best[0]:
            best = (chi, r1, d, e)
    return best


for key, sets in [
    (
        "W80",
        [("9-10", 9, 10), ("10-11", 10, 11), ("11-12", 11, 12), ("rows 219-222", 219, 222), ("rows 215-218", 215, 218)],
    ),
    ("W39", [("9-10", 9, 10), ("10-11", 10, 11), ("11-12", 11, 12), ("10.0-10.5", 10, 10.5)]),
]:
    t, w, x, op = load(key)
    fit = Fitter(t, key)
    print(f"== {key}")
    res = {}
    for lab, a, b in sets:
        s = (x >= a) & (x <= b) if lab.startswith("rows") else (w >= a) & (w < b)
        lc = op[:, s].sum(1)
        out = []
        for hi in (100, 500):
            chi, r1, d, e = free_r1(fit, t, lc, hi)
            out.append((d, e, r1))
        res[lab] = out
        print(
            f"  {lab:13s} r1<=100: {out[0][0]:7.0f}+-{out[0][1]:4.0f} (r1 {out[0][2]:5.1f})   r1<=500: "
            f"{out[1][0]:7.0f}+-{out[1][1]:4.0f} (r1 {out[1][2]:5.1f})"
        )
    ref = res["9-10"]
    for lab in res:
        if lab != "9-10" and not lab.startswith("rows"):
            print(
                f"  {lab} minus 9-10: r1<=100 {res[lab][0][0] - ref[0][0]:+6.0f} +- "
                f"{np.hypot(res[lab][0][1], ref[0][1]):.0f};"
                f"  r1<=500 {res[lab][1][0] - ref[1][0]:+6.0f} +- {np.hypot(res[lab][1][1], ref[1][1]):.0f}"
            )
    if key == "W80":
        a, b = res["rows 219-222"], res["rows 215-218"]
        print(
            f"  step at row 218: r1<=100 {b[0][0] - a[0][0]:+6.0f} +- {np.hypot(a[0][1], b[0][1]):.0f};  r1<=500 "
            f"{b[1][0] - a[1][0]:+6.0f} +- {np.hypot(a[1][1], b[1][1]):.0f}"
        )
