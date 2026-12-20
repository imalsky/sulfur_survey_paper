"""Refits with the T3 bump, the T2 dip, or both left out (scratch diagnostic)."""

import glob
import sys

import numpy as np
from astropy.table import Table
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/c02a19f/code/reduction_pipeline")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step")
from white_fit import step_sigma  # noqa: E402
from refit import LD, model  # noqa: E402

TOP = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_SOSS"
print("\n=== masked refits (fixed ExoTiC-LD, free orbit)")
for det in ("order1", "order2"):
    tab = Table.read(
        glob.glob(f"{TOP}/{det}/Stage5_white/S5_*/ap0_bg0/S5_*_Table_Save_white.txt")[0], format="ascii.ecsv"
    )
    t = np.asarray(tab["time"], float)
    y = np.ma.filled(np.ma.asarray(tab["lcdata"], dtype=float), np.nan)
    for tag, wins in (
        ("none", []),
        ("T3 bump 1.0390-1.0500", [(1.0390, 1.0500)]),
        ("T2 dip 0.9600-0.9660", [(0.9600, 0.9660)]),
        ("both", [(0.9600, 0.9660), (1.0390, 1.0500)]),
    ):
        keep = np.isfinite(y)
        for lo, hi in wins:
            keep &= ~((t >= lo) & (t < hi))
        f = least_squares(
            lambda p: y[keep] - model(p, t[keep], LD[det]), [1.00587, 0.144, 18.0, 89.59, 1.0085, 2e-4], x_scale="jac"
        )
        r = y[keep] - model(f.x, t[keep], LD[det])
        s = step_sigma(r)
        i = int(np.nanargmax(s))
        tk = t[keep]
        near_t2 = np.nanmax(s[(tk > 0.950) & (tk < 0.970)])
        print(
            f"  {det} mask {tag:22s}: n_out={np.isfinite(y).sum() - keep.sum():3d} rp={f.x[1]:.5f} t0={f.x[0]:.6f} "
            f"max {s[i]:.2f} at t={tk[i]:.5f}; max near T2 {near_t2:.2f}"
        )
