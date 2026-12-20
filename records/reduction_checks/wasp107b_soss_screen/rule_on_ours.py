"""The survey's spot-window rule applied to OUR white light (information only; the rule reads a paper's record)."""

import glob
import sys

import numpy as np
from astropy.table import Table
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step")
from refit import LD, model, contacts  # noqa: E402

TOP = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_SOSS"
CAD = 32.96


def runs(m):
    idx = np.flatnonzero(m)
    if idx.size == 0:
        return []
    cut = np.flatnonzero(np.diff(idx) > 1)
    return [(idx[a], idx[b]) for a, b in zip(np.r_[0, cut + 1], np.r_[cut, idx.size - 1])]


print("\n=== spot-window rule on our white light (190 s Gaussian, 1.5 x out-of-transit smoothed std, one refit)")
for det in ("order1", "order2"):
    tab = Table.read(
        glob.glob(f"{TOP}/{det}/Stage5_white/S5_*/ap0_bg0/S5_*_Table_Save_white.txt")[0], format="ascii.ecsv"
    )
    t = np.asarray(tab["time"], float)
    y = np.ma.filled(np.ma.asarray(tab["lcdata"], dtype=float), np.nan)
    ok = np.isfinite(y)
    t, y = t[ok], y[ok]
    mask = np.zeros(t.size, bool)
    for it in range(2):
        use = np.logical_not(mask)
        f = least_squares(
            lambda p: y[use] - model(p, t[use], LD[det]), [1.00587, 0.144, 18.0, 89.59, 1.0085, 2e-4], x_scale="jac"
        )
        r = y - model(f.x, t, LD[det])
        sm = gaussian_filter1d(r, 190.0 / CAD)
        c = contacts(f.x[0], f.x[2], f.x[3], f.x[1])
        oot = (t < c[0] - 0.01) | (t > c[3] + 0.01)
        thr = 1.5 * np.std(sm[oot])
        inside = (t > c[0]) & (t < c[3])
        above = inside & (sm > thr)
        below = inside & (sm < -thr)
        pad = int(round(95.0 / CAD))
        mask = np.convolve(above, np.ones(2 * pad + 1), "same") > 0
        print(
            f"  {det} pass {it}: thr {thr * 1e6:.0f} ppm; runs above: "
            + ", ".join(
                f"rows {a}-{b} BMJD {t[a] + 60106:.5f}-{t[b] + 60106:.5f} ({(t[a] - f.x[0]) * 24:+.2f} to "
                f"{(t[b] - f.x[0]) * 24:+.2f} h)"
                for a, b in runs(above)
            )
            + "; runs below: "
            + ", ".join(f"{t[a] + 60106:.5f}-{t[b] + 60106:.5f}" for a, b in runs(below))
        )
