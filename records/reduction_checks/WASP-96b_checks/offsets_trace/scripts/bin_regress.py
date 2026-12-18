"""Per-bin light-curve difference (ours_pub - theirs_pub, grid_fit.csv) against 1/flux and wavelength.

An additive time-constant term b (e- per bin per integration) gives depth * b / F; a fractional cause gives a
constant. Fits diff = a + c * (depth / F) by weighted least squares (weights from the per-bin rms) and reports a,
c (= b) and the predicted additive part at the median flux. Also prints the joint fit over both detectors.

Reads out/grid_fit.csv of this record folder.

usage: bin_regress.py
"""

import glob
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parents[5]
OUT = Path(__file__).resolve().parents[1] / "out"
RED = PAPER / "data/inhouse_reductions/WASP-96b"
g = pd.read_csv(OUT / "grid_fit.csv")
xs, ys, dets = [], [], []
for det in ("nrs1", "nrs2"):
    f = h5py.File(glob.glob(f"{RED}/{det}/Stage4_pub/*/ap4_bg8/*LCData.h5")[0])
    flux = np.nanmedian(np.where(f["mask"][:].astype(bool), np.nan, f["data"][:]), axis=1)
    s = g[g.det == det]
    diff = (s.ours_pub - s.theirs_pub).to_numpy()
    x = s.theirs_pub.to_numpy() / flux
    X = np.vstack([np.ones_like(x), x]).T
    c, *_ = np.linalg.lstsq(X, diff, rcond=None)
    res = diff - X @ c
    cov = np.linalg.inv(X.T @ X) * np.var(res, ddof=2)
    print(
        f"{det}: n {len(x)}, mean diff {diff.mean():+.1f} +- {diff.std() / np.sqrt(len(x)):.1f} ppm; diff = a + b * "
        "depth/F: "
        f"a {c[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm, b {c[1]:+.0f} +- {np.sqrt(cov[1, 1]):.0f} e-; flux "
        f"{flux.min():.0f}-{flux.max():.0f}, "
        f"additive part at median flux {c[1] * np.median(x):+.1f} ppm"
    )
    half = s.lo.to_numpy() < np.median(s.lo)
    print(
        f"    blue half {diff[half].mean():+.1f} +- {diff[half].std() / np.sqrt(half.sum()):.1f}, red half "
        f"{diff[np.logical_not(half)].mean():+.1f} +- "
        f"{diff[np.logical_not(half)].std() / np.sqrt(np.logical_not(half).sum()):.1f} ppm"
    )
    xs.append(x)
    ys.append(diff)
    dets.append(np.full(len(x), det == "nrs2", float))
x, y, d2 = map(np.concatenate, (xs, ys, dets))
X = np.vstack([np.ones_like(x), x]).T
c, *_ = np.linalg.lstsq(X, y, rcond=None)
cov = np.linalg.inv(X.T @ X) * np.var(y - X @ c, ddof=2)
print(
    f"both, one a and one b: a {c[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm, b {c[1]:+.0f} +- {np.sqrt(cov[1, 1]):.0f} "
    "e-"
)
X = np.vstack([np.ones_like(x), x, d2]).T
c, *_ = np.linalg.lstsq(X, y, rcond=None)
cov = np.linalg.inv(X.T @ X) * np.var(y - X @ c, ddof=3)
print(
    f"both, a per detector and one b: a1 {c[0]:+.1f}, a2-a1 {c[2]:+.1f} +- {np.sqrt(cov[2, 2]):.1f}, b {c[1]:+.0f} +- "
    f"{np.sqrt(cov[1, 1]):.0f} e-"
)
