"""Predict the pull of exoTEDRF's scale-achromatic 1/f step from the production deep frame.

usage: k_predict.py DEEPFRAME CENTROIDS OUT_CSV

Per column and order: A = the 35-row box sum about the centroid (exoTEDRF do_box_extraction); the rows the 1/f
step uses are those outside every order's 40-row inner mask (stage1.py lines 1699-1748), split by row parity
(lines 1869-1879). k_med = sum over the aperture rows of the parity median of those rows / A; k_mean the same with
the parity mean. kp = 35 * median of the rows at least 23 rows from every centre / A: the part of the aperture
charge inject_uncal.py leaves unscaled (its SOSS reference level).
"""

import sys

import numpy as np
import pandas as pd
from astropy.io import fits

W_BOX, W_IN, REF_OFF, YMAX = 35, 40, 23, 252


def main() -> None:
    deep = fits.getdata(sys.argv[1], 1).astype(float)  # 'Interpolated' deep frame, DN/s
    c = pd.read_csv(sys.argv[2], comment="#")
    ny, nx = deep.shape
    ys = {k: c[f"ypos o{k}"].to_numpy() for k in (1, 2, 3)}
    mask = np.zeros((ny, nx), bool)
    for k in (1, 2, 3):
        y = ys[k]
        for x in range(nx):
            if np.isfinite(y[x]):
                lo, up = max(int(y[x] - W_IN / 2), 0), min(int(y[x] + W_IN / 2), ny)
                mask[lo:up, x] = True
    rows = np.arange(ny)
    out = []
    for order in (1, 2):
        y = ys[order]
        for x in range(5, nx - 5):
            if not np.isfinite(y[x]):
                continue
            lo, up = y[x] - W_BOX / 2, min(y[x] + W_BOX / 2, ny)
            wts = np.clip(np.minimum(rows + 1, up) - np.maximum(rows, lo), 0, 1)  # partial-pixel weights
            a = np.sum(wts * deep[:, x])
            if a <= 0:
                continue
            free = np.logical_not(mask[:, x])
            free[YMAX:] = False
            m = {}
            for par in (0, 1):
                sel = free & (rows % 2 == par)
                m[par] = (np.median(deep[sel, x]), np.mean(deep[sel, x])) if sel.sum() > 3 else (np.nan, np.nan)
            med_rows = np.array([m[r % 2][0] for r in rows])
            mean_rows = np.array([m[r % 2][1] for r in rows])
            cen = np.array([ys[k][x] for k in (1, 2, 3) if np.isfinite(ys[k][x])])
            ref = (np.min(np.abs(rows[:, None] - np.round(cen)[None, :]), axis=1) >= REF_OFF) & (rows < YMAX)
            kp = W_BOX * np.median(deep[ref, x]) / a if ref.sum() >= 4 else np.nan
            out.append((order, x, a, np.sum(wts * med_rows) / a, np.sum(wts * mean_rows) / a, kp, int(free.sum())))
    d = pd.DataFrame(out, columns=["order", "x", "box_flux", "k_med", "k_mean", "kp_inject", "n_free_rows"])
    d.to_csv(sys.argv[3], index=False, float_format="%.6g")
    for order in (1, 2):
        s = d[d.order == order]
        w = s.box_flux / s.box_flux.sum()
        print(
            f"order {order}: {len(s)} columns; flux-weighted k_med {np.sum(w * s.k_med):.4f}, k_mean "
            f"{np.sum(w * s.k_mean):.4f}, kp {np.nansum(w * s.kp_inject):.4f}; median k_med {s.k_med.median():.4f}, "
            f"k_mean {s.k_mean.median():.4f}, kp {s.kp_inject.median():.4f}"
        )


if __name__ == "__main__":
    main()
