"""Trace the dashed 1 ppm SO2 line of Figure 1 (Crossfield et al. 2025) from a 400 dpi render of page 2."""

import sys
import numpy as np
from PIL import Image

im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
blk = im.sum(axis=2) < 150
X0, X1, Y0, Y1 = 704, 2539, 367, 2098  # frame: Teq 250-2050 K, Z 1000-0.3 x solar


def teq_to_col(t):
    """Pixel column of an equilibrium temperature in K."""
    return X0 + (t - 250.0) / 1800.0 * (X1 - X0)


def row_to_z(r):
    """Metallicity in units of solar at a pixel row."""
    return 10 ** (3 - (r - Y0) / (Y1 - Y0) * np.log10(1000 / 0.3))


def runs(col):
    """Runs of dark pixels in one column, as (first row, last row)."""
    ys = np.where(blk[Y0 + 5 : Y1 - 5, col])[0] + Y0 + 5
    out, start = [], None
    for i, y in enumerate(ys):
        if start is None:
            start = y
        if i == len(ys) - 1 or ys[i + 1] != y + 1:
            out.append((start, y))
            start = None
    return out


def trace(c_start, r_start, step):
    """Follow the dashed line from one column, in steps of `step` columns."""
    pos, track = r_start, {}
    c = c_start
    while X0 + 8 < c < X1 - 8:
        best = None
        for a, b in runs(c):
            mid = 0.5 * (a + b)
            if 4 <= b - a + 1 <= 20 and abs(mid - pos) < 25:
                if best is None or abs(mid - pos) < abs(best - pos):
                    best = mid
        if best is not None:
            pos = best
            track[c] = pos
        c += step
    return track


c0 = int(round(teq_to_col(1000)))
cand = [r for r in runs(c0)]
print("runs at 1000 K:", [(a, b, round(row_to_z(0.5 * (a + b)), 2)) for a, b in cand])
r0 = float(sys.argv[2]) if len(sys.argv) > 2 else None
if r0 is None:
    sys.exit()
tr = trace(c0, r0, 1)
tr.update(trace(c0, r0, -1))
cols = np.array(sorted(tr))
rows = np.array([tr[c] for c in cols])
for t in [
    550,
    600,
    650,
    700,
    750,
    800,
    824,
    831,
    850,
    958,
    993,
    1000,
    1149,
    1150,
    1202,
    1273,
    1288,
    1347,
    1450,
    1451,
    1500,
    1600,
    1635,
    1649,
    1650,
    1750,
    1900,
    2000,
]:
    c = teq_to_col(t)
    r = np.interp(c, cols, rows)
    near = np.min(np.abs(cols - c))
    print(f"Teq {t:5d} K  shoreline Z = {row_to_z(r):6.2f} x solar  (nearest traced col {near:.0f} px away)")
