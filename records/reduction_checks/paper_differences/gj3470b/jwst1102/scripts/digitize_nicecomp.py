"""Digitise the Pegasus F322W2 markers of Beatty et al. 2024 Fig. 2 (arXiv source NiceComp.png) and compare them
with Table 3 (the MRT), bin by bin, with the 3.50-3.80 um block (Fig. 7's -20 ppm block, item3 fig7_deconv.log)
against its neighbours.

Method: the axes box (dark frame pixels) gives the pixel scale; x limits 2.4-5.0 um (tick 2.5 sits 1/26 of the width
from the left edge, checked below), y limits 5400-6400 ppm (the frame ends at the outer tick labels). Pegasus F322W2
pixels = colour within a tolerance of the legend marker's colour; the thin error bars are removed by a binary opening
with a disk of radius 6 px; the remaining blobs are the circular markers; each blob centroid is one point. Blobs are
matched to the nearest Table 3 bin centre (within half a bin); a blob merged from two markers is dropped (area test).
usage: digitize_nicecomp.py PNG MRT
"""
import sys

import numpy as np
from PIL import Image
from scipy import ndimage

png, mrt = sys.argv[1], sys.argv[2]
im = np.asarray(Image.open(png).convert("RGB")).astype(float)
H, W, _ = im.shape
top = im[: H // 2]
dark = top.sum(axis=2) < 150
# the frame: the longest dark rows and columns of the upper panel
rows = np.where(dark.sum(axis=1) > 0.6 * W)[0]
cols = np.where(dark.sum(axis=0) > 0.6 * (H // 2) * 0.5)[0]
y_top, y_bot = rows.min(), rows.max()
x_l, x_r = cols.min(), cols.max()
print(f"frame x {x_l}-{x_r}, y {y_top}-{y_bot} (image {W}x{H})")


def px2um(x):
    return 2.4 + (x - x_l) / (x_r - x_l) * 2.6


def py2ppm(y):
    return 6400 - (y - y_top) / (y_bot - y_top) * 1000


# legend marker colour of "Pegasus F322W2" (sampled at the legend marker, pixel (318, 757): RGB 37, 75, 127)
ref = np.array([37.0, 75.0, 127.0])
print("legend colour", ref)
mask = np.zeros(dark.shape, bool)
inner = (slice(y_top + 3, y_bot - 3), slice(x_l + 3, x_r - 3))
mask[inner] = np.sqrt(((top[inner] - ref) ** 2).sum(axis=2)) < 12
# exclude the legend boxes
mask[int(y_bot - 0.27 * (y_bot - y_top)):, : x_l + int(0.23 * (x_r - x_l))] = False
yy, xx = np.mgrid[-6:7, -6:7]
disk = xx**2 + yy**2 <= 36
op = ndimage.binary_opening(mask, structure=disk)
lab, n = ndimage.label(op)
idx = np.arange(1, n + 1)
area = ndimage.sum(op, lab, idx)
cy, cx = np.array(ndimage.center_of_mass(op, lab, idx)).T
med_area = np.median(area)
print(f"{n} blobs, median area {med_area:.0f} px")
T = np.genfromtxt(mrt, skip_header=0, invalid_raise=False, usecols=(0, 1, 2, 3))
T = T[np.isfinite(T).all(axis=1) & (T[:, 0] > 2) & (T[:, 0] < 4.5)]
lo, hi, dep, err = T.T
mid = 0.5 * (lo + hi)
wum, ppm = px2um(cx), py2ppm(cy)
fig = np.full(len(mid), np.nan)
for k in range(n):
    if not (0.6 * med_area < area[k] < 1.5 * med_area):
        continue
    j = np.argmin(np.abs(mid - wum[k]))
    if abs(mid[j] - wum[k]) < 0.0075:
        fig[j] = ppm[k] if np.isnan(fig[j]) else np.nan
ok = np.isfinite(fig)
d = fig - dep
print(f"matched {ok.sum()} of {len(mid)} bins; tick check: x(2.5 um) predicted pixel {x_l + (x_r - x_l) / 26:.0f}")
print(f"figure - Table 3: median {np.nanmedian(d):+.1f}, rms about median {np.nanstd(d - np.nanmedian(d)):.1f} ppm")
blk = (lo >= 3.4999) & (hi <= 3.8001)
nb = ((lo >= 3.35) & (lo < 3.4999)) | ((lo >= 3.8001) & (hi <= 3.9501))
for name, m in (("3.50-3.80 block", blk), ("neighbours 3.35-3.50 and 3.80-3.95", nb), ("all other", ~blk)):
    v = d[m & ok]
    print(f"{name}: n {len(v)} mean {v.mean():+.1f} +- {v.std(ddof=1) / np.sqrt(len(v)):.1f} ppm")
v1, v2 = d[blk & ok], d[nb & ok]
print(f"block minus neighbours: {v1.mean() - v2.mean():+.1f} +- {np.hypot(v1.std(ddof=1) / np.sqrt(len(v1)), v2.std(ddof=1) / np.sqrt(len(v2))):.1f} ppm")
v3 = d[~blk & ok]
print(f"block minus all other bins: {v1.mean() - v3.mean():+.1f} +- {np.hypot(v1.std(ddof=1) / np.sqrt(len(v1)), v3.std(ddof=1) / np.sqrt(len(v3))):.1f} ppm")
for b in (20, 23):
    print(f"bin {b} {lo[b]:.3f}: Table 3 {dep[b]:.0f}, figure {fig[b]:.1f}, figure - Table 3 {d[b]:+.1f}")
np.savetxt(sys.stdout, np.c_[lo, hi, dep, fig, d], fmt="%.3f %.3f %.0f %.1f %+.1f", header="lo hi table3 figure fig-table3")
