"""How much the per-column off-trace level in the raw ramps depends on which rows estimate it, and the depth slope
(ppm/um, 20 equal bins over the detector) that a difference between two row choices would make if one reduction
used one and another the other: delta_d = d * delta_bg_ap / F. From uncal, last minus first group, integrations
10-49 of the first segment (median). Units DN per ramp.
usage: sky_rows.py UNCAL SPECDATA DEPTH_PPM LABEL"""
import sys
import numpy as np, h5py
from astropy.io import fits
f, wf, d, label = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
with fits.open(f, memmap=False) as h:
    raw = np.array(h["SCI"].section[10:50, :, :, :], dtype=float)
img = np.median(raw[:, -1] - raw[:, 0], axis=0)
rows = np.arange(img.shape[0])
from scipy.ndimage import median_filter
ycol = np.argmax(median_filter(img, size=(1, 31)), axis=0)
xx = np.arange(img.shape[1]); okc = (xx > 20) & (xx < img.shape[1] - 20)
yc = np.rint(np.polyval(np.polyfit(xx[okc], ycol[okc], 3), xx)).astype(int)[None, :]
rows = rows[:, None]
w = h5py.File(wf, "r"); wave = w["wave_1d"][:]; cols = np.asarray(w["x"][:], int); w.close()
ap = np.abs(rows - yc) <= 4
regions = {"top (y>=yc+9)": rows >= yc + 9, "bottom (y<=yc-9)": rows <= yc - 9, "both, |y-yc|>=9": np.abs(rows - yc) >= 9,
           "both, |y-yc|>=13": np.abs(rows - yc) >= 13, "wings 6-8": (np.abs(rows - yc) >= 6) & (np.abs(rows - yc) <= 8)}
bgs = {k: np.array([np.median(img[m[:, j], j]) if m[:, j].any() else np.nan for j in range(img.shape[1])])[cols] for k, m in regions.items()}
ref = bgs["both, |y-yc|>=9"]
F = (np.where(ap, img, 0).sum(0))[cols] - 9 * ref
good = np.isfinite(wave) & (F > 0.05 * np.nanmedian(F)) & np.all([np.isfinite(b) for b in bgs.values()], axis=0)
edges = np.linspace(wave[good].min(), wave[good].max(), 21)
print(f"{label}: trace rows {yc.min()}-{yc.max()}, rows {img.shape[0]}; flux in 9-row box blue {np.median(F[good][:100]):.0f}, red {np.median(F[good][-100:]):.0f} DN/ramp")
for k, b in bgs.items():
    delta = 9 * (b - ref)
    mids, vals = [], []
    for a, c in zip(edges[:-1], edges[1:]):
        s = good & (wave >= a) & (wave < c)
        mids.append(0.5 * (a + c)); vals.append(d * delta[s].sum() / F[s].sum())
    sl = np.polyfit(mids, vals, 1)[0]
    print(f"  {k:20s}: level median {np.median(b[good]):+.2f} (blue {np.median(b[good][:200]):+.2f}, red {np.median(b[good][-200:]):+.2f}); "
          f"vs |y-yc|>=9: depth change blue {vals[0]:+.1f} red {vals[-1]:+.1f} ppm, slope {sl:+.1f} ppm/um")
