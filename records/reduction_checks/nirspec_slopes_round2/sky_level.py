"""Total off-trace signal (sky + dark + any additive) per column in the raw NRS2 ramps, against the stellar flux in
a 9-row box on the trace, from uncal (last minus first group, 40 integrations of the first segment). Gives the
depth change if all of it were left in the aperture: delta_d = -d * bg_ap / (F + bg_ap), and its slope (ppm/um).
usage: sky_level.py UNCAL WAVEFILE DEPTH_PPM LABEL   (WAVEFILE: a Stage 3 SpecData with wave_1d and x)"""
import sys
import numpy as np, h5py
from astropy.io import fits
f, wf, d, label = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
with fits.open(f, memmap=False, do_not_scale_image_data=False) as h:
    sci = h["SCI"].section
    ng = h[0].header["NGROUPS"]
    raw = np.array(sci[10:50, :, :, :], dtype=float)  # (nint, ngroup, 32, 2048)
dif = raw[:, -1] - raw[:, 0]  # DN over ng-1 groups
img = np.median(dif, axis=0)
prof = np.median(img[:, 600:1400], axis=1)
yc = int(np.argmax(prof))
rows = np.arange(img.shape[0])
off = (np.abs(rows - yc) >= 9)
bg = np.median(img[off], axis=0)  # per pixel
ap = (np.abs(rows - yc) <= 4)
F = img[ap].sum(0) - ap.sum() * bg
w = h5py.File(wf, "r"); wave = w["wave_1d"][:]; x = w["x"][:]; w.close()
cols = np.asarray(x, int)
bgap = ap.sum() * bg[cols]; Fc = F[cols]
good = np.isfinite(wave) & (Fc > 0.05 * np.nanmedian(Fc))
dd = -d * bgap / (Fc + bgap)
lo, hi = np.nanmin(wave[good]), np.nanmax(wave[good])
edges = np.linspace(lo, hi, 21)
mids, vals = [], []
for a, b in zip(edges[:-1], edges[1:]):
    k = good & (wave >= a) & (wave < b)
    mids.append(0.5 * (a + b)); vals.append(-d * bgap[k].sum() / (Fc[k].sum() + bgap[k].sum()))
mids, vals = np.array(mids), np.array(vals)
sl = np.polyfit(mids, vals, 1)[0]
print(f"{label}: trace row {yc}, ngroups {ng}; off-trace level per pixel (DN per ramp) median {np.median(bg[cols][good]):.2f}, "
      f"blue {np.median(bg[cols][good][:200]):.2f}, red {np.median(bg[cols][good][-200:]):.2f}; "
      f"aperture bg/flux blue {np.median((bgap/Fc)[good][:200]):.2e} red {np.median((bgap/Fc)[good][-200:]):.2e}; "
      f"depth change if all left in: blue {vals[0]:+.1f} red {vals[-1]:+.1f} ppm, slope {sl:+.1f} ppm/um")
