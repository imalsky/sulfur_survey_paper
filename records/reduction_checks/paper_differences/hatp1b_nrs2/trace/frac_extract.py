"""HAT-P-1b NRS2: box extraction centred on integer rows against fractional-pixel apertures, one code, one change.

Input: Stage 2 calints (production settings, flat and photom skipped) of the control tree. Trace y_c(x): degree-4
polynomial through the per-column centroids of the median frame. Background: per integration and column, median of
rows more than BG_HW from y_c (good DQ). Aperture of half-width HW: 'int' takes rows round(y_c)-HW..round(y_c)+HW
with weight 1 (what a straightened frame with a fixed aperture row does); 'frac' takes [y_c-HW-0.5, y_c+HW+0.5] with
partial-pixel weights at both edges. Same width, same pixels otherwise. Flagged pixels in the aperture are filled
from the median-frame profile scaled to the column's good pixels. Writes SpecData-like files (stdspec, stdvar) for
boot.py's 'binned:<file>:box'.
usage: frac_extract.py S2DIR OUTDIR
"""
import glob
import os
import sys

import h5py
import numpy as np
from astropy.io import fits

S2, OUT = sys.argv[1], sys.argv[2]
PROD = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/nrs2/Stage3/S3_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5"
X0, X1, Y0, Y1 = 5, 2040, 1, 30  # production xwindow, ywindow
BG_HW, HWS = 8, (3, 4, 5)
files = sorted(glob.glob(f"{S2}/*calints.fits"))
assert len(files) == 3, files
sci, err, dq, tm = [], [], [], []
for f in files:
    with fits.open(f) as h:
        sci.append(h["SCI"].data[:, Y0:Y1, X0:X1].astype(np.float64))
        err.append(h["ERR"].data[:, Y0:Y1, X0:X1].astype(np.float64))
        dq.append(h["DQ"].data[:, Y0:Y1, X0:X1])
        tm.append(np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], np.float64))
sci, err, dq, tm = (np.concatenate(a) for a in (sci, err, dq, tm))
bad = (dq & 1).astype(bool) | np.logical_not(np.isfinite(sci)) | np.logical_not(np.isfinite(err))
with h5py.File(PROD, "r") as h:
    wave, xp, tprod = h["wave_1d"][:].astype(float), h["x"][:], h["time"][:].astype(float)
assert np.array_equal(xp, np.arange(X0, X1)) and len(tm) == len(tprod) and np.allclose(tm, tprod, atol=1e-8)
nint, ny, nx = sci.shape
rows = np.arange(ny, dtype=float)[:, None]
med = np.nanmedian(np.where(bad, np.nan, sci), axis=0)
pk = np.nanargmax(np.nan_to_num(med, nan=-np.inf), axis=0)
win = np.abs(rows - pk[None]) <= 3
mm = np.where(win, np.clip(np.nan_to_num(med), 0, None), 0)
cen = (mm * rows).sum(0) / mm.sum(0)
flux = mm.sum(0)
cols = np.arange(nx)
ok = flux > np.percentile(flux, 20)
coef = np.polyfit(cols[ok], cen[ok], 4, w=np.sqrt(flux[ok]))
yc = np.polyval(coef, cols)
resid = cen[ok] - yc[ok]
bgmask = np.abs(rows - yc[None]) > BG_HW
sub = np.empty_like(sci)
for i in range(nint):
    b = np.where(bgmask & np.logical_not(bad[i]), sci[i], np.nan)
    sub[i] = sci[i] - np.nanmedian(b, axis=0)[None]
prof = np.clip(np.nan_to_num(np.nanmedian(np.where(bad, np.nan, sub), axis=0)), 0, None)
os.makedirs(OUT, exist_ok=True)
log = [f"trace fit: rms of centroid about the polynomial {resid.std():.3f} px; y_c {yc.min():.2f}-{yc.max():.2f} (rows from y={Y0})"]
for hw in HWS:
    lo, hi = yc - hw - 0.5, yc + hw + 0.5
    wfrac = np.clip(np.minimum(rows + 0.5, hi[None]) - np.maximum(rows - 0.5, lo[None]), 0, 1)
    rc = np.rint(yc)
    wint = (np.abs(rows - rc[None]) <= hw).astype(float)
    for name, w in (("int", wint), ("frac", wfrac)):
        inside = (lo >= -0.5) & (hi <= ny - 0.5) & (rc - hw >= 0) & (rc + hw <= ny - 1)
        assert np.allclose(w.sum(0)[inside], 2 * hw + 1)
        spec = np.empty((nint, nx))
        var = np.empty((nint, nx))
        for i in range(nint):
            g = np.logical_not(bad[i])
            pw = (prof * w).sum(0)
            pg = (prof * w * g).sum(0)
            scale = np.where(pg > 0, pw / np.where(pg > 0, pg, 1), np.nan)  # fill flagged pixels from the profile
            spec[i] = (np.where(g, sub[i], 0) * w).sum(0) * scale
            var[i] = (np.where(g, err[i], 0) ** 2 * w**2).sum(0) * scale**2
        spec[:, np.logical_not(inside)] = np.nan
        var[:, np.logical_not(inside)] = np.nan
        fn = f"{OUT}/{name}_hw{hw}_SpecData.h5"
        with h5py.File(fn + ".tmp", "w") as h:
            h["wave_1d"], h["x"], h["time"] = wave, xp, tm
            h["stdspec"], h["stdvar"] = spec.astype(np.float32), var.astype(np.float32)
            h["optspec"], h["opterr"] = spec.astype(np.float32), np.sqrt(var).astype(np.float32)
            h["optmask"] = np.zeros(spec.shape, np.int8)
            h["yc"] = yc
        os.replace(fn + ".tmp", fn)
        log.append(f"{name} hw{hw}: columns with the aperture inside the window {inside.sum()} of {nx}; median column flux {np.nanmedian(spec):.1f}, flagged-filled fraction {np.mean(bad[:, np.abs(rows - yc[None]) <= hw]):.4f}")
with open(f"{OUT}/frac_extract.log", "w") as fh:
    fh.write("\n".join(log) + "\n")
print("\n".join(log))
