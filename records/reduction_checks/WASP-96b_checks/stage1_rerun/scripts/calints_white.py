"""White depth straight from Stage 2 calints (no Stage 3), on the columns of the Stage 4 pub bins, against Stage 4.

usage: calints_white.py VARIANT_TOPDIR(.../WASP-96b)
Columns: those of the Stage 3 SpecData whose wavelength lies inside the pub bins and that Stage 4 does not mask
(STAGE3_COMPLETE masked_columns). Rows: trace +-HW for HW 3, 4, 5 and the 8-row box (-4..+3), trace from the median
frame per column, median-filtered over 21 columns. Pixels flagged DO_NOT_USE in any integration are left out of all
integrations. Fit and limb darkening as measure.py's white light.
"""

import glob
import json
import sys

import h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

top = sys.argv[1]
s3 = sorted(glob.glob(f"{top}/nrs1/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{top}/nrs1/Stage4_pub/*/*/S4_*LCData.h5")[0])
lo, hi = lc["lo"].min(), lc["hi"].max()
cols = x[(wave >= lo) & (wave < hi) & np.logical_not(np.isin(x, masked))]
files = sorted(glob.glob(f"{top}/nrs1/Stage2/S2_*/*calints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols]
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
time = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files])
bad = ((dq & 1) > 0).any(axis=0) | np.logical_not(np.isfinite(sci)).all(axis=0)
sci = np.where(np.isfinite(sci), sci, 0.0)
med = np.median(np.where(bad[None], 0.0, sci), axis=0)
trace = median_filter(np.argmax(med, axis=0), size=21, mode="mirror")
rel = np.arange(sci.shape[1])[:, None] - trace[None, :]
u = M.stagger_quad([lo], [hi])[0]
uw = M.stagger_quad([lo], [hi])[0]
print(f"columns {cols.size}, band {lo:.4f}-{hi:.4f} um")
print(f"Stage 4 white (sum of bins): {M.fit(lc['time'], lc['flux'].sum(axis=0), lc['mask'].any(axis=0), uw):.1f}")
for a, b in ((-3, 3), (-4, 4), (-5, 5), (-4, 3), (-3, 4)):
    sel = (rel >= a) & (rel <= b) & np.logical_not(bad)
    f = np.where(sel[None], sci, 0.0).sum(axis=(1, 2))
    print(f"calints rows {a:+d}..{b:+d}: {M.fit(time, f, np.zeros(f.size, bool), u):.1f}")
