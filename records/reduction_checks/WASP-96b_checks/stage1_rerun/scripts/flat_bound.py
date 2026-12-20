"""Bound on a flat field's effect: white depth of the calints box sum (rows -4..+4, pub-bin columns) with each pixel
multiplied by a static random factor 1 + e, e ~ N(0, SIGMA), for several draws, minus the unweighted depth.

usage: flat_bound.py VARIANT_TOPDIR SIGMA NDRAW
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

top, sigma, ndraw = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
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
sel = (np.abs(rel) <= 4) & np.logical_not(bad)
u = M.stagger_quad([lo], [hi])[0]
z = np.zeros(time.size, bool)
d0 = M.fit(time, np.where(sel[None], sci, 0.0).sum(axis=(1, 2)), z, u)
rng = np.random.default_rng(1)
dd = []
for _ in range(ndraw):
    w = 1.0 + sigma * rng.standard_normal(sel.shape)
    dd.append(M.fit(time, np.where(sel[None], sci * w[None], 0.0).sum(axis=(1, 2)), z, u) - d0)
print(
    f"unweighted {d0:.1f}; static pixel factors sigma {sigma}: change mean {np.mean(dd):+.2f}, rms {np.std(dd):.2f}, "
    f"max abs {np.max(np.abs(dd)):.2f} ppm over {ndraw} draws"
)
