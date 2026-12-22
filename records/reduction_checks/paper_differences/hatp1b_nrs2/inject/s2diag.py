"""Pedestal-held injection at Stage 2 (rates, seg001): is the excess dip already in the calints, before Stage 3?

Per column and full-transit integration, ratio of injected to control for: the aperture sum (rows trace +- 4) with no
background subtraction, with the background as the median of rows >= 10 from the trace (the injection's own
definition), and as the mean of rows more than 8 from the trace (Stage 3's bg_hw 8). Recovery error = (ratio - 1) /
(f - 1) - 1. Also the in-transit change of the off-trace level itself.
usage: s2diag.py CTRL_S2DIR INJ_S2DIR INJECT_JSON
"""
import glob
import json
import sys

import batman
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

ctrl = sorted(glob.glob(f"{sys.argv[1]}/*seg001*calints.fits"))[0]
inj = sorted(glob.glob(f"{sys.argv[2]}/*seg001*calints.fits"))[0]
meta = json.load(open(sys.argv[3]))
with fits.open(ctrl) as h:
    c = h["SCI"].data.astype(np.float64)
    dq = h["DQ"].data
    t = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], np.float64)
with fits.open(inj) as h:
    a = h["SCI"].data.astype(np.float64)
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = meta["t0_mjd"], meta["per"], meta["rp_inj"], meta["a"], 90.0, 0.0, 90.0
p.limb_dark, p.u = "uniform", []
f = batman.TransitModel(p, t).light_curve(p)
full = np.flatnonzero(f <= f.min() + 1e-9)
med = np.nanmedian(c[:100], axis=0)
trace = np.rint(median_filter(np.nanargmax(np.nan_to_num(med, nan=-1e9), axis=0).astype(float), size=51, mode="nearest")).astype(int)
rows = np.arange(c.shape[1])[:, None]
off = np.abs(rows - trace[None])
ap = off <= 4
far = off >= 10
s3bg = off > 8
bands = [(150, 500), (500, 900), (900, 1300), (1300, 1700), (1700, 1990)]


def ext(img, bgmask, stat):
    if bgmask is None:
        b = 0
    else:
        v = np.where(bgmask, img, np.nan)
        b = np.nanmedian(v, axis=0) if stat == "median" else np.nanmean(v, axis=0)
    return np.nansum(np.where(ap, img - b, 0), axis=0)


for name, bgmask, stat in (("no background", None, None), ("bg median rows >= 10", far, "median"), ("bg mean rows > 8", s3bg, "mean"),
                           ("bg median rows > 8", s3bg, "median")):
    r = np.array([ext(a[i], bgmask, stat) / ext(c[i], bgmask, stat) for i in full])
    eps = (np.nanmedian(r, axis=0) - 1) / (f.min() - 1) - 1
    print(f"{name:22s}: recovery error by column band " + "  ".join(f"{np.nanmedian(eps[lo:hi]):+.4f}" for lo, hi in bands))
for name, m in (("rows >= 10", far), ("rows 9", off == 9), ("aperture", ap)):
    dlev = np.array([np.nanmedian(np.where(m, a[i] - c[i], np.nan), axis=0) for i in full])
    lev = np.array([np.nanmedian(np.where(m, c[i], np.nan), axis=0) for i in full])
    print(f"{name:10s}: control level (median per pixel) " + " ".join(f"{np.nanmedian(lev[:, lo:hi]):+.3f}" for lo, hi in bands)
          + " | injected minus control " + " ".join(f"{np.nanmedian(dlev[:, lo:hi]):+.4f}" for lo, hi in bands))
