"""Check 2 of the injection trace: predicted gain of a raw-DN injection through the linearity correction, per bin.
usage: trace2.py TARGET SET UNCAL (an out-of-transit uncal segment of the visit)"""
import json
import sys

import h5py
import glob
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import P, R, VISITS  # noqa: E402
import compare  # noqa: E402

T, SET, UNC = sys.argv[1:4]
REF = "/scratch/imalsky/crds_cache/references/jwst/nircam"
with fits.open(UNC, memmap=False) as h:
    raw = np.median(h["SCI"].data[:200].astype(float), axis=0)  # (ngrp, 64, 2048)
    tf, tg = float(h[0].header["TFRAME"]), float(h[0].header["TGROUP"])
    r0 = int(h[0].header["SUBSTRT2"]) - 1
ny = raw.shape[1]
sb = fits.getdata(f"{REF}/jwst_nircam_superbias_0211.fits", "SCI")[r0:r0 + ny].astype(float)
co = fits.getdata(f"{REF}/jwst_nircam_linearity_0052.fits", "COEFFS")[:, r0:r0 + ny].astype(float)
D = raw - sb[None]
import s12inj3
D = D - s12inj3.refpix_level(D)
ng = D.shape[0]
tgs = tf + tg * np.arange(ng)
k = np.arange(co.shape[0])[:, None, None]
L = np.array([np.sum(co * Dg[None] ** k, axis=0) for Dg in D])
Lp = np.array([np.sum(co[1:] * k[1:] * Dg[None] ** (k[1:] - 1), axis=0) for Dg in D])
M = np.load(f"{R}/{T}/inj_{SET}_model.npz")
s = M["star"]
rho_lf = s * (Lp[-1] * tgs[-1] - Lp[0] * tgs[0]) / (L[-1] - L[0])
# ordinary least squares over the groups, for comparison
wt = tgs - tgs.mean()
rho_ols = s * np.tensordot(wt, Lp * tgs[:, None, None], 1) / np.tensordot(wt, L, 1)
f = glob.glob(f"{P}/data/inhouse_reductions/{T}/nrcalong/Stage3/S3_*/ap*_bg*/*SpecData.h5")[0]
with h5py.File(f, "r") as hh:
    xs, ws = hh["x"][:], hh["wave_1d"][:]
    yc = 5 + float(np.nanmedian(hh["centroid_y"][:]))
ap = (np.abs(np.arange(ny) - yc) <= 5)
rep = json.load(open(f"{R}/{T}/report.json"))
truth = np.array(rep["rowb"]["injection"][SET]["truth"])
C = np.load(f"{R}/{T}/fit/real_ctrl.npz")
wl, wh = C["wave_low"], C["wave_hi"]
print("peak raw counts in last group (DN):", np.nanmax(D[-1][ap][:, xs]))
for nm, rho in (("last-first", rho_lf), ("ols", rho_ols)):
    wts = np.clip(s, 0, None)[ap][:, xs]
    rc = np.nansum(rho[ap][:, xs] * wts, axis=0) / np.nansum(wts, axis=0)
    fl_ = np.nansum(wts, axis=0)
    rb = np.array([np.sum(rc[(ws >= a) & (ws < b)] * fl_[(ws >= a) & (ws < b)]) / np.sum(fl_[(ws >= a) & (ws < b)])
                   for a, b in zip(wl, wh)])
    pred = (rb - 1) * truth
    w = 0.5 * (wl + wh)
    sl, mn, _ = compare.line(w, pred, C["depth_err"])
    print(nm, "rho-1 per bin (1e-3):", np.round((rb - 1) * 1e3, 2))
    print(nm, "predicted rest per bin:", np.round(pred, 1))
    print(nm, "slope %.2f mean %.2f band %.2f" % (sl, mn, compare.band_amp(w, pred, C["depth_err"], VISITS[T]["band"])))
