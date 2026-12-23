"""Probe: per aperture pixel, the pipeline's rate (Stage 1 rateints of the uncut, uninjected cut A) against the raw
slope and against the slope of the linearised counts as s12inj2 computes them. usage: probe2.py TARGET"""
import glob
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import R  # noqa: E402
import s12inj3 as S  # noqa: E402

T = sys.argv[1]
W = f"{R}/probe/work/A"
unc = glob.glob(f"{W}/uncal/*uncal.fits")[0]
rate = fits.getdata(glob.glob(f"{W}/Stage1/S1_*/*rateints.fits")[0], "SCI").astype(float)
with fits.open(unc) as h:
    d = h["SCI"].data.astype(float)
    tf, tg = float(h[0].header["TFRAME"]), float(h[0].header["TGROUP"])
    zf = h["ZEROFRAME"].data.astype(float) if "ZEROFRAME" in h else None
co, sb = S.lin_refs(0, d.shape[2])
x, w, yc, bg_hw, _, _ = S.prod_info(T)
rows = np.arange(d.shape[2 - 0 - 0] if False else d.shape[2])
ap = np.abs(np.arange(d.shape[2]) - yc) <= 5
D = d - sb[None, None]
Lc = S.L(co, D)
ng = d.shape[1]
raw_s = (D[:, -1] - D[:, 0]) / ((ng - 1) * tg)
lin_s = (Lc[:, -1] - Lc[:, 0]) / ((ng - 1) * tg)
xs = np.array(x)
order = np.argsort(w)
print("ref rows 0-3 median raw-superbias per group (DN):", np.round(np.median(D[:, :, :4, 4:-4], axis=(0, 2, 3)), 1))
print("aperture median D per group (DN):", np.round(np.median(D[:, :, ap][:, :, :, xs], axis=(0, 2, 3)), 0))
for k, g in enumerate(np.array_split(order, 6)):
    c = xs[g]
    r = rate[:, ap][:, :, c]
    a = raw_s[:, ap][:, :, c]
    b = lin_s[:, ap][:, :, c]
    ok = np.isfinite(r) & np.isfinite(b)
    print(k, round(float(np.mean(w[g])), 2), "rate/raw", round(float(np.sum(r[ok]) / np.sum(a[ok])), 4),
          "rate/lin", round(float(np.sum(r[ok]) / np.sum(b[ok])), 4))
Dr = D - S.refpix_level(D) if hasattr(S, "refpix_level") else None
Lr = S.L(co, Dr)
lin_r = (Lr[:, -1] - Lr[:, 0]) / ((ng - 1) * tg)
print("aperture median D after the reference level, per group (DN):", np.round(np.median(Dr[:, :, ap][:, :, :, xs], axis=(0, 2, 3)), 0))
for k, g in enumerate(np.array_split(order, 6)):
    c = xs[g]
    r = rate[:, ap][:, :, c]
    b = lin_r[:, ap][:, :, c]
    ok = np.isfinite(r) & np.isfinite(b)
    print(k, round(float(np.mean(w[g])), 2), "rate/lin(ref removed)", round(float(np.sum(r[ok]) / np.sum(b[ok])), 4))
