"""Star light in the side columns; size of the change against the published errors; the record's two PICASO models."""
import glob
import sys

import batman
import h5py
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_check")
from level import P, Z

S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky/calints/S2_2026-12-22_wasp39b_miri_lrs_mirimage_run1/"
b, t = [], []
for f in sorted(glob.glob(S + "*calints.fits")):
    with fits.open(f, memmap=False) as h:
        a = np.where(h["DQ"].data[:, 140:393] & 1, np.nan, h["SCI"].data[:, 140:393])
        b.append(np.nanmedian(np.concatenate([a[:, :, 11:25], a[:, :, 48:60]], axis=2), axis=2))
        t.append(np.array(h["INT_TIMES"].data["int_mid_BJD_TDB"]))
        wv = h["WAVELENGTH"].data[140:393, 36]
b, t = np.concatenate(b), np.concatenate(t)
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 59989.8208262, 4.0552842, 0.1457, 11.39, 87.7369, 0.0, 90.0
p.limb_dark, p.u = "quadratic", [0.03, 0.10]
lc = batman.TransitModel(p, t).light_curve(p)
sh = (1 - lc) / (1 - lc).max()
X = np.stack([np.ones(len(t)), t - t.mean(), (t - t.mean()) ** 2, np.exp(-(t - t[0]) / 0.03), -sh], axis=1)[120:]
print("share of the side-column level that dims with the star (%):")
for lo in range(5, 10):
    y = b[120:, (wv >= lo) & (wv < lo + 1)].mean(axis=1)
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ c
    m = len(r) // 60
    red = r[: m * 60].reshape(m, 60).mean(axis=1).std() / (r.std() / 60**0.5)
    e = np.sqrt(np.linalg.inv(X.T @ X)[4, 4]) * r.std() * max(red, 1)
    print(lo, f"{100 * c[4] / c[0] / 0.0215:.1f} +- {100 * e / c[0] / 0.0215:.1f}")

add = {"Eureka!-wasp-39b": [35, 83, 124, 216, 255], "SPARTA-wasp39b": [37, 87, 129, 221, 258], "Tiberius-wasp-39b": [17, 10, 58, 131, 244]}
mod = {}
for k in ("with", "without"):
    d = np.loadtxt(glob.glob(Z + f"/ExtendedFigure3*/models_{k}_SO2*.txt")[0], skiprows=3)
    d = d[np.argsort(d[:, 0])]
    mod[k] = d[:, 0], d[:, 1] * 1e4
    if k == "with":
        mod["same model, SO2 opacity off"] = d[:, 0], d[:, 3] * 1e4
for nm, v in add.items():
    with h5py.File(Z + f"/Figure2_Spectra/spectra/{nm}-spectrum.h5", "r") as h:
        w, y, e = (np.array(h[q][:], float) for q in ("wavelength", "dppm", "dppm_error"))
    g = (w > 5) & (w < 10)
    w, y, e = w[g], y[g], e[g]
    if y.max() < 1000:
        y, e = y * 1e6, e * 1e6
    c = np.interp(w, np.arange(5) + 5.5, v)
    W = 1 / e**2
    cc = c - (W * c).sum() / W.sum()
    print(f"\n{nm}: mean bin error 5-6 {e[w < 6].mean():.0f}, 7-8 {e[(w > 7) & (w < 8)].mean():.0f}, 9-10 {e[w > 9].mean():.0f}; change over its bin error max {np.max(c / e):.2f}; whole-spectrum size sqrt(sum (c/e)^2) = {np.sqrt((c * c * W).sum()):.1f} sigma, {np.sqrt((cc * cc * W).sum()):.1f} after a free offset")
    for sc in (0, 0.8, 1.0, 1.2):
        out = []
        for k, (mw, my) in mod.items():
            m = np.array([my[(mw >= a - 0.125) & (mw < a + 0.125)].mean() for a in w])
            for deg in (0, 1):
                A = np.stack([(w - 7.5) ** q for q in range(deg + 1)], axis=1)
                r = y + sc * c - m
                q = np.linalg.lstsq(A / e[:, None], r / e, rcond=None)[0]
                out.append((((r - A @ q) / e) ** 2).sum())
        print(f"  correction x {sc}: chi2 (offset | offset+slope) with SO2 {out[0]:.1f} | {out[1]:.1f}; SO2 off {out[2]:.1f} | {out[3]:.1f}; best without {out[4]:.1f} | {out[5]:.1f}")
