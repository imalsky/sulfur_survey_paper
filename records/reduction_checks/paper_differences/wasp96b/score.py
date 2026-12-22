"""Score seg001 variants against the record's (Zenodo 17065171) light curves in window A.

Each variant's seg001 extraction (integrations 0-75) is joined to the round-2 exoTEDRF 2.3.0 nominal extraction
for 76-151, exoTEDRF's Stage 3 clip (utils.sigma_clip_lightcurves(flux, window=11, thresh=3); the same function in
2.1.0 and 2.3.0) is applied to all 152, and the columns of round 2's clip_replay.py are summed.
Statistics, against the record's curves on the same columns:
  k      depth(variant) - depth(record), ppm, from the flux-weighted column-mean ratio record/variant fitted as
         1 + a + b t + k s(t) (paper orbit, Stagger quadratic), integration 0 dropped
  k_art  the same with the reset-artifact box crossings masked
  dA     mean of the ratio record/variant in window A minus its mean over the other out-of-transit integrations
         (0-65 outside A, 141-151), ppm: 0 means the variant reproduces the record's window A
  dA1    the same against integrations 1-65 outside A only (seg001; valid for variants that change the level)
Errors: moving-block bootstrap of integrations (blocks of 10, 500 draws, the same draws for every variant), on the
statistic and on its paired shift against the control (first NAME).
usage: score.py DET CONTROL=PATH NAME=PATH ...   (PATH: an s2_seg.py npz)
"""
import glob
import json
import sys

import batman
import h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

DET = sys.argv[1]
M.DET = DET
items = [a.split("=", 1) for a in sys.argv[2:]]
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0])
lo, hi = lc["lo"].min(), lc["hi"].max()
cols = x[(wave >= lo) & (wave < hi) & ~np.isin(x, masked)].astype(int)
u = M.stagger_quad([lo], [hi])[0]
h = fits.open(f"{P}/scratch/wasp96b_gap/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
pc, t = h[3].data.astype(float)[:, cols], h[5].data.astype(float)
n = len(t)
tail = np.load(f"{P}/scratch/wasp96b_gap/round2/out/nom_{DET}_det.npz")["flux"]
ypos = np.load(f"{P}/scratch/wasp96b_gap/out/raw/{DET}_E.npz")["ypos"]


def clip(flux, thresh=3, window=11):
    out = np.copy(flux)
    filt = median_filter(flux, (window, 1))
    ii = window // 2
    filt[:ii] = np.median(filt[ii:(ii + window)], axis=0)
    filt[-ii:] = np.median(filt[-(ii + 1 + window):-(ii + 1)], axis=0)
    sd = np.median(np.abs(0.5 * (flux[0:-2] + flux[2:]) - flux[1:-1]), axis=0)
    sd = np.where(sd == 0, np.inf, sd)
    k = np.where(np.abs(flux - filt) / sd > thresh)
    out[k] = filt[k]
    return out


p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p)
tt = t - t.mean()
X = np.vstack([np.ones_like(tt), tt, (1 - tm) / p.rp ** 2]).T
A = np.arange(38, 54) if DET == "nrs1" else np.arange(26, 54)
REF = np.r_[np.setdiff1d(np.arange(1, 66), A), np.arange(141, 152)]
REF1 = np.setdiff1d(np.arange(1, 66), A)  # seg001 only: immune to a level step at the splice
mx = 62 if DET == "nrs1" else 58
el, eu = np.maximum(ypos - 4, 0), np.minimum(ypos + 4, 32)
art = np.zeros((n, len(cols)), bool)
for i in range(min(n, mx - 1)):
    jj = i + 1
    r0, r1 = max(mx - (jj + 2), 0), mx - jj
    art[i] = (r1 > el[cols]) & (r0 < eu[cols])
rng = np.random.default_rng(11)
BL = 10
draws = [np.sort(np.concatenate([np.arange(s, s + BL) for s in rng.choice(n - BL + 1, size=int(np.ceil(n / BL)))])[:n])
         for _ in range(500)]


def ratio_series(c, mask):
    w = np.median(c, 0)
    good = ~mask
    r = (pc / np.median(pc, 0)) / (c / w)
    num = np.where(good, r * w, 0).sum(1)
    den = np.where(good, w, 0).sum(1)
    kw = den / w.sum()
    rr = num / np.where(den > 0, den, np.nan)
    return rr / np.nanmedian(rr[kw > 0.3]), kw > 0.3


def stats(c, idx=None):
    out = []
    for m in (np.zeros_like(art), art):
        r, ok = ratio_series(c, m)
        keep = ok.copy()
        keep[0] = False
        ii = np.arange(n) if idx is None else idx
        ii = ii[keep[ii]]
        coef = np.linalg.lstsq(X[ii], r[ii], rcond=None)[0]
        out.append(coef[2] * 1e6)
    r, ok = ratio_series(c, np.zeros_like(art))
    ii = np.arange(n) if idx is None else idx
    a = np.isin(ii, A)
    b = np.isin(ii, REF)
    out.append((np.mean(r[ii[a]]) - np.mean(r[ii[b]])) * 1e6)
    b1 = np.isin(ii, REF1)
    out.append((np.mean(r[ii[a]]) - np.mean(r[ii[b1]])) * 1e6)
    return np.array(out)


res = {}
for name, path in items:
    head = np.load(path)["flux"]
    full = np.concatenate([head, tail[head.shape[0]:]])
    c = clip(full)[:, cols]
    res[name] = (stats(c), np.array([stats(c, d) for d in draws]))
ctrl = items[0][0]
print(f"{DET}: k, k_art, dA (ppm; MBB error), and paired shift against {ctrl}")
for name, _ in items:
    v, bs = res[name]
    e = np.nanstd(bs, 0)
    line = f"  {name:14s} k {v[0]:+7.1f}+-{e[0]:4.1f}  k_art {v[1]:+7.1f}+-{e[1]:4.1f}  dA {v[2]:+7.1f}+-{e[2]:4.1f}  dA1 {v[3]:+7.1f}+-{e[3]:4.1f}"
    if name != ctrl:
        d = v - res[ctrl][0]
        de = np.nanstd(bs - res[ctrl][1], 0)
        line += f" | shift k {d[0]:+6.1f}+-{de[0]:4.1f}  k_art {d[1]:+6.1f}+-{de[1]:4.1f}  dA {d[2]:+7.1f}+-{de[2]:4.1f}  dA1 {d[3]:+7.1f}+-{de[3]:4.1f}"
    print(line, flush=True)
