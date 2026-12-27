"""Depths from the raw counts with the detector corrections added by hand, one after another. byhand.py ROOT (bins, orbit, limb darkening, replica depths)"""
import glob
import json
import sys

ROOT = sys.argv[1]
sys.path.insert(0, ROOT + "/code/reduction_pipeline")
import compare, least_squares_fit, reduce  # noqa: F401

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import h5py
import lib as L
import numpy as np
from astropy.io import fits

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
C = "/scratch/imalsky/crds_cache/references/jwst/nirspec/jwst_nirspec_"
U = np.concatenate([fits.getdata(W + f"uncal/jw03231001001_04102_00001-seg00{k}_nrs2_uncal.fits", "SCI").astype(np.float32) for k in (4, 5)])
sb = np.nan_to_num(fits.getdata(C + "superbias_0429.fits", "SCI"))
rows = slice(969 - 895, 969 - 895 + 32)  # the subarray inside the 260-row reference
co = fits.getdata(C + "linearity_0023.fits", "COEFFS")[:, rows]
ldq = fits.getdata(C + "linearity_0023.fits", "DQ")[rows]
unusable = (ldq & 1048576 > 0) | np.logical_not(np.isfinite(co).all(0))  # NO_LIN_CORR
co = np.where(unusable, np.array([0, 1, 0, 0, 0.0])[:, None, None], co).astype(np.float32)
v = L.our_visit("LTT9779b", "nrs2")
n = len(v["time"])
assert n == len(U), (n, len(U))
tr = np.load(W + "raw_trace.npy")
dist = abs(np.arange(32)[:, None] - tr[None, :])
h = h5py.File(glob.glob(ROOT + "/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*SpecData.h5", recursive=True)[-1], "r")
wv = h["wave_1d"][()]
x = h["x"][()].astype(int)
rec = glob.glob(ROOT + "/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*.json", recursive=True)
bad = set(json.load(open(rec[0]))["masked_columns"]) if rec else set()
rep = np.load(ROOT + "/final.npz")["their window 147-1665, glitch out"]
idx = np.arange(n)
m0 = (idx < 147) | (idx > 1665) | np.isin(idx, [856, 857])


def lin(S):
    out = np.zeros_like(S)
    for c in co[::-1]:
        out = out * S + c
    return out


def ols(S):
    t = np.arange(7) - 3.0
    return np.tensordot(S, t / (t @ t), (1, 0)) * 6


def cds(S):
    return S[:, 6] - S[:, 0]


def depths(I, hw=4, lim=8):
    J = I - np.nanmedian(np.where((dist > lim)[None], I, np.nan), 1)[:, None, :]
    med = np.median(J, 0)
    s = 1.4826 * np.median(abs(J - med), 0)
    J = np.where(abs(J - med) > 5 * s, med, J)
    col = np.where((dist <= hw)[None], J, 0).sum(1)
    F = np.array([col[:, [c for c, l in zip(x, wv) if lo <= l < hi and c not in bad and c - 5 not in bad]].sum(1) for lo, hi in zip(v["lo"], v["hi"])])
    r = F / np.median(F, 1)[:, None]
    q = np.array([np.median(r[:, max(0, k - 15) : k + 16], 1) for k in range(n)]).T
    sg = 1.4826 * np.median(abs(r - q), 1)[:, None]
    return L.fit_all(v["time"], F, np.sqrt(abs(F)), (abs(r - q) > 5 * sg) | m0[None], v["orbit"], v["ld"])[:2]


S = U - sb
print("counts above bias on the trace, first and last readout, by column", [(int(c), round(float(np.median(S[:, 0, int(tr[c]), c]))), round(float(np.median(S[:, 6, int(tr[c]), c])))) for c in (200, 600, 1000, 1400, 1800)], flush=True)
print("pixels with no linearity correction on the trace", int(unusable[dist <= 4].sum()))
Lc = lin(S)
w = v["wave"]
res = {}
for name, I in (("raw, last minus first", cds(U)), ("raw, slope of 7", ols(U)), ("linearised, last minus first", cds(Lc)), ("linearised, slope of 7", ols(Lc))):
    for hw in (4, 2):
        d, e = depths(I, hw)
        res[f"{name}|{hw}"] = np.array([d, e])
        for rn, ref, re in (("published", v["d_pub"], v["e_pub"]), ("replica", rep[0], rep[1])):
            y = (d - ref) * 1e6
            p, Cv = np.polyfit(w, y, 1, w=1e-6 / np.hypot(e, re), cov=True)
            print(f"{name:30s} box {hw} minus {rn:9s} mean {y.mean():+6.1f} slope {p[0]:+6.1f} +- {Cv[0, 0] ** 0.5:4.1f} about line {(y - np.polyval(p, w)).std():5.1f}", flush=True)
np.savez(W + "byhand.npz", **res)
