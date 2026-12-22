"""F444W step half only (cache deleted, so no kappa), with the joint two-step significance from the 2x2 bootstrap covariance. (1) Per published bin, the paired depth change of each Pegasus-style arm against
ctrl_opt (frac bins), fitted as offset + line + steps at the amplifier boundaries (columns 1024, 1536), with
moving-block bootstrap errors (L 20, same blocks in all channels). (2) Far-row (rows 76-251) per-amplifier
transit-shaped kappa (DN/s per pixel) over columns 738-2000, and amp-to-amp differences, from the Stage 1 cache.
usage: f444w_step_kappa.py"""
import glob
import sys

import batman
import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts")
import f444w_fit as FF  # noqa: E402

F4 = FF.F4
ITEM = FF.ITEM
z = [np.load(f) for f in sorted(glob.glob(str(ITEM / "spectra" / "f444w" / "seg*.npz")))]
d = xr.open_dataset(glob.glob(f"{F4.TOP}/nrcalong/Stage3/*/ap5_bg15/*SpecData.h5")[0], engine="h5netcdf")
wave, xs = d.wave_1d.values, d.x.values
d.close()
t = np.concatenate([a["time"] for a in z]) + 2400000.5
K = FF.K
o = F4.OURS_ORBIT
S = []
for ch in range(FF.NB):
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", list(FF.U["ourLD"][ch])
    S.append((1 - batman.TransitModel(p, t).light_curve(p)) / 0.077**2)
S = np.array(S)[:, K]
n, L = K.sum(), 20
tl = (t - t[K].mean())[K]
X = [np.column_stack([np.ones(n), tl, -S[c]]) for c in range(FF.NB)]
pinv = [np.linalg.pinv(x) for x in X]
rng = np.random.default_rng(4)
idxs = [(rng.integers(0, n - L + 1, int(np.ceil(n / L)))[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(300)]
col = np.array([xs[np.argmin(np.abs(wave - w))] for w in FF.WM])
w0 = FF.WM - FF.WM.mean()
M = np.column_stack([np.ones(FF.NB), w0, col >= 1024, col >= 1536]).astype(float)
Ml = M[:, :2]
print(f"bins per amp (cols <1024, 1024-1535, >=1536): {(col < 1024).sum()} {((col >= 1024) & (col < 1536)).sum()} {(col >= 1536).sum()}")
print(f"boundary wavelengths: {wave[np.argmin(np.abs(xs - 1024))]:.3f} {wave[np.argmin(np.abs(xs - 1536))]:.3f} um")


def lc(a):
    s = np.concatenate([q[a] for q in z])
    e = np.concatenate([q[a + "e"] for q in z])
    return FF.bins(s, e, wave, True)[0]


base = lc("ctrl_opt")
for a in ("PU0_opt", "PU0_hw9_opt", "PU_norow_opt", "PG0_opt", "Arow_nf_opt", "E4_opt"):
    fl = lc(a)
    r = (fl / np.nanmedian(fl, 1, keepdims=True)) / (base / np.nanmedian(base, 1, keepdims=True))
    r = np.nan_to_num(r[:, K], nan=1.0)
    co = np.array([pinv[c] @ r[c] for c in range(FF.NB)])
    res = np.array([r[c] - X[c] @ co[c] for c in range(FF.NB)])
    dd = co[:, 2] * 1e6
    bd = np.array([[(pinv[c] @ (X[c] @ co[c] + res[c][i]))[2] for c in range(FF.NB)] for i in idxs]) * 1e6
    cs = np.linalg.lstsq(M, dd, rcond=None)[0]
    bs = np.array([np.linalg.lstsq(M, b, rcond=None)[0] for b in bd])
    C = np.cov(bs[:, 2:4].T)
    chi2 = cs[2:4] @ np.linalg.solve(C, cs[2:4])
    from scipy.stats import chi2 as CH, norm
    pv = CH.sf(chi2, 2)
    print(f"{a:13s} steps {cs[2]:+7.1f} {cs[3]:+7.1f} corr {C[0, 1] / np.sqrt(C[0, 0] * C[1, 1]):+.2f} joint chi2 {chi2:.2f} (2 dof) p {pv:.3f} = {norm.isf(pv / 2):.2f} sigma")
