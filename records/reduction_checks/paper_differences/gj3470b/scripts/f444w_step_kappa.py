"""F444W prediction test, second half. (1) Per published bin, the paired depth change of each Pegasus-style arm against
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
    cs, cl = np.linalg.lstsq(M, dd, rcond=None)[0], np.linalg.lstsq(Ml, dd, rcond=None)[0]
    bs = np.array([np.linalg.lstsq(M, b, rcond=None)[0] for b in bd])
    bl = np.array([np.linalg.lstsq(Ml, b, rcond=None)[0] for b in bd])
    es, el = bs.std(0), bl.std(0)
    # chi2 of the residuals about each model, with the bootstrap per-bin scatter as error
    sb = bd.std(0)
    chis = np.sum(((dd - M @ cs) / sb) ** 2)
    chil = np.sum(((dd - Ml @ cl) / sb) ** 2)
    print(f"{a:13s} line only: slope {cl[1]:+7.1f} +- {el[1]:5.1f} | line+steps: slope {cs[1]:+7.1f} +- {es[1]:5.1f} "
          f"step1024 {cs[2]:+7.1f} +- {es[2]:5.1f} step1536 {cs[3]:+7.1f} +- {es[3]:5.1f} | chi2 line {chil:.1f} steps {chis:.1f} (72 bins)")

# far-row kappa per amplifier
y = np.arange(256)[:, None]
far = ((y >= 76) & (y <= 251)) * np.ones((1, 2048), bool)
amps = [(738, 1024), (1024, 1536), (1536, 2000)]


def cmed(v):
    v = v[np.isfinite(v)]
    m, s = np.median(v), np.std(v)
    return np.median(v[np.abs(v - m) < 3 * s])


vals, ts = [], []
for f in sorted(glob.glob(f"{ITEM}/cache/f444w/seg*.npz")):
    c = np.load(f)
    s = c["sci"]
    ts.append(c["time"])
    vals.append(np.array([[cmed(fr[:, a:b][far[:, a:b]]) for fr in s] for a, b in amps]).T)
tt = np.concatenate(ts) + 2400000.5
assert np.max(np.abs(tt - t)) < 1e-6
p = batman.TransitParams()
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", [0.15, 0.2]
tr = batman.TransitModel(p, t).light_curve(p) - 1
tr = tr / tr.min()
Xk = np.column_stack([np.ones(n), tl, tr[K]])
pk = np.linalg.pinv(Xk)
idk = [(rng.integers(0, n - L + 1, int(np.ceil(n / L)))[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(1000)]


def kap(v):
    co = pk @ v
    r = v - Xk @ co
    return co[2], np.std([(pk @ (Xk @ co + r[i]))[2] for i in idk]), co[0]


v = np.concatenate(vals)[K]
for j, (a, b) in enumerate(amps):
    kk, e, lev = kap(v[:, j])
    print(f"far amp cols {a}-{b}: level {lev:+.4f} kappa {kk:+.5f} +- {e:.5f} DN/s/pix")
for i, j in ((0, 1), (1, 2), (0, 2)):
    kk, e, _ = kap(v[:, i] - v[:, j])
    print(f"far amp{i + 1} - amp{j + 1}: kappa {kk:+.5f} +- {e:.5f} ({kk / e:+.2f} sigma)")
