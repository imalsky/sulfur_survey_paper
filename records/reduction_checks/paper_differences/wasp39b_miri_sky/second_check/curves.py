"""Own test of (b) and the Tiberius flat: published curves against plain and corrected re-extractions of the same photons."""
import glob
import os
import sys

import batman
import h5py
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_check")
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
Z = P + "/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky/calints/S2_2026-12-22_wasp39b_miri_lrs_mirimage_run1/"
R = slice(140, 393)
with fits.open("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits") as h:
    print("flat", h["SCI"].data.shape)
    flat = h["SCI"].data.astype(float)[..., :, :]
flat = flat[R] if flat.shape[0] == 416 else None
print("flat over columns 11-59, row-normalised: rms %.3f; column means (%%):" % np.nanstd(flat[:, 11:60] / np.nanmean(flat[:, 11:60], axis=1, keepdims=True)))
print(np.round(100 * (np.nanmedian(flat[:, 11:60] / np.nanmean(flat[:, 11:60], axis=1, keepdims=True), axis=0) - 1), 2))

sc, t = [], []
for f in sorted(glob.glob(S + "*calints.fits")):
    with fits.open(f, memmap=False) as h:
        a = h["SCI"].data[:, R].astype(np.float32)
        a[(h["DQ"].data[:, R] & 1) == 1] = np.nan
        sc.append(a)
        t.append(np.array(h["INT_TIMES"].data["int_mid_BJD_TDB"]))
        wave = h["WAVELENGTH"].data[R].astype(float)
x, t = np.concatenate(sc), np.concatenate(t)
del sc
n = len(t)
wv = wave[:, 36]
med = np.nanmedian(x, axis=0)
frac = np.isnan(x).mean(axis=0)
for i in range(x.shape[1]):
    v = x[:, i]
    k = n - n % 21
    b = np.nanmedian(v[:k].reshape(-1, 21, 72), axis=1)
    tt = np.arange(len(b)) * 21 + 10
    for c in range(9, 63):
        if frac[i, c] > 0.1:
            v[:, c] = np.nan
            continue
        m = np.interp(np.arange(n), tt, np.nan_to_num(b[:, c]))
        r = v[:, c] - m
        q = ~(np.abs(r) < 5 * 1.4826 * np.nanmedian(np.abs(r)))
        v[q, c] = m[q]
d = np.load(P + "/data/miri_blank_skies/blank_skies.npz")
use = (d["n_groups"] >= 50) & (d["n_groups"] <= 200)
blanks = d["sky"][use][:, R].astype(float)
iobs2 = list(d["name"][use]).index("jw02783002001_03103_00001")


def bgfit(img, s, line):
    """Side-window fit per row for [n, row, col]; returns the value at every column [n, row, col]."""
    xx = np.arange(72.0)
    g = s[None, None] & np.isfinite(img)
    y = np.where(g, img, 0)
    if not line:
        return (y.sum(-1) / g.sum(-1))[..., None] * np.ones(72)
    xc = xx - 36
    S0, S1, S2 = g.sum(-1), (g * xc).sum(-1), (g * xc**2).sum(-1)
    T0, T1 = y.sum(-1), (y * xc).sum(-1)
    dt = S0 * S2 - S1**2
    A, B = (T0 * S2 - T1 * S1) / dt, (S0 * T1 - S1 * T0) / dt
    return A[..., None] + B[..., None] * xc


def geometry(kind):
    s = np.zeros(72, bool)
    if kind.startswith("Eureka"):
        s[11:25] = s[48:60] = True
        return s, np.arange(31, 41), False, False
    if kind.startswith("SPARTA"):
        s[10:25] = s[47:62] = True
        return s, np.arange(31, 42), False, False
    s[14:24] = s[48:58] = True
    return s, np.arange(32, 40), True, True


LO = np.arange(28) * 0.25 + 5


def extract(kind):
    s, ap, line, raw = geometry(kind)
    fl = flat if raw else np.ones_like(flat)
    fl = np.where(np.isfinite(fl) & (fl > 0.2), fl, np.nan)
    img = x * fl[None].astype(np.float32)
    bg = bgfit(img, s, line)
    ex = blanks * fl[None]
    ex = ex / bgfit(ex, s, line) - 1
    exm = np.nanmedian(ex, axis=0)
    one = np.concatenate([exm[None], ex])
    one = np.where(np.isfinite(one), one, np.nanmedian(one[:, :, ap], axis=2, keepdims=True))
    bgm = np.median(bg, axis=0)
    sub = (img - bg)[:, :, ap]
    m = np.nanmedian(sub, axis=0)
    bad = ~np.isfinite(m)
    pr = np.where(bad, 0, m)
    full = pr.copy()
    for j in range(len(ap)):
        g = np.isfinite(m[:, j])
        full[:, j] = np.interp(np.arange(m.shape[0]), np.where(g)[0], m[g, j])
    star = full.sum(axis=1)
    p = np.clip(full, 0, None) / np.clip(full, 0, None).sum(axis=1, keepdims=True)
    if kind.startswith("Tib"):
        fill = np.where(bad[None], full[None] * (np.nansum(sub, axis=2) / np.nansum(np.where(bad, np.nan, full), axis=1))[:, :, None], sub)
        spec = fill.sum(axis=2)
        lo = lambda e: (e[:, ap] * bgm[:, ap]).sum(axis=1)
        left = lambda e: np.einsum("rc,trc->tr", e[:, ap], bg[:, :, ap])
    else:
        V = full + bgm[:, ap] + 1.0
        w = np.where(bad, 0, p / V)
        nm = (w * p).sum(axis=1)
        spec = np.einsum("rc,trc->tr", w, np.nan_to_num(sub)) / nm
        lo = lambda e: (w * e[:, ap] * bgm[:, ap]).sum(axis=1) / nm
        left = lambda e: np.einsum("rc,trc->tr", w * e[:, ap], bg[:, :, ap]) / nm
    ch = [np.where((wv >= a) & (wv < a + 0.25))[0] for a in LO]
    plain = np.array([spec[:, c].mean(axis=1) for c in ch])
    corr = np.array([(spec - left(one[0]))[:, c].mean(axis=1) for c in ch])
    allf = np.array([[lo(e)[c].mean() / star[c].mean() for c in ch] for e in one])
    return plain, corr, allf


p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 59989.8208262, 4.0552842, 0.1457, 11.39, 87.7369, 0.0, 90.0
p.limb_dark, p.u = "quadratic", [0.03, 0.10]


def depth(tt, y, block=60, nb=200, first=0):
    lc = batman.TransitModel(p, tt).light_curve(p)
    sh = (1 - lc) / (1 - lc).max()
    X = np.stack([np.ones(len(tt)), (tt - tt.mean()) / np.ptp(tt), np.exp(-(tt - 59989.63) / 0.03), -sh], axis=1)[first:]
    y = y[:, first:]
    g = np.isfinite(y)
    y = np.where(g, y, np.nanmedian(y, axis=1, keepdims=True))
    r = np.zeros_like(y)
    for _ in range(3):
        G = np.linalg.pinv(X)
        c = y @ G.T
        r = y - c @ X.T
        s = 1.4826 * np.median(np.abs(r), axis=1, keepdims=True)
        y = np.where(np.abs(r) > 5 * s, c @ X.T, y)
    rng = np.random.default_rng(1)
    m = len(X)
    sims = []
    for _ in range(nb):
        j = (rng.integers(0, m - block, m // block + 1)[:, None] + np.arange(block)).ravel()[:m]
        sims.append(r[:, j] @ G[3])
    return c[:, 3] / c[:, 0] * 1e6, np.array(sims) / c[:, 0] * 1e6


def published(kind):
    f = Z + "/Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/"
    if kind == "Tiberius":
        with h5py.File(f + "Tiberius_reduction-spectroscopic-light-curves.h5", "r") as h:
            return h["time"][:], h["wb_flux"][:].astype(float), h["central_wavelength"][:]
    nm = "Eureka!" if kind == "Eureka" else "SPARTA"
    with h5py.File(f + nm + "_reduction-spectroscopic-light-curves.h5", "r") as h:
        return h["time"][:], np.array([h[f"f_{i:04d}"][:] for i in range(28)]), np.array([h[f"w_{i:04d}"][()] for i in range(28)])


for kind in ("Eureka", "SPARTA", "Tiberius", "Tiberius-with-flat"):
    if kind == "Tiberius-with-flat":
        keepg = geometry
        geometry = lambda k: (*keepg("Tiberius")[:3], False)
        plain, corr, allf = extract("Tib")
        geometry = keepg
    else:
        plain, corr, allf = extract(kind)
    ff = np.array([[f[4 * b : 4 * b + 4].mean() for b in range(5)] for f in allf])
    ppm = 21500 * ff / (1 - ff)
    print(f"\n=== {kind}: d f/(1-f), 5 bands: median blank {np.round(ppm[0])}; sd of single blanks {np.round(ppm[1:].std(axis=0, ddof=1))}; obs 2 {np.round(ppm[1 + iobs2])}")
    a, sa = depth(t, plain, first=120)
    b, sb = depth(t, corr, first=120)
    print("   depth(corrected) - depth(plain), light curves:", np.round([(b - a)[4 * q : 4 * q + 4].mean() for q in range(5)]))
    if kind == "Tiberius-with-flat":
        continue
    tp, fp, wp = published(kind)
    if tp[0] < 3e5 and tp[0] > 2.9e5:
        tp = tp + 2160000.0
    if tp[0] > 2e6:
        tp = tp - 2400000.5
    print("   published times", tp[0], tp[-1], "wavelengths", np.round(wp[:3], 3), "median flux", np.round(np.nanmedian(fp, axis=1)[:3], 4))
    j = np.abs(t[None] - tp[:, None]).argmin(axis=1)
    print("   largest time mismatch (s)", 86400 * np.abs(t[j] - tp).max())
    ic = np.array([int(np.argmin(np.abs(LO + 0.125 - w))) for w in wp])
    fp = fp / np.nanmedian(fp, axis=1, keepdims=True)
    for lab, y in (("plain", plain), ("corrected", corr)):
        o = y[ic][:, j]
        o = o / np.nanmedian(o, axis=1, keepdims=True)
        dd, sd = depth(tp, 1 + fp - o, first=0)
        v, e = [], []
        for q in range(5):
            u = (wp > 5 + q) & (wp < 6 + q)
            v.append(dd[u].mean())
            e.append(sd[:, u].mean(axis=1).std())
        u = (wp > 6) & (wp < 10)
        print(f"   published minus my {lab:9s} depth (ppm):", " ".join(f"{q:6.0f}+-{r:<3.0f}" for q, r in zip(v, e)), f"| 6-10 mean {dd[u].mean():.0f} +- {sd[:, u].mean(axis=1).std():.0f}")
