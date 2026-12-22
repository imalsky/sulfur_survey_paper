"""Own test of (c): the drop in transit, column by column, against the level; steady light near the trace with the star on.

Per 1 um band and detector column: F(t) = a (1 + slope t + ramp) - D shape(t). For light that all dims D = d a. Steady
light L(col) = k e(col) x sky gives D = d (a - k L). d is free in every band.
"""
import glob
import sys

import batman
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_check")
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky/calints/S2_2026-12-22_wasp39b_miri_lrs_mirimage_run1/"
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_check/"
BANDS = [(5, 6), (6, 7), (7, 8), (8, 9), (9, 10)]
R0, R1, C0, C1 = 140, 393, 10, 62
rng = np.random.default_rng(3)


def cube():
    out, t = [], []
    for f in sorted(glob.glob(S + "*calints.fits")):
        with fits.open(f, memmap=False) as h:
            sci = h["SCI"].data[:, R0:R1, C0:C1].astype(np.float32)
            dq = h["DQ"].data[:, R0:R1, C0:C1]
            sci[(dq & 1) == 1] = np.nan
            out.append(sci)
            t.append(np.array(h["INT_TIMES"].data["int_mid_BJD_TDB"]))
            wave = h["WAVELENGTH"].data[R0:R1, C0:C1].astype(float)
    return np.concatenate(out), np.concatenate(t), wave


x, t, wave = cube()
print("cube", x.shape, t[0], t[-1])
wv = wave[:, 36 - C0]
# time-axis cleaning: running median of 21 integrations, 5 sigma
n = len(t)
bad = np.isnan(x).mean(axis=0) > 0.1
for i in range(x.shape[1]):
    v = x[:, i]
    blk = np.nanmedian(v[: n - n % 21].reshape(-1, 21, v.shape[1]), axis=1)
    tt = np.arange(len(blk)) * 21 + 10
    for c in range(v.shape[1]):
        if bad[i, c]:
            continue
        m = np.interp(np.arange(n), tt, np.nan_to_num(blk[:, c]))
        r = v[:, c] - m
        s = 1.4826 * np.nanmedian(np.abs(r))
        k = ~(np.abs(r) < 5 * s)
        v[k, c] = m[k]
x[:, bad] = np.nan

cols = np.arange(C0, C1)
side = ((cols >= 11) & (cols <= 24)) | ((cols >= 48) & (cols <= 59))
bgrow = np.nanmean(x[:, :, side], axis=2)
sub = x - bgrow[:, :, None]
med = np.nanmedian(sub, axis=0)
skyrow = np.nanmedian(bgrow, axis=0)
spatial = np.nansum(np.where(np.isfinite(med), sub, 0)[:, (wv > 5) & (wv < 8)], axis=1)
q = slice(36 - C0 - 6, 36 - C0 + 7)
cen = (spatial[:, q] * cols[q]).sum(axis=1) / spatial[:, q].sum(axis=1)
wid = np.sqrt((spatial[:, q] * (cols[q] - cen[:, None]) ** 2).sum(axis=1) / spatial[:, q].sum(axis=1))
print("trace centre", cen.mean(), "scatter", cen.std(), "width scatter", wid.std())

keep = np.arange(n) >= 120
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 59989.8208262, 4.0552842, 0.1457, 11.39, 87.7369, 0.0, 90.0
p.limb_dark, p.u = "quadratic", [0.03, 0.10]
lc = batman.TransitModel(p, t).light_curve(p)
shape = (1 - lc) / (1 - lc).max()
print("mid-transit", (t[np.argmax(shape)] - t[0]) * 24, "h after start; in transit", (shape > 0.5).sum())
tc = (t - t.mean()) / np.ptp(t)
ramp = np.exp(-(t - t[0]) / 0.03)
decor = (cen - cen[keep].mean()), (wid - wid[keep].mean())

d = np.load(P + "/data/miri_blank_skies/blank_skies.npz")
use = (d["n_groups"] >= 50) & (d["n_groups"] <= 200)
sky = d["sky"][use][:, R0:R1, C0:C1].astype(float)
e = np.nanmedian(sky / np.nanmean(sky[:, :, side], axis=2, keepdims=True) - 1, axis=0)
obs2 = d["sky"][list(d["name"]).index("jw02783002001_03103_00001")][R0:R1, C0:C1].astype(float)
e2 = obs2 / np.nanmean(obs2[:, side], axis=1, keepdims=True) - 1

LC, A, L, L2, SK = [], [], [], [], []
for lo, hi in BANDS:
    r = np.where((wv >= lo) & (wv < hi))[0]
    # complete rows only near the trace, so that every column sums the same rows
    ok = np.isfinite(med[r]) & np.isfinite(e[r]) & np.isfinite(e2[r])
    w = ok
    LC.append(np.nansum(np.where(w[None], sub[:, r], 0), axis=1) / w.sum(axis=0))
    L.append(np.nansum(np.where(w, e[r] * skyrow[r][:, None], 0), axis=0) / w.sum(axis=0))
    L2.append(np.nansum(np.where(w, e2[r] * skyrow[r][:, None], 0), axis=0) / w.sum(axis=0))
    SK.append(skyrow[r].mean())
LC, L, L2 = np.array(LC), np.array(L), np.array(L2)  # [band, time, col]


def design(extra=()):
    return np.stack([np.ones(n), tc, ramp, -shape, *extra], axis=1)


def drops(X, idx):
    G = np.linalg.pinv(X[idx])
    c = np.einsum("pt,btc->bpc", G, LC[:, idx])
    return c[:, 0], c[:, 3]


def boot(X, nb=300, size=60):
    base = np.where(keep)[0]
    blocks = [base[i : i + size] for i in range(0, len(base), size)]
    res_a, res_d = drops(X, base)
    c = np.einsum("pt,btc->bpc", np.linalg.pinv(X[base]), LC[:, base])
    res = LC[:, base] - np.einsum("tp,bpc->btc", X[base], c)
    G = np.linalg.pinv(X[base])
    m = len(base)
    out = []
    for _ in range(nb):
        st = rng.integers(0, m - size, m // size + 1)
        j = (st[:, None] + np.arange(size)).ravel()[:m]
        out.append(np.einsum("t,btc->bc", G[3], res[:, j]))
    return res_a, res_d, np.array(out)


ap = np.arange(28 - C0, 45 - C0)


def fit(a, D, sims, shapeL, bands=range(5), bfe=True, odd=False, wide=False, sel=ap, common=True):
    """Weighted least squares for d per band and k; error from the residual bootstrap."""
    sg = sims.std(axis=0)
    bands = list(bands)
    colsX, y, s, simy = [], [], [], []
    rowsX = []
    for ib, b in enumerate(bands):
        g = np.isfinite(a[b, sel]) & np.isfinite(D[b, sel]) & np.isfinite(shapeL[b, sel])
        cc = sel[g]
        lev = a[b]
        lev0 = np.nan_to_num(lev)
        sec = np.zeros_like(lev0)
        sq = lev0**2
        sec[1:-1] = sq[2:] + sq[:-2] - 2 * sq[1:-1]
        sec /= lev0.max()
        gr = np.gradient(lev0)
        g2 = np.gradient(gr)
        block = []
        for jb in range(len(bands)):
            on = 1.0 if jb == ib else 0.0
            block.append(on * lev[cc])
            if bfe:
                block.append(on * sec[cc] * 0.0215)
            if odd:
                block.append(on * gr[cc] * 0.0215)
            if wide:
                block.append(on * g2[cc] * 0.0215)
        block.append(-0.0215 * shapeL[b, cc])
        rowsX.append(np.array(block).T)
        y.append(D[b, cc])
        s.append(sg[b, cc])
        simy.append(sims[:, b, cc])
    X, y, s, simy = np.concatenate(rowsX), np.concatenate(y), np.concatenate(s), np.concatenate(simy, axis=1)
    W = np.linalg.pinv(X / s[:, None])
    th = W @ (y / s)
    er = (simy / s @ W.T).std(axis=0)
    chi = (((y - X @ th) / s) ** 2).sum()
    return th[-1], er[-1], chi, len(y) - X.shape[1], th, er


for lab, extra in (("base", ()), ("+position,width", decor)):
    X = design(extra)
    a, D, sims = boot(X)
    print(f"\n== {lab}")
    print("depth by distance from column 36 (ppm), sum over the columns at that distance; 6-10 um rows combined by band")
    for b in range(5):
        line = []
        for dist in range(0, 9):
            cc = [36 - C0 - dist, 36 - C0 + dist] if dist else [36 - C0]
            v = D[b, cc].sum() / a[b, cc].sum() * 1e6
            er = sims[:, b][:, cc].sum(axis=1).std() / a[b, cc].sum() * 1e6
            line.append(f"{v:6.0f}+-{er:<4.0f}")
        print(BANDS[b], " ".join(line))
    print("steady light predicted: depth deficit (ppm) of 21500 at each distance")
    for b in range(5):
        print(BANDS[b], " ".join(f"{21500 * np.nansum(L[b, [36 - C0 - q_, 36 - C0 + q_]]) / np.nansum(a[b, [36 - C0 - q_, 36 - C0 + q_]]):6.0f}      " for q_ in range(9)))
    for tag, Ls in (("blank median", L), ("obs 2", L2), ("flat bump (mean e, 28-44)", np.repeat(np.nanmean(L[:, ap], axis=1)[:, None], L.shape[1], 1))):
        for nm, kw in (("6-10, spreading", dict(bands=[1, 2, 3, 4])), ("6-10, no spreading", dict(bands=[1, 2, 3, 4], bfe=False)), ("6-10, spreading+shift", dict(bands=[1, 2, 3, 4], odd=True)), ("6-10, spreading+shift+width", dict(bands=[1, 2, 3, 4], odd=True, wide=True)), ("8-10, spreading", dict(bands=[3, 4])), ("8-10, no spreading", dict(bands=[3, 4], bfe=False))):
            k, ek, chi, dof, th, er = fit(a, D, sims, Ls, **kw)
            print(f"  {tag:26s} {nm:28s} k = {k:5.2f} +- {ek:4.2f}  chi2 {chi:6.1f}/{dof}")
    print("  per band (blank median), with and without spreading:")
    for b in range(5):
        r1 = fit(a, D, sims, L, bands=[b])
        r2 = fit(a, D, sims, L, bands=[b], bfe=False)
        print(f"   {BANDS[b]} k {r1[0]:5.2f} +- {r1[1]:4.2f} (spreading {r1[4][1]:.3f} +- {r1[5][1]:.3f}; depth {1e6 * r1[4][0]:.0f} +- {1e6 * r1[5][0]:.0f}, chi2 {r1[2]:.0f}/{r1[3]})  | none: {r2[0]:5.2f} +- {r2[1]:4.2f} chi2 {r2[2]:.0f}/{r2[3]}")

# response lag: how large is a slow detector response in core and wings? initial ramp amplitude and a lagged-transit term
X = design()
print("\nramp amplitude (tau 0.03 d), % of level, core 34-38 and wings 28-32+40-44:")
base = np.where(keep)[0]
c = np.einsum("pt,btc->bpc", np.linalg.pinv(X), LC)
for b in range(5):
    co, wi = np.arange(34 - C0, 39 - C0), np.r_[np.arange(28 - C0, 33 - C0), np.arange(40 - C0, 45 - C0)]
    print(BANDS[b], *(f"{100 * c[b, 2, z].sum() / c[b, 0, z].sum():.2f}" for z in (co, wi)))
for tau in (0.01, 0.03, 0.06):
    dt = np.median(np.diff(t))
    lag = np.zeros(n)
    for i in range(1, n):
        lag[i] = lag[i - 1] + (shape[i] - lag[i - 1]) * (1 - np.exp(-dt / tau))
    X = design((shape - lag,))
    a, D, sims = boot(X, nb=200)
    k, ek, chi, dof, *_ = fit(a, D, sims, L, bands=[1, 2, 3, 4])
    print(f"with a lagged-transit term tau {tau} d: k = {k:.2f} +- {ek:.2f} chi2 {chi:.0f}/{dof}")
np.savez(OUT + "cols.npz", LC=LC, L=L, t=t, shape=shape, cen=cen, wid=wid)
