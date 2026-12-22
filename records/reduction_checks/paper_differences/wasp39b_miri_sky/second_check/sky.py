"""Own look at the blanks: shape, scaling with the sky level, ramp length, and the leftover in three geometries."""
import glob
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_check")
from level import P, Z, channels, clean_median, load, plain_bg

d = np.load(P + "/data/miri_blank_skies/blank_skies.npz")
sky, ng, name = d["sky"].astype(float), d["n_groups"], d["name"]
f = glob.glob(Z + "/ExtendedFigure1*/*calints.fits")[0]
sci, err, v0, mask, wave, tt = load(f, cols=(0, 72))
wv = wave[:, 36]
rows = np.arange(140, 393)
med, _ = clean_median(sci, err, mask)

# ---- 1. shape of e(column) in long-ramp blanks, geometry-free (relative to the 11-24 and 49-59 mean)
long = (ng >= 50) & (ng <= 200)
S = sky[:, 140:393]
side = np.zeros(72, bool)
side[11:25] = side[49:60] = True
bands = [(5, 6), (6, 7), (7, 8), (8, 9), (9, 10)]


def rob(a, axis):
    m = np.nanmedian(a, axis=axis, keepdims=True)
    s = 1.4826 * np.nanmedian(np.abs(a - m), axis=axis, keepdims=True)
    return np.nanmean(np.where(np.abs(a - m) < 5 * s, a, np.nan), axis=axis)


prof = np.full((len(ng), 5, 72), np.nan)
lev = np.full((len(ng), 5), np.nan)
for b, (lo, hi) in enumerate(bands):
    r = (wv >= lo) & (wv < hi)
    for n in range(len(ng)):
        rowmean = rob(S[n][r][:, side], 1)
        lev[n, b] = np.nanmean(rowmean)
        prof[n, b] = rob(S[n][r] / rowmean[:, None], 0) - 1
print("sky over side mean - 1 (%), median of the 50-200 group blanks, by detector column")
print("col  " + " ".join(f"{a}-{b:<4}" for a, b in bands))
m = np.nanmedian(prof[long], axis=0)
for c in range(10, 62, 2):
    print(f"{c:3d}  " + " ".join(f"{100 * np.nanmean(m[b, c:c + 2]):6.2f}" for b in range(5)))

print("\ncentral excess (31-40) %, sky level e/s, per blank")
cen = np.nanmean(prof[:, :, 31:41], axis=2) * 100
for i in np.argsort(ng):
    print(f"{ng[i]:4d} {name[i]:26s} " + " ".join(f"{x:6.2f}" for x in cen[i]) + "   " + " ".join(f"{x:7.1f}" for x in lev[i]))

print("\nexcess in e/s against level, long ramps: slope (proportional sky) and intercept (constant detector term)")
for b in range(5):
    y, x = cen[long, b] / 100 * lev[long, b], lev[long, b]
    A = np.c_[x, np.ones(x.size)]
    c, res, _, _ = np.linalg.lstsq(A, y, rcond=None)
    sd = np.std(y - A @ c, ddof=2)
    cov = sd**2 * np.linalg.inv(A.T @ A)
    print(bands[b], f"slope {100 * c[0]:.2f} +- {100 * cov[0, 0] ** .5:.2f} %, intercept {c[1]:.3f} +- {cov[1, 1] ** .5:.3f} e/s, excess {y.mean():.3f}, level range {x.min():.0f}-{x.max():.0f}")

# ---- 2. leftover per geometry over star
star = None
tr = 36
bg0 = plain_bg(sci[:, :, 11:60], mask[:, :, 11:60], 25)
M = med - np.median(bg0, axis=0)[:, None]
skyrow = np.median(bg0, axis=0)


def windows(kind):
    s = np.zeros(72, bool)
    if kind == "Eureka":
        s[11:25] = s[48:60] = True
        ap = np.arange(31, 41)
    elif kind == "SPARTA":
        s[10:25] = s[47:62] = True
        ap = np.arange(31, 42)
    else:
        s[14:24] = s[48:58] = True
        ap = np.arange(32, 40)
    return s, ap


def background(img, s, line):
    out = np.zeros_like(img)
    x = np.arange(72)
    for j in range(img.shape[0]):
        g = s & np.isfinite(img[j])
        y = img[j, g]
        xx = x[g]
        for _ in range(4):
            p = np.polyfit(xx, y, 1 if line else 0)
            r = y - np.polyval(p, xx)
            k = np.abs(r) < 5 * r.std()
            if k.all():
                break
            xx, y = xx[k], y[k]
        out[j] = np.polyval(p, x)
    return out


print("\nleftover over star x published depth-like factor: ppm to add, df/(1-f) with d = 21500 ppm")
names = name[long]
for kind in ("Eureka", "SPARTA", "Tiberius"):
    s, ap = windows(kind)
    line = kind == "Tiberius"
    vals = []
    for n in np.where(long)[0]:
        ex = S[n] / background(S[n], s, line) - 1
        ex = np.where(np.isfinite(ex), ex, np.nan)
        E = ex[:, ap] * (skyrow[:, None])
        # fill bad blank pixels from the other blanks at the end (nanmedian below), here from the row neighbours
        E = np.where(np.isfinite(E), E, np.nanmedian(E, axis=1, keepdims=True))
        p = np.clip(M[:, ap], 0, None)
        star = p.sum(axis=1)
        p = p / star[:, None]
        V = p * star[:, None] + skyrow[:, None] + np.median(v0, axis=0)[:, ap]
        if kind == "Tiberius":
            lo = E.sum(axis=1)
        else:
            lo = (p * E / V).sum(axis=1) / (p * p / V).sum(axis=1)
        vals.append([[lo[c].sum() / star[c].sum()] for c in [np.where((wv >= a) & (wv < b))[0] for a, b in bands]])
    v = np.array(vals)[:, :, 0]
    fr = np.array(v)
    ppm = 21500 * fr / (1 - fr)
    mm, sd = np.median(ppm, axis=0), ppm.std(axis=0, ddof=1)
    A = np.c_[np.ones(long.sum()), 1 / ng[long] - 0.01]
    fit = np.linalg.lstsq(A, ppm, rcond=None)[0][0]
    print(f"{kind:9s} median " + " ".join(f"{x:5.0f}" for x in mm) + " | sd one blank " + " ".join(f"{x:4.0f}" for x in sd) + " | fit@100 " + " ".join(f"{x:5.0f}" for x in fit))
    i = list(names).index("jw02783002001_03103_00001")
    print("          obs 2 alone " + " ".join(f"{x:5.0f}" for x in ppm[i]))

# ---- 3. the record's own images: is bkd the plain statistic of the stated windows of (science + bkd)?
g = lambda t, k: np.load(glob.glob(Z + f"/ExtendedFigure1*/{t}_{k}.npy")[0], allow_pickle=False).astype(float)
b, s = g("SPARTA", "bkd"), g("SPARTA", "science")
im = b + s
w = np.r_[10:25, 47:62]
r = np.arange(150, 385)
q = np.nanmean(im[r][:, w], axis=1) / b[r, 36] - 1
print("\nSPARTA: mean of 10-24, 47-61 over bkd - 1: median", np.nanmedian(q), "MAD", np.nanmedian(np.abs(q)))
b, s = g("Tiberius", "bkd"), g("Tiberius", "science")
best = []
for add in (0, 1):
    im = s + add * b
    for l0 in range(8, 22):
        for r0 in range(44, 56):
            x = np.r_[l0:l0 + 10, r0:r0 + 10]
            rr = np.arange(200, 385)
            c = np.array([np.polyval(np.polyfit(x, im[k, x], 1), 36) for k in rr])
            best.append((np.nanmedian(np.abs(c / b[rr, 36] - 1)), add, l0, r0))
print("Tiberius: best windows (median misfit, science+bkd?, left start, right start)", sorted(best)[:4])
be = g("Eureka!", "bkd").T[::-1]
print("Eureka! bkd over mine for the segment: median", np.median(be[:, 0] / skyrow), "sd", np.std(be[:, 0] / skyrow))
