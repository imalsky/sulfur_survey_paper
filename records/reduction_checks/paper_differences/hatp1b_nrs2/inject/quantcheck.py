"""Pipeline-free recovery with the injected ramps as written (rounded to integer DN): linearise, least-squares slope
over groups per pixel, aperture sum (trace +- 4, no background), injected / original vs f, integrations 230-240,
for the pedestal-held (lin12) and every-row (all) designs, and for both without rounding."""
import numpy as np
exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/inject/diffcheck.py").read().split("i = 235")[0])


def poly(xx):
    y = np.zeros_like(xx)
    for c in coef[::-1]:
        y = y * xx + c
    return y


def dpoly(xx):
    y = np.zeros_like(xx)
    n = len(coef) - 1
    for k, c in enumerate(coef[:0:-1]):
        y = y * xx + (n - k) * c
    return y


fmin = 1 - 0.12**2
ap = np.abs(rows - trace[None]) <= 4
g = np.arange(sci.shape[1], dtype=float)
gw = (g - g.mean()) / np.sum((g - g.mean()) ** 2)
B = ((150, 500), (500, 900), (900, 1300), (1300, 1700), (1700, 1990))


def apslope(raw):
    LL = poly(raw - sb[None])
    s = np.tensordot(gw, LL, axes=(0, 0))  # (32, 2048)
    return np.sum(np.where(ap, s, 0), axis=0)


res = {k: [] for k in ("lin12 rounded", "lin12 exact", "all rounded", "all exact")}
for i in range(230, 241):
    x = sci[i] - sb[None]
    L = poly(x)
    d = L - L[0][None]
    bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)
    s0 = apslope(sci[i])
    for name, bgv in (("lin12", bg), ("all", np.zeros_like(bg))):
        Lt = L - (1 - fmin) * (d - bgv[:, None, :])
        xt = x * np.where(L != 0, Lt / np.where(L != 0, L, 1), 1)
        for _ in range(4):
            xt = xt - (poly(xt) - Lt) / dpoly(xt)
        for rnd in (True, False):
            new = xt + sb[None]
            new = np.rint(new) if rnd else new
            s1 = apslope(new)
            res[f"{name} {'rounded' if rnd else 'exact'}"].append((s1 / s0 - 1) / (fmin - 1) - 1)
for k, v in res.items():
    e = np.median(np.array(v), axis=0)
    print(f"{k:14s}: recovery error by band " + "  ".join(f"{np.median(e[a:b]):+.4f}" for a, b in B))
