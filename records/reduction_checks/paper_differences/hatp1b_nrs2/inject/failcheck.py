"""Where do the inversion failures of the two designs fall (column band, on/off trace), over integrations 200-270."""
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
ontr = np.abs(rows - trace[None]) <= 4
cnt = {"lin12": np.zeros((32, 2048)), "all": np.zeros((32, 2048))}
for i in range(200, 270):
    x = sci[i] - sb[None]
    L = poly(x)
    d = L - L[0][None]
    bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)
    for name, bgv in (("lin12", bg), ("all", np.zeros_like(bg))):
        Lt = L - (1 - fmin) * (d - bgv[:, None, :])
        xt = x * np.where(L != 0, Lt / np.where(L != 0, L, 1), 1)
        for _ in range(4):
            xt = xt - (poly(xt) - Lt) / dpoly(xt)
        fail = np.logical_not(np.abs(poly(xt) - Lt) < 0.5)
        cnt[name] += fail.sum(0)
for name, c in cnt.items():
    print(name, "total", int(c.sum()), "on trace", int(c[ontr].sum()), "pixels involved", int((c > 0).sum()),
          "by band", [int(c[:, a:b].sum()) for a, b in ((0, 500), (500, 1000), (1000, 1500), (1500, 2048))])
    pix = np.argwhere(c > 0)[:8]
    print("   e.g.", [(int(r), int(cc), int(c[r, cc])) for r, cc in pix])
