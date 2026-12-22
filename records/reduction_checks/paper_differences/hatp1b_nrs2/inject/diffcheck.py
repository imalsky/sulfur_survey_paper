"""lin12 minus lin12all injected ramps for a few mid-transit integrations: should be (1-f)*bg, uniform in rows."""
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
SRC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal/jw05924008001_04101_00001-seg001_nrs2_uncal.fits"
REF = "/scratch/imalsky/crds_cache/references/jwst/nirspec"
h = fits.open(SRC)
sci = h["SCI"].data[:, :, :, :].astype(np.float64)
incr = np.median(sci[:100, -1] - sci[:100, 0], axis=0)
trace = np.rint(median_filter(np.argmax(incr, axis=0).astype(float), size=51, mode="nearest")).astype(int)
rows = np.arange(32)[:, None]
bgrow = np.abs(rows - trace[None, :]) >= 10
coef = fits.getdata(f"{REF}/jwst_nirspec_linearity_0023.fits", "COEFFS").astype(np.float64)
r0 = h[0].header["SUBSTRT2"] - fits.getheader(f"{REF}/jwst_nirspec_linearity_0023.fits")["SUBSTRT2"]
coef = coef[:, r0:r0 + 32, :]
sb = fits.getdata(f"{REF}/jwst_nirspec_superbias_0474.fits", "SCI").astype(np.float64)
i = 235
x = sci[i] - sb[None]
L = np.zeros_like(x)
for c in coef[::-1]:
    L = L * x + c
d = L - L[0][None]
bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)
print("bg (last group) per column: median %.2f, 5-95%% %.2f %.2f; min %.1f max %.1f" % (np.median(bg[-1]), *np.percentile(bg[-1], [5, 95]), bg[-1].min(), bg[-1].max()))
print("L0 (group 0, linearised, above superbias): median %.1f, rows spread (median over columns of std across rows) %.1f" % (np.median(L[0]), np.median(np.std(L[0], axis=0))))
print("x last group on trace (max per column) median %.0f" % np.median(x[-1].max(0)))
print("number of columns with bg(last) > 50 DN: %d, < -50: %d" % ((bg[-1] > 50).sum(), (bg[-1] < -50).sum()))


def dpoly(xx):
    y = np.zeros_like(xx)
    n = len(coef) - 1
    for k, c in enumerate(coef[:0:-1]):
        y = y * xx + (n - k) * c
    return y


def poly(xx):
    y = np.zeros_like(xx)
    for c in coef[::-1]:
        y = y * xx + c
    return y


fmin = 1 - 0.12**2
out = {}
for name, bgv in (("lin12", bg), ("all", np.zeros_like(bg))):
    Lt = L - (1 - fmin) * (d - bgv[:, None, :])
    xt = x * np.where(L != 0, Lt / np.where(L != 0, L, 1), 1)
    for _ in range(4):
        xt = xt - (poly(xt) - Lt) / dpoly(xt)
    res = np.abs(poly(xt) - Lt)
    fail = np.logical_not(res < 0.5)
    new = np.where(fail, sci[i], np.rint(xt + sb[None]))
    out[name] = (new, fail)
    print(name, "failed pixel-groups", fail.sum(), "rows of failures", np.unique(np.nonzero(fail)[1])[:20])
# simple extraction on linearised last-minus-first: box rows trace+-4, background median rows >= 10 from trace
def ext(raw):
    xx = raw - sb[None]
    LL = poly(xx)
    dd = LL[-1] - LL[0]
    b = np.nanmedian(np.where(bgrow, dd, np.nan), axis=0)
    ap = np.abs(rows - trace[None]) <= 4
    return ((dd - b[None]) * ap).sum(0)
e0 = ext(sci[i])
for name in out:
    e = ext(out[name][0])
    eps = (e / e0 - 1) / (fmin - 1) - 1
    print(name, "simple-extraction recovery error by column band:", " ".join(f"{np.median(eps[a:b]):+.4f}" for a, b in ((100, 500), (500, 900), (900, 1300), (1300, 1700), (1700, 2000))))
