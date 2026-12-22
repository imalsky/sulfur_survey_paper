"""HAT-P-1b NRS2: inject a wavelength-independent transit into the raw ramps of seg001 (pre-transit integrations),
in linearised counts: x = raw - superbias, L = linearity polynomial(x) (the CRDS files Stage 1 uses), the stellar part of
L scaled, then the polynomial inverted (Newton) and the superbias added back. Scaling raw DN instead (inject.py)
over-injects by the nonlinearity, which is larger in brighter columns.

The stellar part of each ramp is scaled by f(t): new[g] = L[g] - (1 - f) * (L[g] - L[0] - bg[g]), with bg[g] the
per-column median of (raw[g] - raw[0]) over rows at least 10 rows from the trace, so the sky does not transit and
group 0's level is kept. f is a uniform-disk batman transit (no limb darkening), depth (RP_INJ)^2, centred at
integration MID_INT of seg001, duration about 1 h, entirely before the real ingress. Writes a new uncal file (never
the raw one) and inject.json with the injected parameters. Only integrations with f < 1 change.
usage: inject.py OUTDIR
"""
import json
import os
import sys

import batman
import numpy as np
from astropy.io import fits

SRC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal/jw05924008001_04101_00001-seg001_nrs2_uncal.fits"
OUT = sys.argv[1]
RP_INJ, A_INJ, MID_INT = float(os.environ.get("RP_INJ", 0.05)), 30.0, 235
BG_DIST = 10
ALLROWS = os.environ.get("ALLROWS") == "1"

h = fits.open(SRC)
sci = h["SCI"].data.astype(np.float64)  # (nint, ngroup, 32, 2048), uint16 after BZERO
t = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)  # native byte order: batman misreads big-endian
nint = sci.shape[0]
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = t[MID_INT], 4.46529976, RP_INJ, A_INJ, 90.0, 0.0, 90.0
p.limb_dark, p.u = "uniform", []
f = batman.TransitModel(p, t).light_curve(p)
inj = np.flatnonzero(f < 1)
# trace row per column from the median ramp increment over the first 100 integrations
incr = np.median(sci[:100, -1] - sci[:100, 0], axis=0)  # (32, 2048)
from scipy.ndimage import median_filter

trace = np.rint(median_filter(np.argmax(incr, axis=0).astype(float), size=51, mode="nearest")).astype(int)
rows = np.arange(sci.shape[2])[:, None]
bgrow = np.abs(rows - trace[None, :]) >= BG_DIST  # (32, 2048)
REF = "/scratch/imalsky/crds_cache/references/jwst/nirspec"
coef = fits.getdata(f"{REF}/jwst_nirspec_linearity_0023.fits", "COEFFS").astype(np.float64)
r0 = h[0].header["SUBSTRT2"] - fits.getheader(f"{REF}/jwst_nirspec_linearity_0023.fits")["SUBSTRT2"]
coef = coef[:, r0:r0 + sci.shape[2], :]
sb = fits.getdata(f"{REF}/jwst_nirspec_superbias_0474.fits", "SCI").astype(np.float64)
assert sb.shape == sci.shape[2:] and coef.shape[1:] == sci.shape[2:]
nan_coef = np.logical_not(np.isfinite(coef).all(0))
coef[:, nan_coef] = np.array([0, 1, 0, 0, 0], float)[:, None]  # pixels without a solution: identity (counted below)


def poly(x):
    y = np.zeros_like(x)
    for c in coef[::-1]:
        y = y * x + c
    return y


def dpoly(x):
    y = np.zeros_like(x)
    n = len(coef) - 1
    for k, c in enumerate(coef[:0:-1]):
        y = y * x + (n - k) * c
    return y


new = sci.copy()
nfail, failx = 0, []
for i in inj:
    x = sci[i] - sb[None]
    L = poly(x)
    d = L - L[0][None]  # (ngroup, 32, 2048)
    bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)  # (ngroup, 2048)
    if ALLROWS:
        bg = np.zeros_like(bg)  # everything dims, the off-trace pedestal too: a test of the multiplicative steps only
    Lt = L - (1 - f[i]) * (d - bg[:, None, :])
    xt = x * np.where(L != 0, Lt / np.where(L != 0, L, 1), 1)
    for _ in range(4):
        xt = xt - (poly(xt) - Lt) / dpoly(xt)
    res = np.abs(poly(xt) - Lt)
    fail = np.logical_not(res < 0.5)
    nfail += int(fail.sum())
    if fail.any():
        failx.append(x[fail])
    xt[fail] = sci[i][fail] - sb[None].repeat(sci.shape[1], 0)[fail] - (1 - f[i]) * 0  # left unchanged where the inversion fails
    new[i] = np.where(fail, sci[i], xt + sb[None])
new[:, :, :, :4] = sci[:, :, :, :4]  # reference columns untouched
new[:, :, :, -4:] = sci[:, :, :, -4:]
changed = np.abs(np.rint(new) - sci) > 0
assert not changed[np.setdiff1d(np.arange(nint), inj)].any()
DITHER = os.environ.get("DITHER_SEED")
if DITHER is not None:  # unbiased stochastic rounding of the changed integrations: floor(x + U[0,1))
    rng = np.random.default_rng(int(DITHER))
    new[inj] = np.floor(new[inj] + rng.random(new[inj].shape))
h["SCI"].data = np.clip(np.rint(new), 0, 65535).astype(np.uint16)
os.makedirs(OUT, exist_ok=True)
tmp = f"{OUT}/{os.path.basename(SRC)}.tmp"
h.writeto(tmp, overwrite=True)
os.replace(tmp, f"{OUT}/{os.path.basename(SRC)}")
meta = {"rp_inj": RP_INJ, "depth_ppm": RP_INJ**2 * 1e6, "a": A_INJ, "inc": 90.0, "per": p.per, "t0_mjd": float(t[MID_INT]),
        "first_int": int(inj[0]), "last_int": int(inj[-1]), "n_inj": int(len(inj)), "min_f": float(f.min()),
        "trace_rows": [int(np.min(trace[100:1950])), int(np.max(trace[100:1950]))], "bg_dist": BG_DIST,
        "space": "linearised", "dither_seed": DITHER, "all_rows_dimmed": ALLROWS, "inversion_failed_pixel_groups": nfail,
        "failed_x_range": [float(np.min(np.concatenate(failx))), float(np.max(np.concatenate(failx)))] if failx else None, "pixels_without_linearity": int(nan_coef.sum())}
with open(f"{OUT}/inject.json.tmp", "w") as fh:
    json.dump(meta, fh, indent=1)
os.replace(f"{OUT}/inject.json.tmp", f"{OUT}/inject.json")
print(meta)
