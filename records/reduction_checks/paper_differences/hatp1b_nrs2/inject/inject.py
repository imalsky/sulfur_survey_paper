"""HAT-P-1b NRS2: inject a wavelength-independent transit into the raw ramps of seg001 (pre-transit integrations).

The stellar part of each ramp is scaled by f(t): new[g] = raw[g] - (1 - f) * (raw[g] - raw[0] - bg[g]), with bg[g] the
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
RP_INJ, A_INJ, MID_INT = 0.05, 30.0, 235
BG_DIST = 10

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
new = sci.copy()
for i in inj:
    d = sci[i] - sci[i, 0][None]  # (ngroup, 32, 2048)
    bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)  # (ngroup, 2048)
    new[i] = sci[i] - (1 - f[i]) * (d - bg[:, None, :])
new[:, :, :, :4] = sci[:, :, :, :4]  # reference columns untouched
new[:, :, :, -4:] = sci[:, :, :, -4:]
changed = np.abs(np.rint(new) - sci) > 0
assert not changed[np.setdiff1d(np.arange(nint), inj)].any()
h["SCI"].data = np.clip(np.rint(new), 0, 65535).astype(np.uint16)
os.makedirs(OUT, exist_ok=True)
tmp = f"{OUT}/{os.path.basename(SRC)}.tmp"
h.writeto(tmp, overwrite=True)
os.replace(tmp, f"{OUT}/{os.path.basename(SRC)}")
meta = {"rp_inj": RP_INJ, "depth_ppm": RP_INJ**2 * 1e6, "a": A_INJ, "inc": 90.0, "per": p.per, "t0_mjd": float(t[MID_INT]),
        "first_int": int(inj[0]), "last_int": int(inj[-1]), "n_inj": int(len(inj)), "min_f": float(f.min()),
        "trace_rows": [int(np.min(trace[100:1950])), int(np.max(trace[100:1950]))], "bg_dist": BG_DIST}
with open(f"{OUT}/inject.json.tmp", "w") as fh:
    json.dump(meta, fh, indent=1)
os.replace(f"{OUT}/inject.json.tmp", f"{OUT}/inject.json")
print(meta)
