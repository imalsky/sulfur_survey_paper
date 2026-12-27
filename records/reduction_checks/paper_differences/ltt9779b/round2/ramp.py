"""Is the ramp straight after the linearity correction? Out-of-transit mean ramp of the trace, and the depth it would give."""
import numpy as np
from astropy.io import fits
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
C = "/scratch/imalsky/crds_cache/references/jwst/nirspec/jwst_nirspec_"
U = fits.getdata(W + "uncal/jw03231001001_04102_00001-seg004_nrs2_uncal.fits", "SCI")[1100:1470].astype(np.float64)
rows = slice(74, 106); co = fits.getdata(C + "linearity_0023.fits", "COEFFS")[:, rows].astype(float)
ldq = fits.getdata(C + "linearity_0023.fits", "DQ")[rows]; tr = np.load(W + "raw_trace.npy"); dist = abs(np.arange(32)[:, None] - tr[None, :])
sb = {k: fits.getdata(C + f"superbias_{k}.fits", "SCI").astype(float) for k in ("0429", "0474")}
M = np.median(U, 0); use = (dist <= 1.5) & (ldq == 0) & np.isfinite(co).all(0)
def lin(S): return sum(c * S**k for k, c in enumerate(co))
def bg(D): return D - np.nanmedian(np.where((dist > 8)[None], D, np.nan), 1)[:, None, :]
print("coefficients on the trace, median by order", [f"{np.median(c[use]):.3g}" for c in co])
for k in sb:
    S = M - sb[k]; Lc = lin(S)
    for name, Q in (("raw", S), ("linearised", Lc)):
        D = bg(np.diff(Q, axis=0))
        for a, b in ((150, 700), (700, 1100), (1100, 1500), (1500, 1950)):
            m = use.copy(); m[:, :a] = False; m[:, b:] = False; d = D[:, m].sum(1); print(f"bias {k} {name:10s} columns {a:4d}-{b:4d} counts at last {np.median(S[6][m]):6.0f} | steps over their mean, percent:", " ".join(f"{100*(q/d.mean()-1):+5.2f}" for q in d))
