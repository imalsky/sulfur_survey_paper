"""List the aperture pixels that make the sc-tp aperture nansum difference, with their ramps and flags.

usage: culprits.py RUNS_DIR INPUT
"""

import glob
import sys

import numpy as np
from astropy.io import fits

runs, inp = sys.argv[1], sys.argv[2]
AP, C0 = slice(11, 19), 766


def load(m):
    """Return rate, DQ, GROUPDQ, ramp and PIXELDQ arrays of one jump path."""
    d = glob.glob(f"{runs}/{inp}_{m}/s1/S1_*/")[0]
    r = glob.glob(d + "*rateints.fits")[0]
    j = glob.glob(d + "*_jump.fits")[0]
    return (
        fits.getdata(r, "SCI"),
        fits.getdata(r, "DQ"),
        fits.getdata(j, "GROUPDQ"),
        fits.getdata(j, "SCI"),
        fits.getdata(j, "PIXELDQ"),
    )


A, ad, ag, ar, apdq = load("sc")
B, bd, bg, br, bpdq = load("tp")
a, b = A[:, AP, C0:], B[:, AP, C0:]
fa, fb = np.isfinite(a), np.isfinite(b)
sel = (fa & np.logical_not(fb)) | (fa & fb & (np.abs(np.nan_to_num(a - b)) > 1000))
ii, rr, cc = np.nonzero(sel)
pix = sorted(set(zip((rr + 11).tolist(), (cc + C0).tolist())))
print("pixels:", pix, "pixel-ints:", int(sel.sum()))
for r, c in pix:
    print(f"\npixel row {r} col {c}: pixeldq {apdq[r, c]}")
    ints = np.nonzero(sel[:, r - 11, c - C0])[0]
    print(" ints:", ints.tolist())
    d = np.diff(ar[:, :, r, c].astype(float), axis=1)
    print(
        f" sc rate med/min/max {np.nanmedian(A[:, r, c]):.1f} {np.nanmin(A[:, r, c]):.1f} {np.nanmax(A[:, r, c]):.1f}"
    )
    print(
        f" tp rate med/min/max {np.nanmedian(B[:, r, c]):.1f} {np.nanmin(B[:, r, c]):.1f} {np.nanmax(B[:, r, c]):.1f}"
        f" NaN ints {int(np.isnan(B[:, r, c]).sum())}"
    )
    for i in ints[:4]:
        print(
            f"  int {i}: groups {np.round(ar[i, :, r, c], 1)}, diffs {np.round(d[i], 1)}, sc gdq {ag[i, :, r, c]}"
            f" rate {A[i, r, c]:.1f} dq {ad[i, r, c]}; tp gdq {bg[i, :, r, c]} rate {B[i, r, c]:.1f}"
            f" dq {bd[i, r, c]}"
        )
    print("  diff medians over ints", np.round(np.nanmedian(d, axis=0), 1), "std", np.round(np.nanstd(d, axis=0), 1))
