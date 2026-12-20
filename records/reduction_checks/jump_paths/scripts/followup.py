"""Follow-up checks: the bad pixel in its 8 finite tp integrations; the rateints ratio trend on both inputs; the
3.907 um bin's largest depth difference traced to columns, integrations and pixels.

usage: followup.py WORK_DIR PROD_SPECTRUM_CSV
"""

import glob
import sys

import h5py
import numpy as np
from astropy.io import fits

work, prod_csv = sys.argv[1], sys.argv[2]
AP, C0, JUMP = slice(11, 19), 766, 4


def s1(inp, m):
    """Return rate, DQ and GROUPDQ (None when no jump file) of one Stage 1 run."""
    d = glob.glob(f"{work}/runs/{inp}_{m}/s1/S1_*/")[0]
    r = glob.glob(d + "*rateints.fits")[0]
    j = glob.glob(d + "*_jump.fits")
    return fits.getdata(r, "SCI"), fits.getdata(r, "DQ"), (fits.getdata(j[0], "GROUPDQ") if j else None)


def s3(inp, m):
    """Return optimal spectrum, wavelengths, columns and times of one Stage 3 run."""
    f = glob.glob(f"{work}/runs/{inp}_{m}/s3/S3_*/ap*/S3_*_SpecData.h5")[0]
    with h5py.File(f, "r") as h:
        return (
            np.asarray(h["optspec"][:], float),
            np.asarray(h["wave_1d"][:], float),
            np.asarray(h["x"][:], int),
            np.asarray(h["time"][:], float),
        )


A, ad, ag = s1("orig", "sc")
B, bd, bg = s1("orig", "tp")
r, c = 11, 855
fin = np.nonzero(np.isfinite(B[:, r, c]))[0]
print(f"pixel ({r},{c}): tp finite in ints {fin.tolist()}")
for i in fin[:3]:
    print(
        f"  int {i}: tp GROUPDQ {bg[i, :, r, c]}, tp rate {B[i, r, c]:.1f};"
        f" sc GROUPDQ {ag[i, :, r, c]}, sc rate {A[i, r, c]:.1f}"
    )

for inp in ("orig", "inj3000"):
    A, _, _ = s1(inp, "sc")
    B, _, _ = s1(inp, "tp")
    ra = np.nansum(A[:, AP, C0:], axis=(1, 2)) / np.nansum(B[:, AP, C0:], axis=(1, 2)) - 1
    i = np.arange(ra.size)
    win = (i >= 32) & (i < 89)
    slope = np.polyfit(i, ra, 1)[0] * (ra.size - 1)
    print(
        f"{inp}: rateints sc/tp-1 median {np.median(ra) * 100:+.3f} %, slope over the file {slope * 100:+.4f} %,"
        f" mid-file window minus rest {(ra[win].mean() - ra[np.logical_not(win)].mean()) * 100:+.4f} %"
    )

# the 3.907 um bin
prod = np.loadtxt(prod_csv, delimiter=",", skiprows=1)
lo, hi = prod[:, 2], prod[:, 3]
j = int(np.argmin(np.abs(0.5 * (lo + hi) - 3.907)))
FS, w, x, t = s3("orig", "sc")
FT, _, _, _ = s3("orig", "tp")
FN, _, _, _ = s3("orig", "nj")
cols = (w >= lo[j]) & (w < hi[j])
print(f"bin {lo[j]:.4f}-{hi[j]:.4f} um: columns {x[cols].min()}-{x[cols].max()}")
A0, _, ag0 = s1("orig", "sc")
B0, _, bg0 = s1("orig", "tp")
d = FS[:, cols] - FT[:, cols]
lc = FT[:, cols].sum(axis=1)
k = np.argsort(np.abs(d).max(axis=0))[::-1][:4]
for kk in k:
    col = x[cols][kk]
    ints = np.argsort(np.abs(d[:, kk]))[::-1][:3]
    print(
        f"  col {col}: largest |sc-tp| in ints {ints.tolist()}, as ppm of the bin "
        f"{np.round(d[ints, kk] / lc[ints] * 1e6, 0).tolist()}; nj-tp there "
        f"{np.round((FN[ints][:, cols][:, kk] - FT[ints][:, cols][:, kk]) / lc[ints] * 1e6, 0).tolist()}"
    )
    for i in ints[:2]:
        fa = ((ag0[i, :, :, col] & JUMP) > 0).any(axis=0)
        fb = ((bg0[i, :, :, col] & JUMP) > 0).any(axis=0)
        print(
            f"     int {i}: rows flagged sc {np.nonzero(fa)[0].tolist()}, tp {np.nonzero(fb)[0].tolist()};"
            f" rates at those rows sc {np.round(A0[i, np.nonzero(fa | fb)[0], col], 1).tolist()} tp "
            f"{np.round(B0[i, np.nonzero(fa | fb)[0], col], 1).tolist()}"
        )
dl = d.sum(axis=1) / lc * 1e6
top = np.argsort(np.abs(dl))[::-1][:5]
print(
    f"  bin light curve sc-tp (ppm): rms {np.std(dl):.1f}; largest ints {top.tolist()}"
    f" -> {np.round(dl[top], 0).tolist()}"
)
print(f"  bin light curve sc-tp without its largest int: rms {np.std(np.delete(dl, top[0])):.1f}")
