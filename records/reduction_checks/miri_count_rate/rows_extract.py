"""Per-row, per-group aperture sums (5 rows either side) of a MIRI LRS time series from the raw exposures: usage rows_extract.py VISIT WORKERS.
Pixels are linearised with the CRDS polynomial; no dark, jump or slope fit. Sums over rows in blocks of 8 and three apertures."""
import glob
import sys
from multiprocessing import Pool

import numpy as np
from astropy.io import fits

VISIT, NW = sys.argv[1], int(sys.argv[2])
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
LIN = sorted(glob.glob("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits"))[0]
Y0, Y1, X0, X1 = 140, 396, 11, 61
NB = (Y1 - Y0) // 8


def lin_coef():
    with fits.open(LIN) as h:
        c = h["COEFFS"].data.astype(float)
        hd = h[0].header
    if c.shape[1:] == (416, 72):
        return c[:, Y0:Y1, X0:X1]
    # full frame: cut the SLITLESSPRISM subarray
    y, x = 529 - 1, 1 - 1
    return c[:, y:y + 416, x:x + 72][:, Y0:Y1, X0:X1]


C = lin_coef()


def one(a):
    f, i0, i1, cen = a
    with fits.open(f) as h:
        d = h["SCI"].section[i0:i1, :, Y0:Y1, X0:X1].astype(np.float64)
    x = np.zeros_like(d)
    for c in C[::-1]:
        x = x * d + c
    ncol = X1 - X0
    cols = np.arange(ncol)
    bgm = np.abs(cols - cen) >= 11
    x -= np.median(x[..., bgm], axis=-1, keepdims=True)
    return x[..., cen - 5:cen + 6].sum(-1).astype(np.float32)


if __name__ == "__main__":
    fs = sorted(glob.glob(f"{R}/{VISIT}_MIRI_LRS/uncal/*uncal.fits"))
    with fits.open(fs[0]) as h:
        d = h["SCI"].section[0:20, -2, Y0:Y1, X0:X1].astype(float).mean(0) - h["SCI"].section[0:20, 0, Y0:Y1, X0:X1].astype(float).mean(0)
    prof = np.median(d[150:250] - np.median(d[150:250], axis=1, keepdims=True), axis=0)
    cen = int(np.argmax(prof))
    print("centre column", cen + X0, "profile", np.round(prof[cen - 6:cen + 7]).astype(int))
    t, jobs = [], []
    for f in fs:
        with fits.open(f) as h:
            n = h["SCI"].shape[0]
            p = h[0].header
            it = h["INT_TIMES"].data
            m = (it["integration_number"] >= p["INTSTART"]) & (it["integration_number"] <= p["INTEND"])
            t.append(it["int_mid_BJD_TDB"][m].astype(float))
            assert m.sum() == n, (m.sum(), n)
        step = 200 if n > 1000 else 60 if n > 300 else 20
        jobs += [(f, i, min(i + step, n), cen) for i in range(0, n, step)]
    with Pool(NW) as pool:
        r = pool.map(one, jobs, chunksize=1)
    np.savez(f"/scratch/imalsky/unknowns/bfe/{VISIT}_rows.npz", t=np.concatenate(t), ap=np.concatenate(r), cen=cen + X0, row0=Y0)
    print("done", VISIT, len(np.concatenate(t)))
