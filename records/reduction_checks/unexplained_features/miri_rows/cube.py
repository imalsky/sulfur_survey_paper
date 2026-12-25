"""Time-binned linearised group-difference images of a MIRI LRS visit: cube.py VISIT WORKERS BIN_INTS STEP_EDGES(comma, group indices)."""
import glob
import sys
from multiprocessing import Pool

import numpy as np
from astropy.io import fits

VISIT, NW, NBIN = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
EDGES = [int(q) for q in sys.argv[4].split(",")]
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
with fits.open("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits") as h:
    C = h["COEFFS"].data.astype(float)
    if C.shape[1:] != (416, 72):
        C = C[:, 528:528 + 416, 0:72]


def one(a):
    f, i0, i1 = a
    with fits.open(f) as h:
        s = h["SCI"].section
        d = np.stack([s[i0:i1, g] for g in EDGES], 1).astype(np.float64)
    x = np.zeros_like(d)
    for c in C[::-1]:
        x = x * d + c
    q = np.diff(x, axis=1) / np.diff(EDGES)[None, :, None, None]
    m = np.median(q, 0)
    sd = 1.4826 * np.median(np.abs(q - m), 0) + 1e-9
    q = np.where(np.abs(q - m) < 4 * sd, q, np.nan)
    return np.nanmean(q, 0).astype(np.float32)


if __name__ == "__main__":
    t, jobs = [], []
    for f in sorted(glob.glob(f"{R}/{VISIT}_MIRI_LRS/uncal/*uncal.fits")):
        with fits.open(f) as h:
            n, p, it = h["SCI"].shape[0], h[0].header, h["INT_TIMES"].data
            m = (it["integration_number"] >= p["INTSTART"]) & (it["integration_number"] <= p["INTEND"])
            tt = it["int_mid_BJD_TDB"][m].astype(float)
        for i in range(0, n - NBIN + 1, NBIN):
            jobs.append((f, i, i + NBIN))
            t.append(tt[i:i + NBIN].mean())
    with Pool(NW) as pool:
        r = pool.map(one, jobs, chunksize=2)
    np.savez(f"/scratch/imalsky/unknowns/bfe/{VISIT}_cube.npz", t=np.array(t), q=np.stack(r), edges=EDGES, nbin=NBIN)
    print("done", VISIT, np.stack(r).shape)
