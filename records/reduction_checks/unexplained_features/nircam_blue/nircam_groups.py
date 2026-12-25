"""Per-column, per-group aperture sums of a NIRCam grism visit from raw data: nircam_groups.py VISIT WORKERS.
Superbias and linearity applied, each column's unlit rows subtracted; no flat, jump or ramp fit. Apertures of 9 and 2 rows either side."""
import glob
import sys
from multiprocessing import Pool

import numpy as np
from astropy.io import fits

V, NW = sys.argv[1], int(sys.argv[2])
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
REF = "/scratch/imalsky/crds_cache/references/jwst/nircam/"
FS = sorted(glob.glob(f"{R}/{V}/uncal/*nrcalong*uncal.fits"))
with fits.open(FS[0]) as h:
    P = h[0].header
    NG, NR = h["SCI"].shape[1], h["SCI"].shape[2]
    first = h["SCI"].section[0:10].astype(float)
SB = None
for f in sorted(glob.glob(REF + "jwst_nircam_superbias_*.fits")):
    with fits.open(f) as h:
        if h["SCI"].data.shape == (NR, 2048) and h[0].header["SUBARRAY"] == P["SUBARRAY"] and h[0].header["DETECTOR"] == P["DETECTOR"]:
            SB, sbname = h["SCI"].data.astype(float), f.split("/")[-1]
with fits.open(REF + "jwst_nircam_linearity_0052.fits") as h:
    assert h[0].header["DETECTOR"] == P["DETECTOR"], h[0].header["DETECTOR"]
    C = h["COEFFS"].section[:, 0:NR, :].astype(np.float32)
NC = min(64, NR)
im = np.median(first[:, -1] - first[:, 0], 0)
CEN = 5 + int(np.argmax(np.median(im[5:60, 600:1200], axis=1)))


def one(a):
    f, i0, i1 = a
    with fits.open(f) as h:
        d = h["SCI"].section[i0:i1, :, :NC, :].astype(np.float32)
    d -= SB[:NC].astype(np.float32)
    # reference pixels: the bottom 4 rows per amplifier, both column parities together
    for q in range(4):
        s = slice(512 * q, 512 * q + 512)
        d[..., s] -= np.median(d[:, :, :4, s], axis=(2, 3), keepdims=True)
    x = np.zeros_like(d)
    for c in C[::-1, :NC]:
        x = x * d + c
    q = np.diff(x, axis=1)
    y = np.arange(NC)
    b = (np.abs(y - CEN) >= 14) & (y >= 4) & (y < NC - 1)
    q -= np.nanmedian(q[:, :, b], axis=2, keepdims=True)
    q = np.nan_to_num(q, nan=0.0, posinf=0.0, neginf=0.0)
    return q[:, :, CEN - 9:CEN + 10].sum(2).astype(np.float32), q[:, :, CEN - 2:CEN + 3].sum(2).astype(np.float32)


if __name__ == "__main__":
    print(V, "groups", NG, "centre row", CEN, "superbias", sbname, "profile", np.round(np.median(im[CEN - 4:CEN + 5, 600:1200], 1)).astype(int))
    t, jobs = [], []
    for f in FS:
        with fits.open(f) as h:
            n, p, it = h["SCI"].shape[0], h[0].header, h["INT_TIMES"].data
            m = (it["integration_number"] >= p["INTSTART"]) & (it["integration_number"] <= p["INTEND"])
            t.append(it["int_mid_BJD_TDB"][m].astype(float))
        step = 100 if NR == 64 else 40
        jobs += [(f, i, min(i + step, n)) for i in range(0, n, step)]
    with Pool(NW) as pool:
        r = pool.map(one, jobs, chunksize=1)
    np.savez(f"/scratch/imalsky/unknowns/nircam/{V}.npz", t=np.concatenate(t), ap=np.concatenate([q[0] for q in r]), core=np.concatenate([q[1] for q in r]))
    print("done", V)
