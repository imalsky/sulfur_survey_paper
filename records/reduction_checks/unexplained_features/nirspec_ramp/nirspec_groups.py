"""Per-column, per-reading aperture sums of a NIRSpec G395H visit from raw data: nirspec_groups.py VISIT DET WORKERS.
Superbias, then with and without the linearity correction; each column's unlit rows subtracted. Half-width 4 (box) and 1 (core)."""
import glob
import sys
from multiprocessing import Pool

import numpy as np
from astropy.io import fits

V, DET, NW = sys.argv[1], sys.argv[2], int(sys.argv[3])
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
REF = "/scratch/imalsky/crds_cache/references/jwst/nirspec/"
FS = sorted(glob.glob(f"{R}/{V}/uncal/*{DET}*uncal.fits"))
with fits.open(FS[0]) as h:
    P = h[0].header
    NG, NR = h["SCI"].shape[1:3]
    first = h["SCI"].section[0:20].astype(float)
SB = None
for f in sorted(glob.glob(REF + "*superbias*.fits")):
    with fits.open(f) as h:
        if h[0].header["DETECTOR"] == P["DETECTOR"] and h[0].header["SUBSTRT2"] == P["SUBSTRT2"] and h[0].header["USEAFTER"][:10] <= P["DATE-OBS"]:
            SB, sbname = h["SCI"].data.astype(np.float32), f.split("/")[-1]
for f in sorted(glob.glob(REF + "*linearity*.fits")):
    with fits.open(f) as h:
        if h[0].header["DETECTOR"] == P["DETECTOR"]:
            r0 = P["SUBSTRT2"] - h[0].header["SUBSTRT2"]
            C, liname = h["COEFFS"].section[:, r0:r0 + NR, :].astype(np.float32), f.split("/")[-1]
im = np.nanmedian(first[:, -1] - first[:, 0], 0)
im = im - np.nanmedian(im, 0)
y = np.arange(NR)[:, None]
sm = np.array([np.nanmedian(im[:, max(0, i - 8):i + 9], 1) for i in range(2048)]).T
lit = np.nanmax(sm, 0) > 0.05 * np.nanpercentile(sm, 99)
c0 = np.argmax(np.nan_to_num(sm), 0).astype(float)
x = np.arange(2048)
k = lit.copy()
for _ in range(6):
    p = np.polyfit(x[k], c0[k], 3)
    k = lit & (abs(c0 - np.polyval(p, x)) < 1.5)
CEN = np.clip(np.rint(np.polyval(p, x)).astype(int), 1, NR - 2)
D = abs(y - CEN[None])
BOX, CORE, BG = D <= 4, D <= 1, D >= 7


def one(a):
    f, i0, i1 = a
    with fits.open(f) as h:
        d = h["SCI"].section[i0:i1].astype(np.float32)
    d -= SB
    s = np.zeros_like(d)
    for c in C[::-1]:
        s = s * d + c
    out = []
    for z in (d, s):
        q = np.diff(z, axis=1)
        q = np.where(np.isfinite(q), q, np.nan)
        q -= np.nanmedian(np.where(BG, q, np.nan), axis=2, keepdims=True)
        q = np.nan_to_num(q)
        out += [(q * BOX).sum(2).astype(np.float32), (q * CORE).sum(2).astype(np.float32)]
    lev = np.median((s * CORE).max(2), axis=0)
    return out + [lev[None]]


if __name__ == "__main__":
    print(V, DET, "groups", NG, sbname, liname, "trace rows", CEN[[100, 1000, 1900]], "lit", x[lit][[0, -1]], flush=True)
    t, jobs = [], []
    for f in FS:
        with fits.open(f) as h:
            n, p0, it = h["SCI"].shape[0], h[0].header, h["INT_TIMES"].data
            m = (it["integration_number"] >= p0["INTSTART"]) & (it["integration_number"] <= p0["INTEND"])
            t.append(it["int_mid_BJD_TDB"][m].astype(float))
        jobs += [(f, i, min(i + 20, n)) for i in range(0, n, 20)]
    with Pool(NW) as pool:
        r = pool.map(one, jobs, chunksize=1)
    np.savez(f"/scratch/imalsky/unknowns/nirspec/{V}_{DET}.npz", t=np.concatenate(t), lit=lit, level=np.median(np.concatenate([q[4] for q in r]), 0),
             **{n: np.concatenate([q[i] for q in r]) for i, n in enumerate(("raw", "rawcore", "lin", "lincore"))})
    print("done", V, DET, flush=True)
