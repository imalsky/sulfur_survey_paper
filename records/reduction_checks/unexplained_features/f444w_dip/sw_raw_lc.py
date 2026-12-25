"""2.12 um light curve of HD 209458b's F444W visit from the raw readings: last minus first reading, each reading's rows levelled on
their unlit columns, so the level noise that differs between readings drops out. Then the dip window against F444W."""
import sys
from pathlib import Path
import numpy as np
from numpy import logical_not as no
from scipy.ndimage import median_filter
D = "/scratch/imalsky/unknowns/sw209/"
med = np.load(D + "med.npy"); ny, nx = med.shape; yy, xx = np.mgrid[:ny, :nx]; R = np.hypot(xx - 95.6, yy - 35.4)
side = np.abs(np.arange(nx) - 95.6) > 62; rows = np.arange(4, ny)
out = {k: [] for k in ("cds", "ols", "lev")}; ap = [28, 32, 36, 42, 50]; acc = np.zeros((6, ny, nx)); ntot = 0
for seg in range(1, 11):
    r = np.load(D + f"raw_{seg:02d}.npy").astype("f4")
    lev = np.median(r[:, :, :, side], 3); r -= lev[..., None]; acc += r.sum(0); ntot += len(r)
    d = r[:, -1] - r[:, 0]; k = np.arange(6) - 2.5; o = np.tensordot(r, k / (k**2).sum(), (1, 0)) * 5
    for name, q in (("cds", d), ("ols", o)):
        m = np.median(q, 0); sd = 1.4826 * np.median(np.abs(q - m), 0); bad = np.abs(q - m * (np.nansum(q[:, rows][:, :, 60:130], (1, 2)) / m[rows][:, 60:130].sum())[:, None, None]) > 7 * sd; q = np.where(bad, m, q)
        out[name].append(np.stack([(q * ((R < a) & (yy >= 4))).sum((1, 2)) for a in ap], 1))
    out["lev"].append(np.diff(np.median(lev, 2), axis=1)); print(seg, flush=True)
cds, ols, lev = (np.concatenate(out[k]) for k in ("cds", "ols", "lev")); np.savez(D + "raw_lc.npz", cds=cds, ols=ols, lev=lev, ap=ap, ramp=acc / ntot)
nz = lambda f: 1.4826 * np.median(np.abs(np.diff(f) - np.median(np.diff(f)))) / 2**.5 / np.median(f) * 1e6
for n, q in (("last-first", cds), ("line", ols)): print(n, "noise ppm by aperture", dict(zip(ap, np.round([nz(q[:, i]) for i in range(len(ap))]))), "photon", round(1e6 / np.sqrt(2 * np.median(q[:, 2])), 0))
