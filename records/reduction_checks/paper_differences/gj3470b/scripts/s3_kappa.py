"""Task 3: the transit-shaped part kappa of what the Pegasus row step removes from the aperture.
D(t, x) = A_box - Arow_box (item2 spectra; aperture sums, DN/s per column). Per amplifier and for the whole row:
fit median-over-columns D(t) = a + b t + kappa * T(t) (T = 1 at mid-transit, 0 out; our orbit; our clip), error by
moving-block bootstrap of the residuals (blocks of 10, 20, 40 integrations) and the white-noise error. Also the
implied depth change Delta depth(lambda) = kappa / F(lambda) for the 100 bins and its slope.
usage: s3_kappa.py SPECDIR KEY_A KEY_B"""
import glob
import sys

import batman
import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F  # noqa: E402

sd, ka, kb = sys.argv[1], sys.argv[2], sys.argv[3]
z = [np.load(f) for f in sorted(glob.glob(f"{sd}/seg*.npz"))]
assert len(z) == 9
A = np.concatenate([a[ka] for a in z])
B = np.concatenate([a[kb] for a in z])
d = xr.open_dataset(glob.glob(f"{F.TOP}/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5")[0], engine="h5netcdf")
t = d.time.values
wave = d.wave_1d.values
d.close()
D = A - B
k = F.keep_mask(F.OUR_CLIP)
o = F.OURS_ORBIT
p = batman.TransitParams()
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", [0.15, 0.2]
tr = batman.TransitModel(p, t).light_curve(p) - 1
tr = tr / tr.min()
tl = t - t[k].mean()
X = np.column_stack([np.ones(k.sum()), tl[k], tr[k]])
rng = np.random.default_rng(11)
cols = np.arange(15, 1709)


def kappa(c):
    co, *_ = np.linalg.lstsq(X, c, rcond=None)
    return co, c - X @ co


def boot(c, L, nb=2000):
    co, res = kappa(c)
    n = len(c)
    nblk = int(np.ceil(n / L))
    out = []
    for _ in range(nb):
        idx = (rng.integers(0, n - L + 1, nblk)[:, None] + np.arange(L)[None]).ravel()[:n]
        out.append(kappa(X @ co + res[idx])[0][2])
    return np.std(out)


print(f"{sd} : D = {ka} - {kb}")
for lo, hi in [(15, 512), (512, 1024), (1024, 1536), (1536, 1709), (15, 1709)]:
    m = (cols >= lo) & (cols < hi)
    c = np.nanmedian(D[:, m], axis=1)[k]
    co, res = kappa(c)
    white = np.std(res) * np.sqrt(np.linalg.inv(X.T @ X)[2, 2])
    bs = [boot(c, L) for L in (10, 20, 40)]
    print(f"cols {lo:4d}-{hi:4d}: kappa {co[2]:+.4f} DN/s; white err {white:.4f}; block-bootstrap err L=10/20/40: "
          f"{bs[0]:.4f}/{bs[1]:.4f}/{bs[2]:.4f}")
c = np.nanmedian(D, axis=1)[k]
co, _ = kappa(c)
flux = np.nanmedian(A, axis=0)
edges = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt")
pred = np.array([np.nanmean(co[2] / flux[(wave >= lo) & (wave < hi)]) for lo, hi in edges]) * 1e6
wm = edges.mean(1)
print(f"whole-row kappa {co[2]:+.4f}: predicted Delta depth ({kb} - {ka}) = kappa/F: blue/mid/red {pred[[0, 50, 99]].round(1)} ppm;"
      f" mean {pred.mean():+.1f}; slope {np.polyfit(wm - wm.mean(), pred, 1)[0]:+.1f} ppm/um")
print("aperture flux per column (DN/s) at bins 0/50/99:", [round(float(np.nanmean(flux[(wave >= lo) & (wave < hi)])), 0) for lo, hi in edges[[0, 50, 99]]])
