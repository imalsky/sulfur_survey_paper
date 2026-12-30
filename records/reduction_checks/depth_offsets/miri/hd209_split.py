"""HD 209458b: split the remainder after their orbit and LD into (ours - their light curves, same fit) and (their
light-curve branch - column 3). Their netCDF holds the first-and-last-group-masked branch (notes.md "MIRI pass-bar
traces: HD 209458b": cut 10,000 and linear give column 4); column 3 masks the last group only."""
import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

from lsqlib import OUT, PAPER

RAW = PAPER + "/records/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant/"
nc = xr.open_dataset(RAW + "transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc")
leaves = np.loadtxt(RAW + "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)
base = pd.read_csv(OUT / "base_HD209458b_MIRI_LRS.csv")
var = pd.read_csv(OUT / "hd209_variants_bins.csv")
n = len(base)
t0 = float(nc.t0.values[0])
t_all = nc.times.values + t0
CUT_FROM_2000 = 8000  # the netCDF starts at integration 2000; the short baseline cuts 10,000


def fit(ch):
    k = nc.time_mask.values[ch].astype(bool)
    f = nc.light_curves.values[ch]
    # time_mask True = keep or drop? take the convention that gives more kept points
    if k.mean() < 0.5:
        k = ~k
    k &= np.isfinite(f)
    k[:CUT_FROM_2000] = False
    t, f = t_all[k], f[k]
    f = f / np.median(f)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = t0, float(nc.period.values[0]), 0.12, float(nc.a.values[0]), float(nc.inc.values[0]), 0.0, 90.0
    p.limb_dark = "quadratic"
    p.u = [float(nc.limb_darkening_coeff_u1.values[ch]), float(nc.limb_darkening_coeff_u2.values[ch])]
    bm = batman.TransitModel(p, t)
    tc = t - t0

    def model(x):
        p.rp = x[0]
        return bm.light_curve(p) * (x[1] + x[2] * tc)

    r = least_squares(lambda x: f - model(x), [0.12, 1.0, 0.0], x_scale="jac", xtol=1e-12, ftol=1e-12)
    return r.x[0] ** 2, int(k.sum())


T = np.array([fit(ch)[0] for ch in range(n)]) * 1e6
print("kept points ch0:", fit(0)[1])
col = {k: leaves[:n, 1 + 2 * (k - 1)] * 1e6 for k in (1, 2, 3, 4)}
assert np.allclose(col[3], base.d_pub * 1e6, atol=0.05), "column 3 is not the reference"
w = base.w.to_numpy()


def wm(x):
    return float(np.sum(w * x) / np.sum(w))


def line(name, x):
    print(f"{name:55s} weighted {wm(x):7.1f}  err {np.std(x, ddof=1) / np.sqrt(n):5.1f}  median {np.median(x):7.1f}")


line("ours production - column 3 (the table offset)", var["prod"] - col[3])
line("ours, their orbit+LD - column 3 (remainder)", var["orbit_ld"] - col[3])
line("their LCs refit (cut 10k, linear) - column 4 (repro check)", T - col[4])
line("ours, their orbit+LD - their LCs, same fit (Stage 1-4 data)", var["orbit_ld"] - T)
line("column 4 - column 3 (their first+last vs last-group mask)", col[4] - col[3])
line("sum of the last three", (var["orbit_ld"] - T) + (T - col[4]) + (col[4] - col[3]))
pd.DataFrame(dict(wave=base.wave, theirs_refit=T, col3=col[3], col4=col[4], ours_orbit_ld=var["orbit_ld"])).to_csv(
    OUT / "hd209_split_bins.csv", index=False)
