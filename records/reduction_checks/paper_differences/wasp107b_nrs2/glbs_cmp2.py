"""One WASP-107b NRS2 variant LC set fitted as production (fixed production LD, our orbit, production clip), compared
with Sing et al. 2024, with the MAST x1dints depths and with our production least-squares depths.
usage: glbs_cmp.py LABEL LCDATA NPROC
"""
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

LABEL, LCF = sys.argv[1], sys.argv[2]
fl.NPROC = int(sys.argv[3])
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/logs/glbs"
DET = os.environ.get("DET", "nrs2")
base = fl.load(DET)
if LCF.startswith("binned:"):
    # Stage 3 SpecData binned onto the pub grid with the production column mask (as boot.py); box or optimal
    import glob
    import re

    import h5py

    _, path, kind = LCF.split(":")
    edges = np.loadtxt(f"{fl.TOP}/{DET}/bins_pub.txt")
    ecf = open(glob.glob(f"{fl.TOP}/ecf/{DET}/s4_pub/*.ecf")[0]).read()
    masked = {int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ecf, re.M).group(1))}
    h = h5py.File(path, "r")
    wave, xcol = h["wave_1d"][:], h["x"][:].astype(int)
    if kind == "box":
        sp, var, bad = h["stdspec"][:], h["stdvar"][:], np.zeros(h["stdspec"].shape, bool)
    else:
        sp, var, bad = h["optspec"][:], h["opterr"][:] ** 2, h["optmask"][:].astype(bool)
    h.close()
    good = np.logical_not(bad | np.logical_not(np.isfinite(sp)))
    colok = np.array([c not in masked for c in xcol])
    flux = np.full((len(edges), sp.shape[0]), np.nan)
    err = np.full_like(flux, np.nan)
    for i, (lo, hi) in enumerate(edges):
        sel = (wave >= lo) & (wave < hi) & colok
        g = sel[None, :] & good
        n_exp, n_ok = sel.sum(), g.sum(1)
        flux[i] = np.where(g, sp, 0).sum(1) * n_exp / np.maximum(n_ok, 1)
        err[i] = np.sqrt(np.where(g, var, 0).sum(1)) * n_exp / np.maximum(n_ok, 1)
    lc = dict(base, flux=flux, err=err)
else:
    d = xr.open_dataset(LCF)
    flux, err = d.data.values.copy(), d.err.values.copy()
    flux[d.mask.values] = np.nan
    err[d.mask.values] = np.nan
    lc = dict(base, flux=flux, err=err, y=d.centroid_y.values.copy(), sy=d.centroid_sy.values.copy())
    assert np.allclose(d.time.values, base["t"])
    d.close()
keep = fl.keep_mask(len(base["t"]))
prod = fl.production(DET)
W = prod.wave.to_numpy()
dS, eS = fl.reference(DET, prod)
x1 = pd.read_csv(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/logs/x1d_depths_w107_{DET}.csv").set_index("wave").reindex(W, method="nearest", tolerance=1e-5).reset_index()
X1OK = np.isfinite(x1.depth.to_numpy())
pb = fl.run_case(DET, base["ld_quad"], fl.OURS[DET], keep)
va = fl.run_case(DET, base["ld_quad"], fl.OURS[DET], keep, lc=lc)
ea, ep = (2 * va.rp * va.rp_err * 1e6).to_numpy(), (2 * pb.rp * pb.rp_err * 1e6).to_numpy()
da, dp = va.d.to_numpy(), pb.d.to_numpy()


def hp(y, n=15):
    s = pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()
    return y - s


bS, bX = fl.bar(W, da, ea, dS, eS), fl.bar(W[X1OK], da[X1OK], ea[X1OK], x1.depth.to_numpy()[X1OK], x1.err.to_numpy()[X1OK])
bP = fl.bar(W, da, ea, dp, ep)
lines = [
    f"{LABEL}: vs Sing slope {bS['slope']:+.1f} ({bS['n_sigma']:.2f} sig), err ratio {np.median(ea / eS):.3f}, "
    f"high-pass corr {np.corrcoef(hp(da), hp(dS))[0, 1]:.3f}",
    f"{LABEL}: vs x1d slope {bX['slope']:+.1f} ({bX['n_sigma']:.2f} sig), high-pass corr {np.corrcoef(hp(da[X1OK]), hp(x1.depth.to_numpy()[X1OK]))[0, 1]:.3f}",
    f"{LABEL}: vs production lsq slope {bP['slope']:+.1f} ({bP['n_sigma']:.2f} sig), mean {np.mean(da - dp):+.1f} ppm, "
    f"high-pass corr {np.corrcoef(hp(da), hp(dp))[0, 1]:.3f}; production vs x1d high-pass corr "
    f"{np.corrcoef(hp(dp[X1OK]), hp(x1.depth.to_numpy()[X1OK]))[0, 1]:.3f}",
]
pd.DataFrame({"wave": W, "d": da, "e": ea, "d_prod": dp, "d_sing": dS, "d_x1d": x1.depth}).to_csv(f"{OUT}/cmp_{DET}_{LABEL}.csv.tmp", index=False)
os.replace(f"{OUT}/cmp_{DET}_{LABEL}.csv.tmp", f"{OUT}/cmp_{DET}_{LABEL}.csv")
with open(f"{OUT}/cmp_{DET}_{LABEL}.log.tmp", "w") as f:
    f.write("\n".join(lines) + "\n")
os.replace(f"{OUT}/cmp_{DET}_{LABEL}.log.tmp", f"{OUT}/cmp_{DET}_{LABEL}.log")
print("\n".join(lines))
