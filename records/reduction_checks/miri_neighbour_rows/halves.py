"""Does the row-to-row depth pattern repeat? Per row: depth from the first and second half of the transit (shared line
and ramp), and from odd and even integrations. Linear fit about the white-light model; high-passed over 15 rows."""
import sys, glob
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import lib
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"
def job(p):
    L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    d = xr.open_dataset(glob.glob(W + f"none/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage3/*/ap*/*SpecData.h5")[0]).sortby("x")
    x = d.x.values; i = (x >= 230) & (x <= 391) & (x != 352); x = x[i]
    f = np.where(d.optmask.values, np.nan, d.optspec.values)[:, i].astype(float); t = L["t"]
    keep = np.ones(len(t), bool)
    for a, b in lib.clip_list(L, cut): keep[a:b] = False
    f, t = f[keep], t[keep]; f /= np.nanmedian(f, 0); s = 1.4826 * np.nanmedian(np.abs(np.diff(f, axis=0)), 0) / 2**.5
    F = lib.Fitter(L, 10, cut); F.p.rp = np.sqrt(np.median(L["depth_sci"])); bm = lib.batman.TransitModel(F.p, t); q = 1 - bm.light_curve(F.p); D0 = np.median(L["depth_sci"]); q = q / D0
    r1 = np.nanmedian(L["em"]["r1"]) if L["ramp"] else None
    c = [np.ones_like(t), t - t.mean()] + ([np.exp(-r1 * (t - t[0]))] if L["ramp"] else [])
    h = t < L["orb"]["t0"]
    def dep(cols, rows):
        A = np.stack(c + cols, 1)[rows]; Y = f[rows]; out = []
        for j in range(Y.shape[1]):
            y = Y[:, j]; g = np.isfinite(y); g &= np.abs(y - pd.Series(y).rolling(21, center=True, min_periods=5).median().to_numpy()) < 5 * s[j]
            b, *_ = np.linalg.lstsq(A[g], y[g], rcond=None); v = np.var(y[g] - A[g] @ b); C = np.linalg.inv(A[g].T @ A[g]) * v; k = len(c)
            out.append(np.r_[-b[k:], np.sqrt(np.diag(C)[k:])] * 1e6)
        return np.array(out)
    al = np.ones(len(t), bool); hp = lambda v: v - pd.Series(v).rolling(15, center=True, min_periods=5).mean().to_numpy()
    H = dep([q * h, q * np.logical_not(h)], al) if (q[h] > .5).sum() > 50 and (q[np.logical_not(h)] > .5).sum() > 50 else None
    n = np.arange(len(t)); O, E, T = dep([q], n % 2 == 0), dep([q], n % 2 == 1), dep([q], al)
    def rep(a, b, ea, eb):
        a, b = hp(a), hp(b); cov = np.mean(a * b); return f"r={np.corrcoef(a, b)[0,1]:+.2f}, repeating part {np.sign(cov)*np.sqrt(abs(cov)):+.0f} ppm, scatter/err {np.std(a)/np.sqrt(np.mean(ea**2)):.2f} {np.std(b)/np.sqrt(np.mean(eb**2)):.2f}"
    z = f"{p}: all rows scatter/err {np.std(hp(T[:,0]))/np.sqrt(np.mean(T[:,1]**2)):.2f} (median err {np.median(T[:,1]):.0f}); odd/even integrations {rep(O[:,0],E[:,0],O[:,1],E[:,1])}"
    if H is not None: z += f"; transit halves {rep(H[:,0],H[:,1],H[:,2],H[:,3])}"
    # position regressors: does the row pattern follow the spectral gradient (a shift along the dispersion in transit)?
    m = np.nanmedian(np.where(d.optmask.values, np.nan, d.optspec.values), 0)[i]; g = np.gradient(np.log(m), x)
    gh = hp(g); z += f"; row pattern vs d ln F/d row r={np.corrcoef(hp(T[:,0]), gh)[0,1]:+.2f}"
    np.save(W + f"rowdepth_{p}.npy", np.c_[x, T]); return z
if __name__ == "__main__":
    with ProcessPoolExecutor(5) as ex: print("\n".join(ex.map(job, lib.VISITS)))
