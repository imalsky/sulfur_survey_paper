"""Is the 3-row loss special? Same choice (keep rows 1,2,6 of 6) in every other 6-row window, plus row-depth statistics."""
import sys, glob
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace as NS
import numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import lib
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"
def job(a):
    p, r0 = a
    L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    d = xr.open_dataset(glob.glob(W + f"none/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage3/*/ap*/*SpecData.h5")[0]).sortby("x")
    out = []
    for rows in ([r0, r0+1, r0+2, r0+3, r0+4, r0+5], [r0, r0+1, r0+5]):
        s = d.sel(x=[r for r in rows if r != 352])
        f = np.where(s.optmask.values, np.nan, s.optspec.values).astype(float)
        f = pd.DataFrame(f).interpolate(limit_direction="both").to_numpy().sum(1)
        e = np.sqrt(np.nansum(s.opterr.values.astype(float) ** 2, 1))
        q = pd.Series(f); z = (q - q.rolling(21, center=True, min_periods=5).median()).to_numpy()
        good = np.isfinite(f) & (e > 0) & (np.abs(z) < 5 * 1.4826 * np.nanmedian(np.abs(z)))
        ch = int(np.argmin(np.abs(L["wave"] - float(s.wave_1d.mean()))))
        L["d"] = NS(data=NS(values={ch: f}), err=NS(values={ch: np.where(good, e, 1)}), mask=NS(values={ch: np.logical_not(good)}))
        r = lib.fit_one(L, ch, cut, L["ramp"]); out += [r["depth"] * 1e6, r["err"] * 1e6]
    return (p, r0, *out)
if __name__ == "__main__":
    J = [(p, r) for p in lib.VISITS for r in range(290, 386)]
    with ProcessPoolExecutor(6) as ex: R = pd.DataFrame(list(ex.map(job, J, chunksize=6)), columns="p r0 full efull part epart".split())
    R.to_csv(W + "placebo.csv", index=False)
    rows = pd.read_csv(W + "ls.csv"); rows = rows[rows.kind == "row"]
    for p, g in R.groupby("p"):
        x = g.part - g.full; se = np.sqrt(np.maximum(g.epart**2 - g.efull**2, 1)); m = g.r0.isin(range(347, 354)) == False
        y = rows[rows.planet == p].set_index("k").sort_index().loc[290:390]; y = y[y.depth.notna() & (y.index != 352)]
        h = y.depth - y.depth.rolling(9, center=True).median(); h = h.dropna(); lag = [np.corrcoef(h[:-k], h[k:])[0, 1] for k in (1, 2, 3)]
        print(f"{p}: at 349 {float(x[g.r0==349].iloc[0]):+.0f}; elsewhere rms {x[m].std():.0f}, expected from errors {np.sqrt((se[m]**2).mean()):.0f}; row scatter/err {np.std(h/y.err.loc[h.index]):.2f}; lag 1-3 {np.round(lag,2)}")
