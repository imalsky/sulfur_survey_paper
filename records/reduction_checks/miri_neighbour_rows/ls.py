"""Production-model least squares (miri_settling/lib.py) on real Stage 4 output of each mask arm, and row by row."""
import glob
import sys
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace as NS

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import lib

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"


def job(a):
    p, kind, k = a
    L = lib.load(p)
    cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    if kind == "row":
        d = xr.open_dataset(glob.glob(W + f"none/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage3/*/ap*/*SpecData.h5")[0])
        i = int(np.flatnonzero(d.x.values == k)[0])
        w = float(d.wave_1d.values[i])
        f = d.optspec.values[:, i].astype(float)
        e = d.opterr.values[:, i].astype(float)
        good = np.logical_not(d.optmask.values[:, i]) & np.isfinite(f) & (e > 0)
        s = pd.Series(np.where(good, f, np.nan))
        r = (s - s.rolling(21, center=True, min_periods=5).median()).to_numpy()
        good &= np.abs(r) < 5 * 1.4826 * np.nanmedian(np.abs(r))
        if good.mean() < 0.5:
            return (p, kind, k, w, np.nan, np.nan, np.nan)
        ch = int(np.argmin(np.abs(L["wave"] - w)))
        L["d"] = NS(data=NS(values={ch: f}), err=NS(values={ch: np.where(good, e, 1)}),
                    mask=NS(values={ch: np.logical_not(good)}))
        fl = np.nanmedian(f)
    else:
        L["d"] = xr.open_dataset(glob.glob(W + f"{kind}/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage4_sci/*/*/*LCData.h5")[0])
        ch, w, fl = k, L["wave"][k], 0
    r = lib.fit_one(L, ch, cut, L["ramp"])
    return (p, kind, k, w, r["depth"] * 1e6, r["err"] * 1e6, fl)


if __name__ == "__main__":
    J = [(p, a, c) for p in lib.VISITS for a in ("prod", "only", "none") for c in range(20)]
    J += [(p, "row", r) for p in lib.VISITS for r in range(215, 393)]
    with ProcessPoolExecutor(6) as ex:
        R = list(ex.map(job, J, chunksize=8))
    pd.DataFrame(R, columns="planet kind k wave depth err flux".split()).to_csv(W + "ls.csv", index=False)
