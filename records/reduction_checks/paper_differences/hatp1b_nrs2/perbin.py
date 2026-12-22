"""Full-data depth per bin (published grid) for several HAT-P-1b NRS2 LCData files, boot.py's fitter (row 0).
usage: perbin.py OUT.csv LABEL=LCDATA [LABEL=LCDATA ...]"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402


def load(fn):
    d = xr.open_dataset(fn)
    flux, err = d.data.values.copy(), d.err.values.copy()
    flux[d.mask.values] = np.nan
    err[d.mask.values] = np.nan
    out = {"t": d.time.values.copy(), "flux": flux, "err": err, "ld": d["exotic-ld_quad"].values.copy(),
           "wave": 0.5 * (d.wave_low.values + d.wave_hi.values), "sky": np.nanmedian(d.skylev.values, axis=1),
           "F": np.nanmedian(flux[:, :400], axis=1)}
    d.close()
    return out


def one(args):
    lab, fn = args
    L = load(fn)
    dep = [fl.Fitter(L, ch, L["ld"][ch]).fit()["rp"] ** 2 * 1e6 for ch in range(L["flux"].shape[0])]
    return lab, L["wave"], np.array(dep), L["F"], L["sky"]


pairs = [a.split("=", 1) for a in sys.argv[2:]]
with Pool(min(len(pairs), 2)) as p:
    res = p.map(one, pairs)
df = pd.DataFrame({"wave": res[0][1]})
for lab, w, dep, F, sky in res:
    assert np.allclose(w, df.wave)
    df[lab], df[f"{lab}_F"], df[f"{lab}_sky"] = dep, F, sky
df.to_csv(sys.argv[1] + ".tmp", index=False)
os.replace(sys.argv[1] + ".tmp", sys.argv[1])
print(df.head())
