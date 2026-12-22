"""LSQ paired change from the Stage 4 clip at 9 sigma instead of 5 (same Stage 3), fixed and free (Kipping) LD,
Xue orbit and trim, linear baseline. usage: sig9_lsq.py LC5 LC9"""
import sys
import numpy as np, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl
def load(p):
    d = xr.open_dataset(p); fx, er = d.data.values.copy(), d.err.values.copy()
    print(p.split('/')[-4], "masked points", int(d.mask.values.sum()))
    fx[d.mask.values] = np.nan; er[d.mask.values] = np.nan
    o = {"t": d.time.values.copy(), "flux": fx, "err": er, "ld_quad": d["exotic-ld_quad"].values.copy()}; d.close(); return o
a, b = load(sys.argv[1]), load(sys.argv[2])
for q in (False, True):
    dd, rr = [], []
    for ch in range(25):
        x = fl.Fitter(a, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP).fit(q); y = fl.Fitter(b, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP).fit(q)
        dd.append((y["rp"]**2 - x["rp"]**2)*1e6); rr.append(y["rp_err"]/x["rp_err"])
    print(f"LD {'free' if q else 'fixed'}: depth change 9 minus 5 sigma: mean {np.mean(dd):+.3f} ppm, max |{np.max(np.abs(dd)):.3f}|; err ratio median {np.median(rr):.4f}")
