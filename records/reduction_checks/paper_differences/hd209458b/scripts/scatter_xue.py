"""Least-squares (fixed LD, Xue orbit and trim, linear) scatter_mult and white-noise depth errors per channel, for
production and all-Xue-settings Stage 4 light curves; also per-point err (photon+read) ratio between the two.
usage: scatter_xue.py PROD_LCDATA XUE_LCDATA"""
import sys
import numpy as np, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl
def load(p):
    d = xr.open_dataset(p); fx, er = d.data.values.copy(), d.err.values.copy()
    fx[d.mask.values] = np.nan; er[d.mask.values] = np.nan
    o = {"t": d.time.values.copy(), "flux": fx, "err": er, "wave_low": d.wave_low.values, "wave_hi": d.wave_hi.values, "ld_quad": d["exotic-ld_quad"].values.copy()}
    d.close(); return o
P, X = load(sys.argv[1]), load(sys.argv[2])
print("ch  wave   sm_prod sm_xue  relerr_prod relerr_xue  relerr_x/p  scat_x/scat_p  rperr_x/p")
rows = []
for ch in range(25):
    a = fl.Fitter(P, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP).fit()
    b = fl.Fitter(X, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP).fit()
    ea = np.nanmedian(P["err"][ch] / P["flux"][ch]); eb = np.nanmedian(X["err"][ch] / X["flux"][ch])
    sa, sb = np.std(a["resid"]), np.std(b["resid"])
    rows.append((a["scatter_mult"], b["scatter_mult"], eb / ea, sb / sa, b["rp_err"] / a["rp_err"]))
    print(f"{ch:2d} {0.5*(P['wave_low'][ch]+P['wave_hi'][ch]):.3f}  {a['scatter_mult']:.3f}  {b['scatter_mult']:.3f}   {ea*1e6:7.1f} {eb*1e6:7.1f}   {eb/ea:.3f}   {sb/sa:.3f}   {b['rp_err']/a['rp_err']:.3f}")
r = np.array(rows)
print("median sm_prod %.3f sm_xue %.3f; n(sm_xue>1.6) %d of 25; relerr x/p %.3f; scatter x/p %.3f; rp err x/p %.3f" % (np.median(r[:,0]), np.median(r[:,1]), np.sum(r[:,1]>1.6), np.median(r[:,2]), np.median(r[:,3]), np.median(r[:,4])))
