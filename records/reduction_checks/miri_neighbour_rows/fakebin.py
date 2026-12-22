"""0.25 um science bins (only row 352 masked), median over bins removed. Is the row-to-row excess tied to the transit? The same fit with one extra transit-shaped dip placed elsewhere in the
visit: scatter over error of its row-to-row amplitude against that of the real transit."""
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
    f = np.where(d.optmask.values, np.nan, d.optspec.values)[:, i].astype(float); t = L["t"]; keep = np.ones(len(t), bool)
    for a, b in lib.clip_list(L, cut): keep[a:b] = False
    B = L["d"].wavelength.values; w = d.wave_1d.values[i]; f = np.stack([np.where(np.isfinite(f[:, k]), f[:, k], np.nanmedian(f[:, k], 0)).sum(1) for k in (np.abs(w - b) <= .125 for b in B)], 1)
    f, t = f[keep], t[keep]; med = np.nanmedian(f, 0); f /= med; s = 1.4826 * np.nanmedian(np.abs(np.diff(f, axis=0)), 0) / 2**.5
    F = lib.Fitter(L, 10, cut); D0 = np.median(L["depth_sci"]); F.p.rp = np.sqrt(D0); t0 = L["orb"]["t0"]
    def q(shift):
        bm = lib.batman.TransitModel(F.p, t - shift); return (1 - bm.light_curve(F.p)) / D0
    dur = np.ptp(t[q(0) > .01]); r1 = np.nanmedian(L["em"]["r1"]) if L["ramp"] else None
    c = [np.ones_like(t), t - t.mean()] + ([np.exp(-r1 * (t - t[0]))] if L["ramp"] else [])
    hp = lambda v: v - np.median(v)
    def fit(sh):
        A = np.stack(c + [q(0)] + ([q(sh)] if sh else []), 1); o = []
        for j in range(f.shape[1]):
            y = f[:, j]; g = np.isfinite(y); g &= np.abs(y - pd.Series(y).rolling(21, center=True, min_periods=5).median().to_numpy()) < 5 * s[j]
            b, *_ = np.linalg.lstsq(A[g], y[g], rcond=None); C = np.linalg.inv(A[g].T @ A[g]) * np.var(y[g] - A[g] @ b)
            o.append((-b[-1] * 1e6, np.sqrt(C[-1, -1]) * 1e6))
        o = np.array(o); return np.sqrt(np.mean((hp(o[:, 0]) / o[:, 1]) ** 2)), np.median(o[:, 1])
    a = fit(0); r = []
    for k in (-1.3, -1, -.7, -.4, .4, .7, 1, 1.3):
        sh = k * dur; m = q(sh) > .5
        if m.sum() > .35 * (q(0) > .5).sum(): z = fit(sh); r.append(f"{k:+.1f}T {z[0]:.2f} ({z[1]:.0f})")
    return f"{p} (transit {dur*24:.1f} h, baseline {np.ptp(t)*24:.1f} h): real transit {a[0]:.2f} (err {a[1]:.0f}); dips elsewhere: " + ", ".join(r)
if __name__ == "__main__":
    with ProcessPoolExecutor(5) as ex: print("\n".join(ex.map(job, lib.VISITS)))
