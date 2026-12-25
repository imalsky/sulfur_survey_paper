"""Does the odd-even row pattern make the MIRI bins' extra scatter? The fake-dip test of miri_neighbour_rows/fakebin.py on the finished Stage 3 rows, as they are and with the pattern taken out of each row."""
import glob, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, xarray as xr
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; sys.path.insert(0, P + "records/reduction_checks/miri_settling")
import lib
def job(p):
    L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    d = xr.open_dataset(sorted(glob.glob(P + f"data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]).sortby("x")
    x = d.x.values; i = (x >= 230) & (x <= 391); x = x[i]; w = d.wave_1d.values[i]; f0 = np.where(d.optmask.values.astype(bool), np.nan, d.optspec.values)[:, i].astype(float); t = L["t"]; keep = np.ones(len(t), bool)
    good = np.isfinite(f0).mean(0) > .9; x, w, f0 = x[good], w[good], f0[:, good]
    for a, b in lib.clip_list(L, cut): keep[a:b] = False
    f0, t = f0[keep], t[keep]; med = np.nanmedian(f0, 0); y = f0 / med; m = np.stack([np.nanmean(np.delete(y[:, max(0, k - 5):k + 6], min(k, 5), 1), 1) for k in range(y.shape[1])], 1); r = y / m - 1; sd = 1.4826 * np.nanmedian(np.abs(r), 0); r = np.where(np.abs(r) < 5 * sd, r, np.nan)
    sg = np.where(x % 2 == 0, 1.0, -1.0); n = max(int(20 / (np.median(np.diff(t)) * 1440)), 3); mid = (w > 5) & (w < 10); wt = np.where(mid, 1 / sd**2, 0)
    A = np.nansum(np.nan_to_num(r) * sg * wt, 1) / wt.sum(); A = pd.Series(A).rolling(n, center=True, min_periods=n // 3).mean().to_numpy(); A = A - np.median(A)
    R = pd.DataFrame(np.nan_to_num(r)).rolling(n, center=True, min_periods=n // 3).mean().to_numpy(); bb = np.digitize(w, [5, 6, 7, 8, 9]); g = np.array([((R[:, bb == j] * sg[bb == j]).mean(1) @ A) / (A @ A) if (bb == j).any() else 0 for j in range(6)]); g[0] = g[1]
    B = L["d"].wavelength.values; F = lib.Fitter(L, 10, cut); D0 = np.median(L["depth_sci"]); F.p.rp = np.sqrt(D0)
    def q(shift): return (1 - lib.batman.TransitModel(F.p, t - shift).light_curve(F.p)) / D0
    dur = np.ptp(t[q(0) > .01]); r1 = np.nanmedian(L["em"]["r1"]) if L["ramp"] else None
    c = [np.ones_like(t), t - t.mean()] + ([np.exp(-r1 * (t - t[0]))] if L["ramp"] else []); hp = lambda v: v - np.median(v); out = {}
    for name, corr in (("as is", 0.0), ("pattern out", 1.0)):
        fc = f0 * (1 - corr * A[:, None] * sg * g[bb]); f = np.stack([np.where(np.isfinite(fc[:, k]), fc[:, k], np.nanmedian(fc[:, k], 0)).sum(1) for k in (np.abs(w - b) <= .125 for b in B)], 1); f /= np.nanmedian(f, 0); s = 1.4826 * np.nanmedian(np.abs(np.diff(f, axis=0)), 0) / 2**.5
        def fit(sh):
            X = np.stack(c + [q(0)] + ([q(sh)] if sh else []), 1); o = []
            for j in range(f.shape[1]):
                v = f[:, j]; k = np.isfinite(v) & (np.abs(v - pd.Series(v).rolling(21, center=True, min_periods=5).median().to_numpy()) < 5 * s[j]); b, *_ = np.linalg.lstsq(X[k], v[k], rcond=None); C = np.linalg.inv(X[k].T @ X[k]) * np.var(v[k] - X[k] @ b); o.append((-b[-1] * 1e6, np.sqrt(C[-1, -1]) * 1e6))
            o = np.array(o); blue = B < 7.5; red = B >= 7.5; z = hp(o[:, 0]) / o[:, 1]; return np.sqrt(np.mean(z**2)), np.sqrt(np.mean(z[blue]**2)), np.sqrt(np.mean(z[red]**2)), np.median(o[:, 1]), o[:, 0]
        a = fit(0); res = []
        for k in (-1.3, -1, -.7, -.4, .4, .7, 1, 1.3):
            sh = k * dur
            if (q(sh) > .5).sum() > .35 * (q(0) > .5).sum(): z = fit(sh); res.append((k, *z[:4]))
        out[name] = (a, np.array(res))
    a, b = out["as is"], out["pattern out"]; dd = b[0][4] - a[0][4]; s_ = [f"{p}: pattern size by um {np.round(g[1:], 2)}; real transit moves by {np.std(dd):.0f} ppm rms, {np.abs(dd).max():.0f} at most (bin error {a[0][3]:.0f})"]
    for name in out: v = out[name][1]; s_.append(f"   {name:12s} fake dips, scatter over error by position " + ", ".join(f"{k:+.1f}T {z:.2f}" for k, z in v[:, :2]) + f"; median {np.median(v[:, 1]):.2f}, below 7.5 um {np.median(v[:, 2]):.2f}, above {np.median(v[:, 3]):.2f}")
    return "\n".join(s_)
if __name__ == "__main__":
    with ProcessPoolExecutor(5) as ex: print("\n".join(ex.map(job, lib.VISITS)))
