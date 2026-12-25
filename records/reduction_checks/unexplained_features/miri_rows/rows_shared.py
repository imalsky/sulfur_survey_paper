"""MIRI rows after the odd-even pattern is out: is the rest shared in time with the trace's motion (each row with its own weight), or is each row on its own, and how does it grow with time scale and flux?"""
import glob, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, xarray as xr
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; sys.path.insert(0, P + "records/reduction_checks/miri_settling")
import lib
def job(p):
    L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    d = xr.open_dataset(sorted(glob.glob(P + f"data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]).sortby("x")
    x = d.x.values; i = (d.wave_1d.values > 5) & (d.wave_1d.values < 10); x = x[i]; w = d.wave_1d.values[i]; f0 = np.where(d.optmask.values.astype(bool), np.nan, d.optspec.values)[:, i].astype(float); t = L["t"]; keep = np.ones(len(t), bool)
    good = np.isfinite(f0).mean(0) > .9; x, w, f0 = x[good], w[good], f0[:, good]
    for a, b in lib.clip_list(L, cut): keep[a:b] = False
    t = t[keep]; med = np.nanmedian(f0[keep], 0); y = f0[keep] / med; m = np.stack([np.nanmean(np.delete(y[:, max(0, k - 5):k + 6], min(k, 5), 1), 1) for k in range(y.shape[1])], 1); r = y / m - 1; r -= np.nanmedian(r, 0); sd = 1.4826 * np.nanmedian(np.abs(r), 0); r = np.nan_to_num(np.where(np.abs(r) < 5 * sd, r, np.nan)); dt = np.median(np.diff(t)) * 1440
    sg = np.where(x % 2 == 0, 1.0, -1.0); lnf = np.log(med); slope = np.gradient(lnf); D = (y - y.mean(1, keepdims=True)) @ (slope - slope.mean()) / ((slope - slope.mean())**2).sum()
    aux = {"x": d.centroid_x.values[keep] if "centroid_x" in d else None, "y": d.centroid_y.values[keep] if "centroid_y" in d else None, "width": d.centroid_sy.values[keep] if "centroid_sy" in d else None, "dispersion": D}
    s = [f"{p}: {r.shape[1]} rows"]
    for mn in (5, 20):
        n = max(int(round(mn / dt)), 1); N = len(r) // n; bn = lambda v: np.nanmean(v[:N * n].reshape(N, n, *v.shape[1:]), 1); q = bn(r); e = sd / np.sqrt(n); z = q / e; z = z - z.mean(0); alt = (z * sg).mean(1); z0 = z - np.outer(alt, sg); tb = np.arange(N) - N / 2
        ex = (z0**2).sum() / ((N - 1) * z.shape[1])
        T = np.stack([tb, tb**2], 1); T = T - T.mean(0); z1 = z0 - T @ np.linalg.lstsq(T, z0, rcond=None)[0]; dof = N - 3; sv = np.linalg.svd(z1, compute_uv=False)**2; rn = np.random.default_rng(0).standard_normal((20, N, z.shape[1])); mock = []
        for g in rn: g = g - g.mean(0); g = g - T @ np.linalg.lstsq(T, g, rcond=None)[0]; mock.append(np.linalg.svd(g, compute_uv=False)[0]**2 / (g**2).sum())
        o = f"   {mn:2d} min: variance over white, odd-even out {ex:.2f}; slow curve out {(z1**2).sum() / (dof * z.shape[1]):.2f}; largest shared pattern {sv[0] / sv.sum():.3f}, second {sv[1] / sv.sum():.3f} (white {np.mean(mock):.3f}); share taken by"
        for k, v in aux.items():
            if v is None: continue
            v = pd.Series(v).fillna(pd.Series(v).median()).to_numpy(); v = np.clip(v, *np.percentile(v, [.5, 99.5])); c = bn(v); c = c - c.mean(); c = c - T @ np.linalg.lstsq(T, c, rcond=None)[0]; o += f" {k} {((c @ z1)**2).sum() / (c @ c) / (z1**2).sum():.3f}"
        s.append(o + f" (chance {1 / dof:.3f})")
        if mn == 20: exr = (z1**2).sum(0) / dof - 1; amp = np.sign(exr) * np.sqrt(np.abs(exr)) * e * 1e6; bl = [np.sqrt(max(np.mean(np.sign(amp) * amp**2 * (np.abs(amp) > 0))[()] if False else np.mean(exr[k] * e[k]**2), 0)) * 1e6 for k in ((w < 6), (w >= 6) & (w < 7.5), (w >= 7.5) & (w < 10))]; s.append(f"      extra drift per row, ppm of its flux, 5-6, 6-7.5, 7.5-10 um: {np.round(bl)}; white error of a row {np.round([np.median(e[k]) * 1e6 for k in ((w < 6), (w >= 6) & (w < 7.5), (w >= 7.5))])}; flux per row and integration {np.round([np.median(med[k]) for k in ((w < 6), (w >= 6) & (w < 7.5), (w >= 7.5))])}")
    return "\n".join(s)
if __name__ == "__main__":
    with ProcessPoolExecutor(5) as ex: print("\n".join(ex.map(job, lib.VISITS)))
