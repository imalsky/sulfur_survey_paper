"""How long do the single-row MIRI drifts last? Covariance of each row's 5 min means with itself at later times (white noise drops out), odd-even pattern out, against simulated drifts of one decay time put through the same steps."""
import glob, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, xarray as xr
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; sys.path.insert(0, P + "records/reduction_checks/miri_settling")
import lib
def job(p):
    L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    d = xr.open_dataset(sorted(glob.glob(P + f"data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]).sortby("x")
    x = d.x.values; i = (d.wave_1d.values > 5) & (d.wave_1d.values < 10); x = x[i]; f0 = np.where(d.optmask.values.astype(bool), np.nan, d.optspec.values)[:, i].astype(float); t = L["t"]; keep = np.ones(len(t), bool)
    good = np.isfinite(f0).mean(0) > .9; x, f0 = x[good], f0[:, good]
    for a, b in lib.clip_list(L, cut): keep[a:b] = False
    t = t[keep]; dt = np.median(np.diff(t)) * 1440; n = max(int(round(5 / dt)), 1); N = len(t) // n; sg = np.where(x % 2 == 0, 1.0, -1.0); lags = [1, 2, 4, 6, 9, 12, 18, 24]
    def cov(y):
        m = np.stack([np.nanmean(np.delete(y[:, max(0, k - 5):k + 6], min(k, 5), 1), 1) for k in range(y.shape[1])], 1); r = y / m - 1; r -= np.nanmedian(r, 0); r = np.where(np.abs(r) < 7.4 * np.nanmedian(np.abs(r), 0), r, np.nan); q = np.nan_to_num(np.nanmean(r[:N * n].reshape(N, n, -1), 1)); q = q - np.outer((q * sg).mean(1), sg); q -= q.mean(0)
        return np.array([np.mean((q[:-l] * q[l:]).mean(0)) for l in lags if l < N - 3]), [np.mean((q[:-1] * q[1:]).mean(0)[k::4]) for k in range(4)]
    y = f0[keep] / np.nanmedian(f0[keep], 0); c, part = cov(y); er = np.std(part) / 2 / max(abs(c[0]), 1e-12); s = 1.4826 * np.nanmedian(np.abs(np.diff(y, axis=0)), 0) / 2**.5; rng = np.random.default_rng(1); best = []
    for tau in (5, 10, 20, 40, 80, 160, 320, 1e4):
        sims = []
        for _ in range(4):
            a = np.exp(-dt / tau); g = np.zeros(y.shape); g[0] = rng.standard_normal(y.shape[1]); e = rng.standard_normal(y.shape) * np.sqrt(1 - a**2)
            for k in range(1, len(g)): g[k] = a * g[k - 1] + e[k]
            sims.append(cov(1 + 4e-4 * g + s * rng.standard_normal(y.shape))[0])
        m = np.mean(sims, 0); amp = (c @ m) / (m @ m); best.append((float(((c - amp * m)**2).sum() / (c**2).sum()), tau, float(np.sqrt(max(amp, 0)) * 400)))
    b = min(best); return f"{p}: covariance at " + ", ".join(f"{l * n * dt:.0f} min {v / c[0]:+.2f}" for l, v in zip(lags, c)) + f" (of the first, +-{er:.2f}); size {np.sqrt(c[0]) * 1e6:.0f} ppm; best decay time {b[1]:.0f} min with {b[2]:.0f} ppm per row; misfit by decay time " + ", ".join(f"{k:.0f}: {m:.3f}" for m, k, _ in best)
if __name__ == "__main__":
    with ProcessPoolExecutor(5) as ex: print("\n".join(ex.map(job, lib.VISITS)))
