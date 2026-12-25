"""MIRI single-row drifts in the finished light curves' own input (Stage 3 rows, sky and 390 Hz noise removed): size, time scale, additive or proportional, steps or smooth."""
import glob, h5py, numpy as np, sys, contextlib, io
base = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/unexplained_features/miri_rows/groups_depth.py").read().split("\nap = z[")[0].replace(".npz\")", "_rows.npz\")", 1).replace('rows = z["rows"]', "rows = None")
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for V in ("HD209458b", "WASP-80b", "WASP-107b", "WASP-39b", "HAT-P-12b"):
    sys.argv = ["x", V]
    with contextlib.redirect_stdout(io.StringIO()): exec(base)
    f = sorted(glob.glob(f"{P}{V}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]
    with h5py.File(f) as h: S = h["optspec"][:].astype(float); w = h["wave_1d"][:]; ts = h["time"][:]; mk = h["optmask"][:].astype(bool) if "optmask" in h else np.zeros(S.shape, bool)
    S = np.where(mk, np.nan, S); use = (w > 5) & (w < 10) & (np.isfinite(S).mean(0) > .9); y = S[:, use]; lam = w[use]; y = y[:len(t)]; k = keep[:len(y)]; med = np.nanmedian(y, 0); y = y / med; dt = np.median(np.diff(ts)) * 1440
    m = np.stack([np.nanmean(np.delete(y[:, max(0, i - 5):i + 6], min(i, 5), 1), 1) for i in range(y.shape[1])], 1); r = (y / m)[k]; r -= np.nanmedian(r, 0); sd = 1.4826 * np.nanmedian(np.abs(r), 0); r = np.where(np.abs(r) < 5 * sd, r, np.nan)
    def bins(mn): n = max(int(mn / dt), 1); N = len(r) // n; q = np.nanmean(r[:N * n].reshape(N, n, -1), 1); return q, sd / np.sqrt(n)
    fac = [(mn, round(float(np.median(np.nanstd(bins(mn)[0], 0) / bins(mn)[1])), 2)) for mn in (1, 3, 10, 20, 40, 60)]
    q, e = bins(20); q = np.nan_to_num(q); ex = np.sqrt(np.clip(np.nanvar(q, 0) - e**2, 0, None)); z_ = q / e; u, s_, v = np.linalg.svd(z_ - z_.mean(0), full_matrices=False); sh = s_**2 / (s_**2).sum(); nl = np.linalg.svd(np.random.default_rng(1).standard_normal(q.shape), compute_uv=False)**2; nl /= nl.sum()
    ln = np.mean([np.corrcoef(z_[:, i], z_[:, i + 1])[0, 1] for i in range(q.shape[1] - 1)]); l2 = np.mean([np.corrcoef(z_[:, i], z_[:, i + 2])[0, 1] for i in range(q.shape[1] - 2)]); d1 = np.diff(q, axis=0); step = np.max(np.abs(d1), 0) / np.sqrt((d1**2).sum(0)); d = L["d"]
    np.set_printoptions(precision=3, suppress=True, linewidth=200)
    rows_ = np.flatnonzero(use); sg = np.where((rows_ + int(x1[0])) % 2 == 0, 1.0, -1.0); Z = z_ - z_.mean(0); tot = (Z**2).sum(); noise = Z.size
    R0 = np.nan_to_num(q - q.mean(0)); wgt = 1 / e**2; A = (R0 * sg * wgt).sum(1) / wgt.sum() * 1e6; eA = 1e6 / np.sqrt(wgt.sum())
    print(V, "odd-even amplitude (ppm, 20 min means, error %.0f):" % eA, np.round(A).astype(int)); tb = np.arange(len(A)) / 3
    cc = {}
    for nme in ("centroid_y", "centroid_sy", "centroid_x"):
        c = np.nan_to_num(d[nme].values, nan=np.nanmedian(d[nme].values))[:len(y)][k]; n = max(int(20 / dt), 1); c = c[:len(c) // n * n].reshape(-1, n).mean(1)[:len(q)]; cc[nme] = round(float(np.corrcoef(c, A)[0, 1]), 2)
    fl = np.nanmean((y / 1.0)[k], 1); n = max(int(20 / dt), 1); fl = fl[:len(fl) // n * n].reshape(-1, n).mean(1)[:len(q)]; cc["flux"] = round(float(np.corrcoef(fl, A)[0, 1]), 2); cc["time"] = round(float(np.corrcoef(tb, A)[0, 1]), 2)
    b = np.digitize(lam, [5, 6, 7, 8, 9, 10]); amp = np.array([[(R0[:, b == jj] * sg[b == jj]).mean(1) @ A / (A @ A) for jj in range(1, 6)]]) ; print("   correlation with", cc, "| size by um, 5-6 to 9-10, of the mean:", np.round(amp[0] * 1e6, 2), "| in counts:", np.round(amp[0] * 1e6 * np.array([med[b == jj].mean() for jj in range(1, 6)]) / med.mean(), 2))
    rr = np.nan_to_num((y / m) - 1); ww = 1 / sd**2; ai = (np.clip(rr, -5 * sd, 5 * sd) * sg * ww).sum(1) / ww.sum()
    n_ = np.array([((lam >= l) & (lam < l + .25)).sum() for l in np.arange(5, 10, .25)]); im = np.array([(sg * ((lam >= l) & (lam < l + .25))).sum() for l in np.arange(5, 10, .25)])
    sc = np.interp(np.arange(5.125, 10, .25), [5.5, 6.5, 7.5, 8.5, 9.5], amp[0] * 1e6); t_, tr = t[:len(ai)], s[:len(ai)]; kk = keep[:len(ai)]; X = np.column_stack([B[:len(ai)], -tr])[kk]; c = np.linalg.lstsq(X, ai[kk], rcond=None)[0]; Xl = X[:, [0, 1, 3]]; c2 = np.linalg.lstsq(Xl, ai[kk], rcond=None)[0]
    print("   false depth of the full pattern: %.0f ppm with the ramp, %.0f with a line; per bin (rows, imbalance):" % (c[3] * 1e6, c2[2] * 1e6), list(zip(n_.tolist(), im.astype(int).tolist()))); print("   false depth per 0.25 um bin, ppm:", np.round(c[3] * 1e6 * im / n_ * sc, 1))
