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
    alt = (Z * sg).mean(1); one = 1 - ((Z - np.outer(alt, sg))**2).sum() / tot
    loc = np.stack([np.convolve((Z * sg)[j], np.ones(21) / 21, "same") for j in range(len(Z))]); lc = 1 - ((Z - loc * sg)**2).sum() / tot
    ps = np.abs(np.fft.rfft(Z, axis=1))**2; ps = ps.mean(0) / ps.mean(); fr = np.fft.rfftfreq(Z.shape[1]); pk = np.argsort(-ps)[:5]
    print(f"{V}: share of 20 min variance above white {1 - noise / tot:.2f}; top patterns {sh[:4]} against noise {nl[:3]}; one odd-even pattern for all rows takes {one:.3f}, a local one (21 rows) {lc:.3f} (chance {1/21:.3f}); power along the rows peaks at frequency (cycles per row) {fr[pk]} with {ps[pk]} of the mean; low (<0.1) {ps[(fr>0)&(fr<.1)].mean():.2f}, mid (0.2-0.3) {ps[(fr>.2)&(fr<.3)].mean():.2f}, high (>0.4) {ps[fr>.4].mean():.2f}")
