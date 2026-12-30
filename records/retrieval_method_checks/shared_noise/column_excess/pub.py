"""Test 1: our columns on the Zhang et al. and Fu et al. bins, all against one model; and the column term's size in our bins."""
import numpy as np, pandas as pd, cl
SN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise"; PUB = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/HD189733b/F322W2_%s.csv"
n = np.load(cl.X + "native.npz"); o = np.argsort(n["wl"]); wl, base = n["wl"][o], n["base"][o]; r = np.load(SN + "/reweight/resid_F322W2.npz")
fine = np.linspace(2.39, 4.05, 33201)
def binit(lo, hi): f = np.interp(fine, wl, base); c = np.r_[0, np.cumsum(f)]; a, b = np.searchsorted(fine, lo), np.searchsorted(fine, hi); return (c[b] - c[a]) / (b - a)
# smooth correction of one row's spectrum to the posterior mean, from our bins
mm = binit(r["lo"], r["hi"]); post = np.load(SN + "/reweight/model_F322W2.npz")["mu"]; corr = lambda w: np.interp(w, r["wl"], post - mm)
q = np.load(cl.X + "depth_HD189733b.npz"); d = cl.load("HD189733b"); ref = float(d.epf["rp"]) ** 2; u = np.isin(d.x, q["x"])
def detr(v, x, s, k): p = np.polyfit(x, v, k, w=1 / s); return v - np.polyval(p, x)
rng = np.random.default_rng(2)
for lab in ("Fu", "Zhang"):
    t = pd.read_csv(PUB % lab); lo, hi, w = t.wave_low.values, t.wave_hig.values, t.wave.values; dp = t["rp/rs"].values ** 2; s = 2 * t["rp/rs"].values * 0.5 * (t["rp/rs_err_low"] + t["rp/rs_err_hih"]).values
    k = (lo > 2.45) & (hi < 3.995); lo, hi, w, dp, s = (v[k] for v in (lo, hi, w, dp, s))
    best = None
    for sh in np.arange(-0.05, 0.0501, 0.0025):  # their wavelength map may differ from ours
        F = np.array([d.F[(d.wave >= a + sh) & (d.wave < b + sh)].sum(0) for a, b in zip(lo, hi)]); D, P = cl.depths(d, F, w + sh, ref)
        g = detr(D - dp, w, s, 1); c = (g ** 2 / s**2).sum()
        if best is None or c < best[0]: best = (c, sh, D, F, P)
        if abs(sh) < 1e-9: zero = (c, sh, D, F, P)
    for tag, (c, sh, D, F, P) in (("as published", zero), ("best shift", best)):
        m = binit(lo + sh, hi + sh) + corr(w + sh); nn = F / F.mean(1)[:, None]; f0 = cl.filt(d, [0.1, 0.1], ref)[1]
        X = np.stack([f0, f0 * (d.t - d.t.mean()), 1 - f0], 1); res = nn - nn @ np.linalg.pinv(X).T @ X.T; S = np.cov(res); N = S * (P @ P.T)  # the photons' own covariance, white in time
        ours, th = detr(D - m, w, s, 1), detr(dp - m, w, s, 1); ncol = np.array([((d.wave >= a + sh) & (d.wave < b + sh)).sum() for a, b in zip(lo, hi)])
        H = np.eye(len(w)) - np.stack([w * 0 + 1, w], 1) @ np.linalg.pinv(np.stack([w * 0 + 1, w], 1) / s[:, None]) / s[None]
        noise = np.trace(H @ N @ H.T) / len(w); ex = 9300 / ncol.mean()
        print(f"{lab} {tag} (shift {sh*1e3:+.1f} nm), {len(w)} bins of {ncol.mean():.0f} columns: residual about the model, ours {ours.std()*1e6:.0f}, theirs {th.std()*1e6:.0f}, ours-theirs {(ours-th).std()*1e6:.0f} ppm; r {np.corrcoef(ours, th)[0,1]:.2f}; shared photon noise {noise**.5*1e6:.0f} ppm, column term {ex**.5:.0f} ppm; their quoted error {np.median(s)*1e6:.0f}")
        cv = np.mean(ours * th) * 1e12; print(f"     covariance ours x theirs {cv:.0f} ppm2 against photons alone {noise*1e12:.0f}: excess in both {cv-noise*1e12:.0f} +- {np.sqrt((ours.var()*th.var()+np.mean(ours*th)**2)/len(w))*1e12:.0f}; column term predicts {ex:.0f}")
C, A, y = r["C"], r["A"], r["y"]; nc = np.array([((d.wave >= a) & (d.wave < b)).sum() for a, b in zip(r["lo"], r["hi"])])
def chi(C, A): Ci = np.linalg.inv(C); z = y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y); return z @ Ci @ z
for v in (0, 9300, 6900): e = np.diag(v / nc) * 1e-12; print(f"column term {v} ppm2 a column = {np.sqrt(v/nc.mean()):.0f} ppm a bin: chi2 {chi(C+e, A[:, :1]):.1f}/45, +12 PCs {chi(C+e, A):.1f}/33")
