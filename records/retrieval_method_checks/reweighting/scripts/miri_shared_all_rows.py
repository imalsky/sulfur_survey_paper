"""Reweight a finished fit to the MIRI shared errors with all its rows: exact spectra where computed, an emulator elsewhere. comb.py CASE [OUT.npy N]"""
import glob, sys
import numpy as np, jax
jax.config.update("jax_enable_x64", True)
from pathlib import Path
from retrieval_framework.nautilus_report import config_from_json
from retrieval_framework.nuisance import make_nuisance_marginal
import jax.numpy as jnp
c = sys.argv[1]; V = dict(hd209458b="HD209458b", wasp80b="WASP-80b", wasp107b="WASP-107b", wasp39b="WASP-39b", hatp12b="HAT-P-12b")[c]; run = Path(f"output/survey/{c}_all_nautilus"); cfg = config_from_json(run / "config.json"); np.set_printoptions(precision=2, suppress=True, linewidth=200)
o = np.load(run / "observations.npz"); g = o["group"].astype(str); gs = [cfg.offset_reference] + [k for k in dict.fromkeys(g) if k != cfg.offset_reference]; m = g == "MIRI"
W = "/scratch/imalsky/unknowns/rew/"; parts = [("final", "mu")] + [(t, t + "mu") for t in ("new1", "new2") if glob.glob(f"{W}{c}_{t}mu_*")]; rs, ms = [], []
for t, tm in parts:
    q_ = np.load(f"{W}{c}_{t}.npz"); q_ = {x: q_[x] for x in ("row", "theta", "log_l", "log_w", "iw", "names")}; mm_ = np.full((len(q_["iw"]), len(g)), np.nan)
    for f in glob.glob(f"{W}{c}_{tm}_*of5.npz"): z = np.load(f); mm_[z["k"]] = z["mu"]
    rs.append(q_); ms.append(mm_)
r = {x: np.concatenate([q_[x] for q_ in rs]) for x in ("row", "theta", "log_l", "log_w", "iw")}; r["names"] = rs[0]["names"]; mu = np.concatenate(ms)
k = np.isfinite(mu).all(1); mu, th, iw, L = mu[k], r["theta"][k], r["iw"][k], r["log_l"][k]; iw = iw / iw.sum(); names = [str(x) for x in r["names"]]
def like(depth, sigma, corr): N = make_nuisance_marginal(cfg, gs, g, corr); f = jax.jit(jax.vmap(lambda q: N.log_marginal(N.stats(q, jnp.asarray(depth), jnp.asarray(sigma)), jnp.asarray(sigma)))); return np.asarray(f(jnp.asarray(mu)))
d0, s0, R0 = o["depth"], o["sigma"], o["correlation"]; L0 = like(d0, s0, R0); print(c, "rows", k.sum(), "effective", round(1 / (iw**2).sum()), "| recomputed minus saved log-likelihood: mean", (L0 - L).mean(), "sd", (L0 - L).std(), "largest", np.abs(L0 - L).max())
Q = np.load("/scratch/imalsky/unknowns/rew/shared.npy", allow_pickle=True).item()[V]; ix = [int(np.argmin(np.abs(Q["lo"] - a))) for a in o["wl_lo"][m]]; assert np.allclose(Q["lo"][ix], o["wl_lo"][m], atol=1e-6); s, rr = np.zeros(len(g)), np.zeros(len(g)); s[m], rr[m] = Q["s"][ix], Q["r"][ix]
C0 = np.outer(s0, s0) * R0; SH = ["lnZ", "c_o", "s_o", "lnKzz", "Tirr", "log10kappa_cloud", "log10X_mie", "lnM"]; SH = [x for x in SH if x in names]; I = [names.index(x) for x in SH]; un = lambda C: (np.sqrt(np.diag(C)), C / np.sqrt(np.outer(np.diag(C), np.diag(C))))
args = sys.argv; out = args[2] if len(args) > 2 else None; nmax = int(args[3]) if len(args) > 3 else 0
post = np.load(run / "nautilus_posterior.npz"); uu = post["u"]; Lall, lw = post["log_l"], post["log_w"]; TH = post["theta"]; lo, hi = post["prior_lo"], post["prior_hi"]
row = r["row"][k]; X = (TH - TH[row].mean(0)) / TH[row].std(0); S = dict(a=un(C0 + np.outer(s, s) + np.outer(rr, rr)), h=un(C0 + .25 * (np.outer(s, s) + np.outer(rr, rr))))
Ln = like(d0, *S["a"]); m0_ = mu.mean(0); y = (mu - m0_) / s0; rng = np.random.default_rng(2); te = rng.permutation(len(y))[:len(y) // 6]; tr = np.setdiff1d(np.arange(len(y)), te)
# length scale of each parameter from its linear effect on the spectrum
A = np.c_[np.ones(len(tr)), X[row][tr]]; q, *_ = np.linalg.lstsq(A, y[tr], rcond=None); imp = np.sqrt((q[1:]**2).mean(1)); imp = np.maximum(imp / imp.max(), .15)**.5
def kern(a, b, ell): d = ((a[:, None] - b[None])**2 * imp**2).sum(-1) if len(a) * len(b) < 3e7 else None; return (1 + np.sqrt(5 * d) / ell + 5 * d / 3 / ell**2) * np.exp(-np.sqrt(5 * d) / ell)
def design(a): i, j = np.triu_indices(a.shape[1]); return np.c_[np.ones(len(a)), a, a[:, i] * a[:, j]]
def train(ix, ell, lam): B = design(X[row][ix]); K = kern(X[row][ix], X[row][ix], ell) + lam * np.eye(len(ix)); Ki = np.linalg.inv(K); be = np.linalg.solve(B.T @ Ki @ B + 1e-6 * np.eye(B.shape[1]), B.T @ Ki @ y[ix]); al = Ki @ (y[ix] - B @ be); return lambda a: design(a) @ be + np.concatenate([kern(a[i:i + 2000], X[row][ix], ell) for i in range(0, len(a), 2000)]) @ al
def lk(ys, S_): N = make_nuisance_marginal(cfg, gs, g, S_[1]); f = jax.jit(jax.vmap(lambda q: N.log_marginal(N.stats(q, jnp.asarray(d0), jnp.asarray(S_[0])), jnp.asarray(S_[0])))); return np.asarray(f(jnp.asarray(ys * s0 + m0_)))
best = None
for ell in (2, 4, 8):
    for lam in (1e-4, 1e-2): f = train(tr, ell, lam); p = f(X[row][te]); e = (lk(p, S["a"]) - lk(p, (s0, R0))) - (Ln - L)[te]; v = e.std(); print("scale", ell, "nugget", lam, "error of the log-likelihood ratio", round(v, 2), "spectrum rms / error bar", round(np.sqrt(((p - y[te])**2).mean()), 3)); best = min(best, (v, ell, lam)) if best else (v, ell, lam)
f = train(np.arange(len(y)), *best[1:]); c_ = np.flatnonzero(Lall > Lall.max() - 25); 
pr = f(X[c_]); old = lk(pr, (s0, R0)); D_ = lk(pr, S["a"]) - old; D_ = np.minimum(D_, np.percentile(Ln - L, 100) + 2)
pos = {a: i for i, a in enumerate(c_)}; ex = np.array([pos.get(a, -1) for a in row]); D_[ex[ex >= 0]] = (Ln - L)[ex >= 0]
w0 = np.exp(lw[c_] - lw.max()); w0 /= w0.sum(); w = lw[c_] + D_; w = np.exp(w - w.max()); w /= w.sum(); names = [str(x) for x in r["names"]]
SH = [x for x in ["lnZ", "c_o", "s_o", "lnKzz", "Tirr", "log10kappa_cloud", "log10X_mie", "lnM"] if x in names]; T_ = TH[c_][:, [names.index(x) for x in SH]]; m0 = w0 @ T_; sd = np.sqrt(w0 @ (T_ - m0)**2)
o_ = np.sort(w)[::-1]; print("effective rows: finished fit %.0f, both shared errors %.0f, largest weight %.3f; share of the weight from exact spectra %.2f" % (1 / (w0**2).sum(), 1 / (w**2).sum(), o_[0], w[ex[ex >= 0]].sum()))
rng = np.random.default_rng(0); B = []
for _ in range(200): j = rng.integers(0, len(w), len(w)); B.append(w[j] @ T_[j] / w[j].sum())
print(SH); print("shift in old widths", (w @ T_ - m0) / sd, "+-", np.std(B, 0) / sd); print("width", np.sqrt(w @ (T_ - w @ T_)**2) / sd)
from scipy.stats import genpareto
lr = D_ + np.log(np.maximum(w0, 1e-300)) * 0; M = int(3 * np.sqrt(1 / (w0**2).sum())); print("Pareto k of the ratios (old posterior rows, tail %d): %.2f" % (M, (lambda q: genpareto.fit(np.exp(np.sort(q)[::-1][:M] - q.max()) - np.exp(np.sort(q)[::-1][M] - q.max()), floc=0)[0])(rng.choice(D_, 3000, p=w0))))
if len(args) > 3:
    t_ = w**.5; t_[ex[ex >= 0]] = 0; t_ /= t_.sum(); new = np.sort(rng.choice(c_, min(nmax, (t_ > 0).sum()), replace=False, p=t_)); print("picked", len(new), "new rows holding", w[np.isin(c_, new)].sum().round(3)); np.save(out, new)
