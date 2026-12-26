"""Reweight a finished fit to the MIRI shared errors (a) or to corrected depths (b), from the spectra of its picked rows: rew.py CASE. Run from vulcan-retrieval."""
import glob, sys
import numpy as np, jax
jax.config.update("jax_enable_x64", True)
from pathlib import Path
from retrieval_framework.nautilus_report import config_from_json
from retrieval_framework.nuisance import make_nuisance_marginal
import jax.numpy as jnp
c = sys.argv[1]; V = dict(hd209458b="HD209458b", wasp80b="WASP-80b", wasp107b="WASP-107b", wasp39b="WASP-39b", hatp12b="HAT-P-12b")[c]; run = Path(f"output/survey/{c}_all_nautilus"); cfg = config_from_json(run / "config.json"); np.set_printoptions(precision=2, suppress=True, linewidth=200)
o = np.load(run / "observations.npz"); g = o["group"].astype(str); gs = [cfg.offset_reference] + [k for k in dict.fromkeys(g) if k != cfg.offset_reference]; m = g == "MIRI"
r = np.load(f"/scratch/imalsky/unknowns/rew/{c}_final.npz"); mu = np.full((len(r["iw"]), len(g)), np.nan)
for f in glob.glob(f"/scratch/imalsky/unknowns/rew/{c}_mu_*of5.npz"): z = np.load(f); mu[z["k"]] = z["mu"]
k = np.isfinite(mu).all(1); mu, th, iw, L = mu[k], r["theta"][k], r["iw"][k], r["log_l"][k]; iw = iw / iw.sum(); names = [str(x) for x in r["names"]]
def like(depth, sigma, corr): N = make_nuisance_marginal(cfg, gs, g, corr); f = jax.jit(jax.vmap(lambda q: N.log_marginal(N.stats(q, jnp.asarray(depth), jnp.asarray(sigma)), jnp.asarray(sigma)))); return np.asarray(f(jnp.asarray(mu)))
d0, s0, R0 = o["depth"], o["sigma"], o["correlation"]; L0 = like(d0, s0, R0); print(c, "rows", k.sum(), "effective", round(1 / (iw**2).sum()), "| recomputed minus saved log-likelihood: mean", (L0 - L).mean(), "sd", (L0 - L).std(), "largest", np.abs(L0 - L).max())
Q = np.load("/scratch/imalsky/unknowns/rew/shared.npy", allow_pickle=True).item()[V]; ix = [int(np.argmin(np.abs(Q["lo"] - a))) for a in o["wl_lo"][m]]; assert np.allclose(Q["lo"][ix], o["wl_lo"][m], atol=1e-6); s, rr = np.zeros(len(g)), np.zeros(len(g)); s[m], rr[m] = Q["s"][ix], Q["r"][ix]
C0 = np.outer(s0, s0) * R0; SH = ["lnZ", "c_o", "s_o", "lnKzz", "Tirr", "log10kappa_cloud", "log10X_mie", "lnM"]; SH = [x for x in SH if x in names]; I = [names.index(x) for x in SH]; un = lambda C: (np.sqrt(np.diag(C)), C / np.sqrt(np.outer(np.diag(C), np.diag(C))))
m0 = iw @ th[:, I]; sd = np.sqrt(iw @ (th[:, I] - m0)**2); print("shifts and widths in units of the fit's posterior widths:", SH)
def show(tag, L1):
    lw = L1 - L0; w = iw * np.exp(lw - lw.max()); w /= w.sum(); mm = w @ th[:, I]; ws = np.sort(w)[::-1]
    rng = np.random.default_rng(0); B = [];
    for _ in range(200): j = rng.integers(0, len(w), len(w)); ww = w[j] / w[j].sum(); B.append(ww @ th[j][:, I])
    print(f"{tag:46s} shift {(mm - m0) / sd} +- {np.std(B, 0) / sd}\n{'':46s} width {np.sqrt(w @ (th[:, I] - mm)**2) / sd}  effective {1 / (w**2).sum():.0f} of {1 / (iw**2).sum():.0f}, largest weight {ws[0]:.3f}")
for f, tag in ((1, "(a) both shared errors"), (.5, "(a) half size"), (2, "(a) twice the size")): show(tag, like(d0, *un(C0 + f**2 * (np.outer(s, s) + np.outer(rr, rr)))))
show("(a) after-reset only", like(d0, *un(C0 + np.outer(s, s)))); show("(a) count rate only", like(d0, *un(C0 + np.outer(rr, rr))))
show("(b) depths corrected, 0.7 reset + rate", like(d0 + .7 * s + rr, s0, R0)); show("(b) depths corrected and errors at 40 %", like(d0 + .7 * s + rr, *un(C0 + .16 * (np.outer(s, s) + np.outer(rr, rr)))))
