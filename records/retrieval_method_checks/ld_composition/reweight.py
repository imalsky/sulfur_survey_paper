"""Importance-reweight the WASP-15b posterior to perturbed data d' = d + delta; shifts of the composition medians.

    JAX_PLATFORMS=cpu python scratch/ld_composition/reweight.py RUN_DIR MU_CACHE   (repo root)

Each row's log L under d' is the run's own likelihood (nuisance.make_nuisance_marginal: NRS2 offset integrated over its
prior, NRS1 the reference), from the row's binned model spectrum in MU_CACHE (compute_mu.py). The unperturbed log L is
checked against the run's stored log L first. Shifts are (median' - median) / sigma, sigma = half the 16-84 % width of
the unperturbed posterior, on lnZ (O/H), c_o (ln C/O), s_o (ln S/O) and lnKzz. Rows not in the cache carry zero weight.
Linear response: d<theta> = Cov_w(theta, dlogL), first order in delta, from the same rows.
"""

import sys
from pathlib import Path

import numpy as np

from retrieval_framework.nautilus_report import config_from_json, weights
from retrieval_framework.nuisance import make_nuisance_marginal

out, cache = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
here = Path(__file__).resolve().parent
SH = here / "shapes"
cfg = config_from_json(out / "config.json")
post = np.load(out / "nautilus_posterior.npz")
obs = np.load(out / "observations.npz")
wl, d0, sig = (np.asarray(obs[k], np.float64) for k in ("wl", "depth", "sigma"))
grp = np.asarray(obs["group"]).astype(str)
nm = make_nuisance_marginal(cfg, ["NRS1", "NRS2"], grp)
import jax  # noqa: E402

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402

c = np.load(cache)
rows, MU = c["rows"], c["mu"]
JR = None
if len(sys.argv) > 3:  # restrict to the rows with d mu / d lnR0 (compute_jr.py) and add radius-transport cases
    jz = np.load(sys.argv[3])
    if not np.array_equal(jz["rows"], rows[: len(jz["rows"])]):
        raise RuntimeError("jr rows differ from the cache's leading rows")
    n = len(jz["rows"])
    rows, MU, JR = rows[:n], MU[:n], np.asarray(jz["jr"], np.float64)
LL_run = np.asarray(post["log_l"], np.float64)[rows]
w_all = weights(post["log_w"])
cover = w_all[rows].sum()
w0 = w_all[rows] / cover
names = [str(s) for s in post["param_names"]]
TH = np.asarray(post["theta"], np.float64)[rows]
PAR = {"O/H (lnZ)": "lnZ", "C/O (ln)": "c_o", "S/O (ln)": "s_o", "Kzz (ln)": "lnKzz"}
X = np.stack([TH[:, names.index(v)] for v in PAR.values()], axis=1)


@jax.jit
def loglike(mu, d):
    s = jnp.asarray(sig)
    return jax.vmap(lambda m: nm.log_marginal(nm.stats(m, d, s), s))(mu)


def ll(delta, mu=None):
    mu = MU if mu is None else mu
    return np.concatenate([np.asarray(loglike(jnp.asarray(mu[i : i + 4096]), jnp.asarray(d0 + delta)))
                           for i in range(0, len(mu), 4096)])


L0 = ll(np.zeros_like(d0))
print(f"rows {len(rows)}, baseline weight covered {cover:.8f}, max |logL - run logL| {np.abs(L0 - LL_run).max():.2e}")
if np.abs(L0 - LL_run).max() > 1e-5:
    raise RuntimeError("likelihood not reproduced")


def wq(x, w, qs=(0.16, 0.5, 0.84)):
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    cw = (cw - 0.5 * w[o]) / cw[-1]
    return np.interp(qs, cw, x[o])


q0 = np.array([wq(X[:, k], w0) for k in range(X.shape[1])])  # (P, 3)
SIG = 0.5 * (q0[:, 2] - q0[:, 0])
ESS0 = 1.0 / np.sum(w0**2)
rng = np.random.default_rng(1)
BOOT = rng.dirichlet(np.ones(len(w0)), size=200) if len(w0) < 60000 else None


IR = names.index("lnR0")
R0 = TH[:, IR]
R0LO, R0HI = (float(v) for v in cfg.prior_lnR0)


def transported(delta):
    """Each row's lnR0 moved by the least-squares absorption of delta on the reference group (NRS1), mu linear in it."""
    J1 = JR[:, n1] / sig[n1] ** 2
    a = (J1 @ delta[n1]) / np.sum(JR[:, n1] * J1, axis=1)
    mu = MU + a[:, None] * JR
    out_prior = (R0 + a < R0LO) | (R0 + a > R0HI)
    return mu, out_prior, a


def evaluate(delta, transport=False):
    if transport:
        mu, bad, a = transported(delta)
        dL = ll(delta, mu) - L0
        dL[bad] = -np.inf
    else:
        dL = ll(delta) - L0
    lr = dL - dL.max()
    r = np.exp(lr)
    w1 = w0 * r
    w1 /= w1.sum()
    ess = 1.0 / np.sum(w1**2)
    ess_ratio = (np.sum(w0 * r)) ** 2 / np.sum(w0 * r**2)  # importance ESS fraction relative to the posterior
    sh = np.array([(wq(X[:, k], w1)[1] - q0[k, 1]) / SIG[k] for k in range(X.shape[1])])
    fin = np.isfinite(dL)
    dLf = np.where(fin, dL, 0.0)
    lin = np.array([np.sum(w0 * (X[:, k] - np.sum(w0 * X[:, k])) * (dLf - np.sum(w0 * dLf))) for k in range(X.shape[1])]) / SIG
    exact_mean = (w1 @ X - w0 @ X) / SIG
    bs = []
    for b in BOOT[:100]:
        wb0 = w0 * b
        wb0 /= wb0.sum()
        wb1 = wb0 * r
        wb1 /= wb1.sum()
        bs.append([(wq(X[:, k], wb1)[1] - wq(X[:, k], wb0)[1]) / SIG[k] for k in range(X.shape[1])])
    err = np.std(bs, axis=0)
    return dict(sh=sh, err=err, lin=lin, mean=exact_mean, ess=ess, essf=ess_ratio, dLrange=(dL.min(), dL.max()), dLsd=np.sqrt(np.sum(w0 * (dLf - w0 @ dLf) ** 2)))


PPM = 1e-6
n1, n2 = grp == "NRS1", grp == "NRS2"
piv = np.sum(wl[n1] / sig[n1] ** 2) / np.sum(1 / sig[n1] ** 2)  # NRS1 inverse-variance mean wavelength
pv2 = np.sum(wl[n2] / sig[n2] ** 2) / np.sum(1 / sig[n2] ** 2)


def demean_nrs1(delta):
    dd = delta.copy()
    dd[n1] -= np.sum(dd[n1] / sig[n1] ** 2) / np.sum(1 / sig[n1] ** 2)
    return dd


def on_bins(wave, dppm, tol=2e-3):
    """Match a per-bin delta (ppm) onto the run's bins by wavelength."""
    j = np.array([int(np.argmin(np.abs(wave - w))) for w in wl])
    if np.abs(wave[j] - wl).max() > tol:
        raise RuntimeError(f"bins do not match: {np.abs(wave[j] - wl).max():.2e} um")
    return dppm[j] * PPM


cases = {}
cases["control: flat +100 ppm, NRS2 only"] = np.where(n2, 100.0, 0.0) * PPM
cases["control: flat +100 ppm, both detectors"] = np.full_like(d0, 100.0) * PPM
for s in (20, 40, 60):
    for sg in (+1, -1):
        cases[f"slope {sg * s:+d} ppm/um, one line (pivot {piv:.2f} um)"] = sg * s * (wl - piv) * PPM
for s in (40,):
    for sg in (+1, -1):
        cases[f"slope {sg * s:+d} ppm/um, per detector (pivots {piv:.2f}/{pv2:.2f})"] = sg * s * np.where(n1, wl - piv, wl - pv2) * PPM

# (a) WASP-15b measured: Kirk et al. LD, and LD+orbit, minus ours (same light curves, our recipe)
W = {det: np.loadtxt(SH / f"w15_{det}.csv", delimiter=",") for det in ("nrs1", "nrs2")}
wv = np.concatenate([W["nrs1"][:, 0], W["nrs2"][:, 0]])
de = np.concatenate([W["nrs1"][:, 1], W["nrs2"][:, 1]])
j = np.array([int(np.argmin(np.abs(wv - w))) for w in wl])
print(f"WASP-15b bins: max |wave - run wl| {np.abs(wv[j] - wl).max():.1e} um; max |d_emcee - run depth| {np.abs(de[j] - d0).max() / PPM:.2f} ppm")
for name, col in (("Kirk LD", 3), ("Kirk LD+orbit", 4)):
    dd = np.concatenate([(W[k][:, col] - W[k][:, 2]) for k in ("nrs1", "nrs2")]) / PPM
    delta = on_bins(wv, dd)
    cases[f"(a) WASP-15b measured, {name}"] = delta
    cases[f"(a) WASP-15b measured, {name}, NRS1 de-meaned"] = demean_nrs1(delta)

# (c) realistic shapes from other planets
h = np.loadtxt(SH / "h30_nrs2.csv", delimiter=",")
hd = (h[:, 2] - h[:, 1]) / PPM
delta = np.zeros_like(d0)
delta[n2] = np.interp(wl[n2], h[:, 0], hd) * PPM
cases["(c) HAT-P-30b NRS2 LD shape (Claringbold LD minus ours), on NRS2"] = delta
w80 = np.loadtxt(SH / "w80_f322w2.csv", delimiter=",")
# F322W2 2.46-3.94 um stretched by fractional band position onto the full G395H range of the run
lo, hi = wl.min(), wl.max()
x = lo + (w80[:, 0] - w80[:, 0].min()) / (w80[:, 0].max() - w80[:, 0].min()) * (hi - lo)
delta = np.interp(wl, x, w80[:, 1]) * PPM
cases["(c) WASP-80b F322W2 LD shape, stretched onto G395H"] = delta
cases["(c) WASP-80b F322W2 LD shape, stretched, NRS1 de-meaned"] = demean_nrs1(delta)

print(f"posterior Kish ESS (covered rows) {ESS0:.0f}; sigma (half 16-84 width): " + ", ".join(f"{k} {s:.3f}" for k, s in zip(PAR, SIG)))
print(f"medians: " + ", ".join(f"{k} {m:.3f}" for k, m in zip(PAR, q0[:, 1])))
hdr = " | ".join(f"{k:>22s}" for k in PAR)
print(f"{'perturbation':72s} | {'ESS':>6s} {'ESSfrac':>7s} {'sd dlogL':>8s} | {hdr}")
print("   each column: median shift +- bootstrap / linear response / exact mean shift, in sigma")
res = {}
if JR is not None:
    rel = JR / (2.0 * MU)  # 1 for a pure radius scaling of the depth
    print(f"d mu/d lnR0 over 2 mu: NRS1 {rel[:, n1].mean():.3f}, NRS2 {rel[:, n2].mean():.3f}, max |within-row spread| {np.ptp(rel, axis=1).max():.3f}")
    for name in [k for k in cases if not k.startswith("slope") or "one line" in k]:
        cases["T " + name] = cases[name]
for name, delta in cases.items():
    r = evaluate(delta, transport=name.startswith("T "))
    res[name] = r
    cols = " | ".join(f"{a:+6.3f}+-{e:.3f}/{b:+6.3f}/{m:+6.3f}" for a, e, b, m in zip(r["sh"], r["err"], r["lin"], r["mean"]))
    print(f"{name:72s} | {r['ess']:6.0f} {r['essf']:7.3f} {r['dLsd']:8.2f} | {cols}", flush=True)
np.savez(here / f"results_{len(rows)}.npz", names=list(cases), sh=[r["sh"] for r in res.values()], err=[r["err"] for r in res.values()],
         lin=[r["lin"] for r in res.values()], ess=[r["ess"] for r in res.values()], essf=[r["essf"] for r in res.values()],
         deltas=np.stack(list(cases.values())), wl=wl, sigma=SIG, params=list(PAR))
