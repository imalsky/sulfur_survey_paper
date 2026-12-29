"""The fit's posterior under each random network, by reweighting the fit's own points.

ln L under network m = the fit's ln L + (ln L of an emulated spectrum under m) - (ln L of the emulated spectrum of the
fit's network). The emulators are kernel regressions on the solved draws. ROUND 0 uses the solves of changed_network.npz;
each round adds draws from the last round's posteriors (jobs_round{R}.npz, solved by perturb.py) and prints both the
emulated posterior and, for the round's own draws, the importance-weighted one from their exact ln L.

    python scratch/rate_errors/refit.py CASE COLUMNS ROUND     from the vulcan-retrieval checkout, on CPU
"""

import dataclasses
import os
import sys
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json

N_NEXT = 40  # draws per network and round
MIN_POINTS = 100  # effective points kept at each round: the change of ln L is scaled down (beta) until they are
CHEM = 9  # the parameters that enter the chemistry: a change of rates changes the spectrum through these

case, columns, rnd = sys.argv[1], Path(sys.argv[2]).resolve(), int(sys.argv[3])
run = Path("output/survey", f"{case}_all_nautilus").resolve()
cfg = config_from_json(run / "config.json")
cfg = dataclasses.replace(cfg, out_dir=columns / "refit_cfg", obs_dir=Path("data/survey", Path(cfg.obs_dir).name).resolve(), cold_lanes=1)
C.export_network(cfg)
os.environ["VULCAN3_SOLVER"] = "fast"
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
names = [str(n) for n in post["param_names"]]
cache = columns / "base_mu.npz"
pipe = P.build_pipeline(cfg)
pipe.set_observations(obs["depth"], obs["sigma"])
nui = P.make_nuisance_marginal(cfg, pipe.groups, pipe.obs["group"], obs["correlation"])
if not cache.exists():
    files = [(int(p.stem[-3:]), np.load(p)) for p in sorted(columns.glob(f"{case}_???.npz"))]
    files = [(i, f) for i, f in files if f["ok"]]
    mu = [np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(f["y"])[None], jnp.asarray(f["theta"])[None]))[0] for _, f in files]
    np.savez(cache, draw=np.array([i for i, _ in files]), theta=np.array([f["theta"] for _, f in files]), mu=np.array(mu))
base = np.load(cache)
sigma = np.asarray(pipe.obs_sigma_jax)


@jax.jit
def log_l(mu):
    return jax.lax.map(lambda m: nui.log_marginal(nui.stats(m, pipe.obs_depth_jax, pipe.obs_sigma_jax), pipe.obs_sigma_jax), mu, batch_size=2000)


w0 = np.exp(post["log_w"] - np.nanmax(post["log_w"]))
w0 /= w0.sum()
mean, sd = w0 @ post["theta"], np.sqrt(w0 @ (post["theta"] - w0 @ post["theta"]) ** 2)


def white(t):
    return (np.asarray(t) - mean) / sd


class Emulator:
    """Kernel regression with a quadratic kernel, its noise and curvature picked by leave-one-out error in sigma."""

    def __init__(self, x, z):
        best = np.inf
        for curve in (0.0, 0.05, 0.1, 0.2, 0.4):
            for noise in (1e-3, 1e-2, 1e-1, 1.0):
                k = self.kernel(x, x, curve)
                inv = np.linalg.inv(k + noise * np.eye(len(x)))
                alpha = inv @ z
                loo = alpha / np.diag(inv)[:, None]
                err = np.sqrt((loo**2).sum(1).mean())  # rms over draws of the error's length in sigma
                if err < best:
                    best, self.curve, self.noise, self.alpha, self.x, self.loo = err, curve, noise, alpha, x, loo
        self.err = best

    @staticmethod
    def kernel(a, b, curve):
        dot = a @ b.T
        return 100.0 + dot + curve * dot**2

    def __call__(self, x):
        return self.kernel(x, self.x, self.curve) @ self.alpha


mu0 = Emulator(white(base["theta"]), base["mu"] / sigma)
print(f"base spectrum: {len(base['mu'])} draws, leave-one-out error {mu0.err:.2f} sigma in all bins together, curve {mu0.curve}, noise {mu0.noise}")
at = {int(i): k for k, i in enumerate(base["draw"])}
keep = np.isfinite(post["log_l"]) & (post["log_l"] > post["log_l"][np.isfinite(post["log_l"])].max() - 150.0)
pts, lw, ll0 = post["theta"][keep], post["log_w"][keep], post["log_l"][keep]
z0 = mu0(white(pts))
l0 = np.asarray(log_l(jnp.asarray(z0 * sigma)))
q = np.exp(lw - lw.max())
print(f"{keep.sum()} points; emulated minus exact ln L at the posterior: {np.average(l0 - ll0, weights=q):+.2f}, sd {np.sqrt(np.cov(l0 - ll0, aweights=q)):.2f}")
sets = [(np.load(columns / "jobs_network.npz"), np.load(columns / "changed_network.npz"))]
sets += [(np.load(columns / f"jobs_round{r}.npz"), np.load(columns / f"changed_round{r}.npz")) for r in range(1, rnd + 1)]
eps = sets[0][0]["eps"]
sc = (pts[:, names.index("s_o")] - pts[:, names.index("c_o")]) / np.log(10)
shift0, sd0 = np.average(sc, weights=q), np.sqrt(np.cov(sc, aweights=q))
print(f"log10 S/C of the fit {shift0:+.3f} +- {sd0:.3f}")
rng = np.random.default_rng(10 + rnd)
dens = []
nxt, table = {"draw": [], "theta": [], "ln_f": [], "kind": [], "row": []}, []
for m in range(len(eps)):
    x, d, tail = [], [], ""
    for r, (job, got) in enumerate(sets):
        h = np.flatnonzero((job["kind"][:, 1] == m) & got["ok"] & np.isfinite(got["ln_l"]))
        if not h.size:
            continue
        th = job["theta"][h] if "theta" in job else np.array([base["theta"][at[int(i)]] for i in job["draw"][h]])
        b = mu0(white(th)) if "theta" in job else np.array([base["mu"][at[int(i)]] / sigma for i in job["draw"][h]])
        x.append(white(th)[:, :CHEM]), d.append(got["mu"][h] / sigma - b)
        if r and r == rnd:  # exact ln L of this round's draws against the density they were drawn from
            logq = got["ln_l"][h] - post["log_l"][job["row"][h]] - job["delta"][h]
            v = np.exp(logq - logq.max())
            s = (th[:, names.index("s_o")] - th[:, names.index("c_o")]) / np.log(10)
            mm = np.average(s, weights=v)
            tail = f"; exact on {h.size} draws {mm - shift0:+.3f}, effective {v.sum() ** 2 / (v**2).sum():.0f}, ln weight sd {logq.std():.1f}, best ln L {got['ln_l'][h].max():.1f}"
    em = Emulator(np.concatenate(x), np.concatenate(d))
    delta = np.asarray(log_l(jnp.asarray((z0 + em(white(pts)[:, :CHEM])) * sigma))) - l0
    for beta in np.append(np.arange(1.0, 0.05, -0.05), 0.02):
        lp = lw + beta * delta
        v = np.exp(lp - lp.max())
        v /= v.sum()
        if 1 / (v**2).sum() >= MIN_POINTS:
            break
    s = np.array([v @ sc, np.sqrt(v @ (sc - v @ sc) ** 2)])
    table.append(s[0] - shift0)
    print(f"  network {m:2d}: beta {beta:.2f}, S/C shift {s[0] - shift0:+.3f}, sd {s[1]:.3f}, effective points {1 / (v**2).sum():6.0f}, "
          f"best ln L {(ll0 + delta)[v > v.max() * 1e-3].max():.1f}, emulator error {em.err:.2f} (curve {em.curve}, noise {em.noise}){tail}", flush=True)  # fmt: skip
    pick = rng.choice(v.size, N_NEXT, p=v)
    dens.append(v)
    nxt["row"] += list(np.flatnonzero(keep)[pick])
    nxt["theta"] += list(pts[pick])
    nxt.setdefault("delta", []).extend(beta * delta[pick])
    nxt.setdefault("beta", []).extend([beta] * N_NEXT)
    near = ((white(pts[pick])[:, None, :CHEM] - white(base["theta"])[None, :, :CHEM]) ** 2).sum(2).argmin(1)
    nxt["draw"] += [int(base["draw"][k]) for k in near]
    f0 = sets[0][0]["ln_f"][np.flatnonzero(sets[0][0]["kind"][:, 1] == m)[0]]
    nxt["ln_f"] += [f0] * N_NEXT
    nxt["kind"] += [(0, m)] * N_NEXT
table = np.array(table)
print(f"S/C shift over the networks: mean {table.mean():+.3f}, rms {np.sqrt((table**2).mean()):.3f}, sd {table.std(ddof=1):.3f}; the fit's sd {sd0:.3f}")
full = np.zeros((len(eps), keep.size))
full[:, keep] = dens
np.save(columns / f"density_round{rnd + 1}.npy", full)
if not (columns / f"jobs_round{rnd + 1}.npz").exists():
    np.savez(columns / f"jobs_round{rnd + 1}.npz", **{k: np.array(v) for k, v in nxt.items()})
