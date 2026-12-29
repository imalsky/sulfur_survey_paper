"""Leave-one-out tests of ways to emulate ln L of the changed networks, on the solved draws."""
import sys, os
from pathlib import Path
import numpy as np
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from retrieval_framework.nautilus_report import config_from_json
from retrieval_framework.nuisance import make_nuisance_marginal
O = Path("scratch/rate_errors/out/rate_errors/w39b3"); run = Path("output/survey/wasp39b_all_nautilus")
post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
cfg = config_from_json(run / "config.json"); names = [str(n) for n in post["param_names"]]
grp = [str(g) for g in obs["group"]]; groups = list(dict.fromkeys(grp))
dep, sig = jnp.asarray(obs["depth"]), jnp.asarray(obs["sigma"])
nui = make_nuisance_marginal(cfg, groups, grp, obs["correlation"])
LL = jax.jit(jax.vmap(lambda m: nui.log_marginal(nui.stats(m, dep, sig), sig)))
j0, g0 = np.load(O / "jobs_network.npz"), np.load(O / "changed_network.npz")
print("groups", groups, "check", np.abs(np.asarray(LL(jnp.asarray(g0["mu"][:20]))) - g0["ln_l"][:20]).max())
base = np.load(O / "base_mu.npz"); at = {int(i): k for k, i in enumerate(base["draw"])}
w0 = np.exp(post["log_w"] - np.nanmax(post["log_w"])); w0 /= w0.sum()
mean, sd = w0 @ post["theta"], np.sqrt(w0 @ (post["theta"] - w0 @ post["theta"]) ** 2)
W = lambda t: (t - mean) / sd
s = np.asarray(sig); X0, Z0 = W(base["theta"]), base["mu"] / s; L0 = np.asarray(LL(jnp.asarray(base["mu"])))
sets = [(j0, g0)] + [(np.load(O / f"jobs_round{r}.npz"), np.load(O / f"changed_round{r}.npz")) for r in range(1, 9) if (O / f"changed_round{r}.npz").exists()]
D = {}
for m in range(12):
    X, Z, L = [], [], []
    for j, g in sets:
        h = np.flatnonzero((j["kind"][:, 1] == m) & g["ok"] & np.isfinite(g["ln_l"]))
        X.append(W(j["theta"][h] if "theta" in j else np.array([base["theta"][at[int(i)]] for i in j["draw"][h]]))); Z.append(g["mu"][h] / s); L.append(g["ln_l"][h])
    D[m] = tuple(map(np.concatenate, (X, Z, L)))
def coords(X, Z, ridge=1.0):  # directions of theta by how many sigma they move the spectrum
    A = np.column_stack([np.ones(len(X)), X]); B = np.linalg.solve(A.T @ A + ridge * np.diag([0] + [1] * X.shape[1]), A.T @ Z)[1:]
    u, d, _ = np.linalg.svd(B, full_matrices=False); return u * d
def kern(a, b, l, c, lin):
    d2 = ((a[:, None] - b[None]) ** 2).sum(2); return 1e4 + lin * a @ b.T + c * l**2 * np.exp(-0.5 * d2 / l**2)
def loo(K, Z, noise):
    inv = np.linalg.inv(K + noise * np.eye(len(K))); return Z - (inv @ Z) / np.diag(inv)[:, None]
if __name__ == "__main__":
    def score(L, P, top): k = L > L.max() - top; e = (P - L)[k]; return np.sqrt(np.mean(e**2)), np.median(np.abs(e))
    for tag, sels in (("base", [(X0, Z0, L0)]), ("nets", [D[m] for m in range(12)])):
        for l in (3.0, 6.0, 12.0, 25.0):
            for c in (0.1, 0.3, 1.0):
                for noise in (0.01, 0.1, 0.5):
                    r = []
                    for X, Z, L in sels:
                        T = X @ coords(X, Z); P = np.asarray(LL(jnp.asarray(loo(kern(T, T, l, c, 1.0), Z, noise) * s))); r.append(score(L, P, 15.0))
                    r = np.array(r); print(tag, "l", l, "c", c, "noise", noise, "rms %.2f median|err| %.2f" % (np.sqrt((r[:, 0] ** 2).mean()), r[:, 1].mean()))
