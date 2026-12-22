"""Model spectra (pre-offset, binned) of every finite-log L posterior row of the WASP-15b run, from its own anchors.

    python scratch/ld_composition/compute_mu.py RUN_DIR [N_MAX]   (repo root; GPU for the RT)

Rows are matched exactly to the run's certified columns (anchor key z = sigmoid(u[:, :n_chem_tp])), processed in
descending posterior weight, and saved to mu_cache.npz here (resumable). Each row's log L is recomputed with the
pipeline's own integrated-nuisance marginal (nuisance.stats + nuisance.log_marginal, as Pipeline._rt_val) and stored
beside the run's log L.
"""

import sys
import time
from pathlib import Path

import numpy as np

from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json

out = Path(sys.argv[1]).resolve()
n_max = int(sys.argv[2]) if len(sys.argv) > 2 else None
here = Path(__file__).resolve().parent
cfg = config_from_json(out / "config.json")
C.export_network(cfg)
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

from retrieval_framework import pipeline as P  # noqa: E402

post = np.load(out / "nautilus_posterior.npz")
TH = np.asarray(post["theta"], np.float64)
LL = np.asarray(post["log_l"], np.float64)
lw = np.asarray(post["log_w"], np.float64)
pipe = P.build_pipeline(cfg)
obs = np.load(out / "observations.npz")
pipe.set_observations(np.asarray(obs["depth"], np.float64), np.asarray(obs["sigma"], np.float64))
if not np.array_equal(np.asarray(pipe.obs["group"]).astype(str), np.asarray(obs["group"]).astype(str)):
    raise RuntimeError("pipeline groups differ from the run's observations")

k = pipe.n_chem_tp
parts = sorted((out / "anchors").glob("anchors_*.npz"))
zs = [np.load(f)["z"] for f in parts]
offs = np.cumsum([0] + [len(z) for z in zs])
rows = np.flatnonzero(np.isfinite(LL))
rows = rows[np.argsort(-lw[rows])]
if n_max:
    rows = rows[:n_max]
d, j = cKDTree(np.concatenate(zs)).query(1.0 / (1.0 + np.exp(-post["u"][rows, :k])))
if d.max() > 1e-9:
    raise RuntimeError(f"a posterior row has no anchor of its own (distance {d.max():.2e})")
part = np.searchsorted(offs, j, "right") - 1

cache = here / ("mu_cache.npz" if n_max is None else f"mu_cache_{n_max}.npz")
done_rows = np.zeros(0, int)
MU = np.zeros((0, len(obs["depth"])))
LLr = np.zeros(0)
if cache.exists():
    c = np.load(cache)
    done_rows, MU, LLr = c["rows"], c["mu"], c["log_l_re"]
todo = np.setdiff1d(np.arange(len(rows)), np.flatnonzero(np.isin(rows, done_rows)))
print(f"{len(rows)} rows, {len(todo)} to do", flush=True)

sig = pipe.obs_sigma_jax


@jax.jit
def loglike(mu):
    """The run's likelihood: Pipeline._rt_val's integrated-nuisance branch, row by row."""
    def one(m):
        st = pipe.nuisance.stats(m, pipe.obs_depth_jax, sig)
        return pipe.nuisance.log_marginal(st, sig)
    return jax.vmap(one)(mu)


B = 256
anchor_cache: dict[int, np.ndarray] = {}
t0 = time.time()
for s in range(0, len(todo), B):
    ii = todo[s : s + B]
    Y = []
    for q in ii:
        p = int(part[q])
        if p not in anchor_cache:
            if len(anchor_cache) > 12:
                anchor_cache.clear()
            anchor_cache[p] = np.load(parts[p])["Y"]
        Y.append(anchor_cache[p][j[q] - offs[p]])
    Y = np.stack(Y)
    th = TH[rows[ii]]
    mu = np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(Y), jnp.asarray(th)), np.float64)
    llr = np.asarray(loglike(jnp.asarray(mu)), np.float64)
    done_rows = np.concatenate([done_rows, rows[ii]])
    MU = np.concatenate([MU, mu])
    LLr = np.concatenate([LLr, llr])
    dl = llr - LL[rows[ii]]
    print(f"{len(done_rows)}/{len(rows)}  {time.time() - t0:.0f}s  max|dlogL| this batch {np.abs(dl).max():.2e}", flush=True)
    if (s // B) % 10 == 0 or s + B >= len(todo):
        tmp = cache.with_suffix(".tmp")
        with open(tmp, "wb") as fh:  # atomic: a failed write leaves the last good cache
            np.savez(fh, rows=done_rows, mu=MU, log_l_re=LLr, log_l_run=LL[done_rows])
        tmp.replace(cache)
print("done", flush=True)
