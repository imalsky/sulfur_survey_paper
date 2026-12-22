"""spectra.py on a GH200: binned depths of the picked rows, d mu / d lnR0, and without the Mie cloud (RT only).

    python spectra_nas.py NAME      from the vulcan-retrieval root; writes spectra/<NAME>.npz beside this file
"""
import json
import sys
import time
from dataclasses import fields
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C

HERE = Path(__file__).resolve().parent
OLD = {"infer_lnM": False, "c_o_prior_shape": "linear"}
DR = 0.004
name = sys.argv[1]
if (HERE / "spectra" / f"{name}.npz").exists():
    sys.exit(print("have", name))
r = np.load(HERE / "rows" / f"{name}.npz")
obs = np.load(HERE / "rows" / f"{name}.obs.npz")
d = json.loads((HERE / "rows" / f"{name}.config.json").read_text())
known = {f.name for f in fields(C.Config)}
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in {**OLD, **d}.items() if k in known}
kw.update(out_dir=HERE / "spectra", obs_dir=Path(d["obs_dir"]))
cfg = C.Config(**kw)
C.export_network(cfg)
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

pipe = P.build_pipeline(cfg)
if not np.allclose(np.asarray(pipe.obs["wl"]), obs["wl"], rtol=0, atol=1e-9):
    raise RuntimeError("bins are not the run's")
pipe.set_observations(obs["depth"], obs["sigma"])
th, Y, n = np.asarray(jax.vmap(pipe.theta_from_u)(jnp.asarray(r["u"]))), r["Y"], len(r["u"])
batch, t0 = 24 if "MIRI" in cfg.combo else 64, time.time()


def depths(theta):
    """Binned depths of every row at theta, in padded batches."""
    out = []
    for i in range(0, n, batch):
        q = np.minimum(np.arange(i, i + batch), n - 1)
        out.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(Y[q]), jnp.asarray(theta[q])), np.float64))
    return np.concatenate(out)[:n]


mu = depths(th)
lm = jax.vmap(lambda m: pipe.nuisance.log_marginal(pipe.nuisance.stats(m, pipe.obs_depth_jax, pipe.obs_sigma_jax), pipe.obs_sigma_jax))
dl = np.asarray(lm(jnp.asarray(mu))) - r["log_l"]
up = th.copy()
up[:, pipe.lnR0_idx] += DR
save = {"mu": mu, "dmu": (depths(up) - mu) / DR, "dlogl_check": dl, "theta": th, "names": np.array(pipe.names)}
if "log10X_mie" in pipe.names:
    no = th.copy()
    no[:, pipe.names.index("log10X_mie")] = cfg.prior_log10X_mie[0]
    save["mu_nomie"] = depths(no)
np.savez(HERE / "spectra" / f"{name}.npz", **save)
print("saved spectra", name, n, "log L check: median", np.median(dl), "max", np.abs(dl).max(), round(time.time() - t0), "s", flush=True)
