"""Binned depths of a run's picked rows over (cloud slope, cloud opacity), chemistry and T-P fixed; RT only.

    python cloud_grid.py NAME N_ROWS [nomie | I/K]      from the vulcan-retrieval root; nomie: the Mie cloud switched off

I/K takes every K-th of all rows from I, each with its own weight, and slopes up to 6 only (grid/<NAME>_all_c<I>.npz).
Writes grid/<NAME>[_nomie].npz: ``row`` (indices into rows/<NAME>.npz, drawn in proportion to iw, ``count`` times each), ``al``
(slopes), ``kb`` (log10 opacity at PIVOT um) and ``mu`` [row, slope, opacity, bin], before offsets.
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
AL = np.array([0.0, 1.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0])
name, n, last = sys.argv[1], int(sys.argv[2]), sys.argv[3] if sys.argv[3:] else ""
nomie, chunk = last == "nomie", tuple(map(int, last.split("/"))) if "/" in last else None
tag = name + ("_nomie" if nomie else f"_all_c{chunk[0]}" if chunk else "")
AL = AL[AL <= 6.0] if chunk else AL
if (HERE / "grid" / f"{tag}.npz").exists():
    sys.exit(print("have", name))
r = np.load(HERE / "rows" / f"{name}.npz")
obs = np.load(HERE / "rows" / f"{name}.obs.npz")
pivot = 1.1 if obs["wl"].min() < 2.0 else 3.5  # um: where the data pin the slope's cloud
kb = np.array([-4.5, -3.7, -3.1, -2.6, -2.1, -1.6, -1.1, -0.5, 0.3])
p = np.cumsum(r["iw"]) / r["iw"].sum()
rows, count = np.unique(np.searchsorted(p, (np.arange(n) + 0.5) / n), return_counts=True)  # systematic resampling
if chunk:
    rows = np.arange(len(r["iw"]))[chunk[0] :: chunk[1]]
    count = r["iw"][rows]

d = json.loads((HERE / "rows" / f"{name}.config.json").read_text())
names = {f.name for f in fields(C.Config)}
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in {**OLD, **d}.items() if k in names}
kw.update(out_dir=HERE / "grid", obs_dir=Path(d["obs_dir"]))
cfg = C.Config(**kw)
C.export_network(cfg)
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

pipe = P.build_pipeline(cfg)
if not np.allclose(np.asarray(pipe.obs["wl"]), obs["wl"], rtol=0, atol=1e-9):
    raise RuntimeError("bins are not the run's")
th = np.array(jax.vmap(pipe.theta_from_u)(jnp.asarray(r["u"][rows])))
if nomie:
    th[:, pipe.names.index("log10X_mie")] = cfg.prior_log10X_mie[0]
ia, ik = pipe.names.index("cloud_alpha"), pipe.names.index("log10kappa_cloud")
A, K = (g.ravel() for g in np.meshgrid(AL, kb, indexing="ij"))
batch, out, t = (24 if "MIRI" in cfg.combo else 64), [], time.time()
at = np.stack(np.meshgrid(np.arange(len(rows)), np.arange(len(A)), indexing="ij"), -1).reshape(-1, 2)
for s in range(0, len(at), batch):
    q = at[np.minimum(np.arange(s, s + batch), len(at) - 1)]
    T = th[q[:, 0]].copy()
    T[:, ia] = A[q[:, 1]]
    T[:, ik] = K[q[:, 1]] - A[q[:, 1]] * np.log10(3.5 / pivot)  # the run's opacity is at 3.5 um, falling as wl^-slope
    out.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(r["Y"][rows[q[:, 0]]]), jnp.asarray(T))))
    if s % (100 * batch) == 0:
        print(name, s, len(at), round(time.time() - t), flush=True)
mu = np.concatenate(out)[: len(at)].reshape(len(rows), len(AL), len(kb), -1)
np.savez(HERE / "grid" / f"{tag}.npz", row=rows, count=count, al=AL, kb=kb, pivot=pivot, mu=mu, theta=th, names=np.array(pipe.names))
print("saved grid", tag, mu.shape, np.isfinite(mu).all(), round(time.time() - t), flush=True)
