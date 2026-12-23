"""Depths of every saved point of a run with some gases' opacity left out; the chemistry columns are the run's own.

    python nogas.py CASE GASES|none [STRIDE]      writes CASE_no_GASES.npz (mu); GASES is a comma list
"""
import json
import sys
import time
from dataclasses import fields
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
case, gases = sys.argv[1:3]
stride = int(sys.argv[3]) if len(sys.argv) > 3 else 1
out_name = [] if gases == "none" else gases.split(",")

from retrieval_framework import config_schema as C  # noqa: E402

d = json.loads((HERE / f"{case}_config.json").read_text())
d = d.get("config", d)
o = np.load(HERE / f"{case}_observations.npz")
folder = HERE / "obs" / case
folder.mkdir(parents=True, exist_ok=True)
for g, files in d["obs_products"].items():
    q = o["group"].astype(str) == g
    rp = np.sqrt(o["depth"][q])
    e = o["sigma"][q] / (2 * rp)
    rows = zip(o["wl"][q], o["wl_lo"][q], o["wl_hi"][q], rp, e, e)
    (folder / files[0]).write_text(",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih\n" + "".join(f"{i}," + ",".join(repr(float(v)) for v in r) + "\n" for i, r in enumerate(rows)))
names = {f.name for f in fields(C.Config)}
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items() if k in names}
missing = [g for g in out_name if g not in d["molecules"]]
if missing:
    raise ValueError(f"{missing} are not among the run's gases {d['molecules']}")
kw["molecules"] = tuple(m for m in d["molecules"] if m not in out_name)
kw.update(obs_dir=folder, out_dir=HERE / "out")
cfg = C.Config(**kw)
C.export_network(cfg)
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

p = P.build_pipeline(cfg)
if list(p.names) != list(np.load(HERE / f"{case}_points.npz")["names"]):
    raise ValueError("the pipeline's parameters are not the run's")
z = np.load(HERE / f"{case}_points.npz")
Y, th = z["Y"][::stride], z["theta"][::stride]
b, t0, mu = 64 if "MIRI" not in d["obs_products"] else 10, time.time(), []
for i in range(0, len(th), b):
    q = np.minimum(np.arange(i, i + b), len(th) - 1)
    mu.append(np.asarray(p.observed_depth_from_y_jit(jnp.asarray(Y[q], jnp.float64), jnp.asarray(th[q])), float))
    if i // b % 100 == 1:
        print(case, gases, i, f"{time.time() - t0:.0f} s", flush=True)
mu = np.concatenate(mu)[: len(th)]
np.savez(HERE / f"{case}_no_{gases.replace(',', '_')}.npz", mu=mu, wl=np.asarray(p.obs["wl"]), stride=stride)
print(case, gases, "done", len(mu), f"{time.time() - t0:.0f} s", flush=True)
