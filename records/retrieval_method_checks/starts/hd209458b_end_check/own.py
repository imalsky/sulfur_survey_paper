"""Integrate the fresh-start columns on under changed solver settings: march.py TAG STAGES CAP SETTINGS_JSON

TAG.npz holds each stage's columns, spectra and model time, starting from cold.npz's second stage.
"""
import json
import os
import sys
import time
from dataclasses import fields, replace
from pathlib import Path

import numpy as np

W = Path(__file__).resolve().parent
REPO, S = W.parents[2], W.parent
sys.path.insert(0, str(S / "exact"))
import exact_spectra as X
from retrieval_framework import config_schema as C, provenance

tag, stages, cap, settings = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), json.loads(sys.argv[4])
STRICT = {"yconv_cri": 1e-3, "yconv_min": 1e-3, "count_max": cap} | settings
name = "hd209458b_all_nautilus_partial2"
run = S / "runs" / name
d = json.loads((run / "config.nas.json").read_text())
os.chdir(REPO)
X.HERE = W
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items() if k in {f.name for f in fields(C.Config)}}
kw.update(vulcan_cfg_name=str(run / "vulcan_cfg.yaml"), out_dir=W, obs_dir=X.write_bins(name, d), cold_lanes=12)
base = C.Config(**kw)
C.export_network(base)
import jax.numpy as jnp
from retrieval_framework import pipeline as P

case = provenance.write_case_variant(base.vulcan_cfg_name, W / f"{tag}.yaml", **STRICT)
p = P.build_pipeline(replace(base, vulcan_cfg_name=str(case)))
o = np.load(run / "observations.npz")
p.set_observations(o["depth"], o["sigma"])
rows, cols = np.load(W / "picked.npz"), np.load(W / "picked_cols.npz")
th = np.asarray(p.theta_batch(jnp.asarray(rows["u"])), float)
ct, refs = jnp.asarray(th[:, : p.n_chem_tp]), [jnp.asarray(r) for r in cols["refs"].T]
print("refs", cols["refs"][:2], "theta", np.round(th[:2, :4], 3), flush=True)
mu = np.asarray(p.observed_depth_from_y_jit(jnp.asarray(cols["Y"], float), jnp.asarray(th)), float)
def lnl(M):
    return np.array([float(p.nuisance.log_marginal(p.nuisance.stats(jnp.asarray(m), p.obs_depth_jax, p.obs_sigma_jax), p.obs_sigma_jax)) for m in M])
r2 = lambda a: np.round(a, 2).tolist()
off = [k for k in p.names if "off" in k]; print("offset names", off, "nuisance", type(p.nuisance).__name__)
L = lnl(mu); print("run", r2(rows["run"])); print("own column here less run", r2(L - rows["run"]))
for f, k in (("warm", "warm1"), ("cold", "cold1"), ("atol1e4", "atol1e40")):
    print(k, "less own column", r2(lnl(np.load(W / f"{f}.npz")[k + "_mu"]) - L))
np.savez(W / "own.npz", mu=mu, L=L)
print("done", flush=True)
