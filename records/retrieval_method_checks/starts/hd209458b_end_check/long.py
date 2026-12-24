"""Integrate a dozen slow-mixing HD 209458b columns on, from the run's own column and from a cold start: long.py STAGES CAP START...

Every stage takes at most CAP steps under a stricter steady-state test than the survey's and starts from the last stage's column.
<start>.npz holds, per start and stage, the columns, spectra, ln L, model time and the cell that sets the convergence measure.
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

stages, cap = int(sys.argv[1]), int(sys.argv[2])
STRICT = {"yconv_cri": 1e-3, "yconv_min": 1e-3, "count_max": cap}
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

case = provenance.write_case_variant(base.vulcan_cfg_name, W / "strict.yaml", **STRICT)
p = P.build_pipeline(replace(base, vulcan_cfg_name=str(case)))
o = np.load(run / "observations.npz")
p.set_observations(o["depth"], o["sigma"])
rows, cols = np.load(W / "picked.npz"), np.load(W / "picked_cols.npz")
th = np.asarray(p.theta_batch(jnp.asarray(rows["u"])), float)
ct, refs = jnp.asarray(th[:, : p.n_chem_tp]), [jnp.asarray(r) for r in cols["refs"].T]
print("refs", cols["refs"][:2], "theta", np.round(th[:2, :4], 3), flush=True)
warm, cold = (p.fwd.rt.jit(f) for f in (p.fwd.chem_solve_warm_diag_full_batch, p.fwd.chem_solve_cold_diag_batch))
own = [jnp.asarray(th[:, j]) for j in (0, 1, list(p.names).index("s_o"))]
out = {"species": np.array(sorted(p.fwd.chem.sidx, key=p.fwd.chem.sidx.get)), "theta": th, "names": np.array(p.names), "kind": rows["kind"]}
for start in sys.argv[3:]:
    y, ref = jnp.asarray(cols["Y"], float), refs
    for k in range(stages):
        t0 = time.time()
        y, cd = cold(ct) if start == "cold" and k == 0 else warm(ct, y, *ref)
        y.block_until_ready()
        ref = own
        mu = np.asarray(p.observed_depth_from_y_jit(y, jnp.asarray(th)), float)
        r = {"Y": np.asarray(y, np.float32), "mu": mu, "ok": np.asarray(cd.conv_normal), "acc": np.asarray(cd.accept_count), "t": np.asarray(cd.t), "longdy": np.asarray(cd.longdy), "sp": np.asarray(cd.cell_species), "layer": np.asarray(cd.cell_layer), "vmr": np.asarray(cd.cell_vmr), "why": np.asarray(cd.termination_reason)}
        out |= {f"{start}{k}_{q}": v for q, v in r.items()}
        np.savez(W / f"{start}.npz", **out)
        print(f"{start} stage {k}: {time.time() - t0:.0f} s; steps {r['acc'].tolist()}; ok {r['ok'].astype(int).tolist()}; longdy {np.round(r['longdy'], 4).tolist()}; log t {np.round(np.log10(r['t']), 1).tolist()}", flush=True)
print("done", flush=True)
