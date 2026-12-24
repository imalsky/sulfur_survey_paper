"""Fresh starts of HD 209458b rows with a looser trace floor: cold_atol.py ATOL CAP N_LOST N_CERTIFIED"""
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
from retrieval_framework import chunks, config_schema as C, provenance

atol, cap, n_lost, n_ok = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
only = sys.argv[5] if len(sys.argv) > 5 else None  # solve only the rows of this kind, of the same draw
CHK = S / "runs" / "hd209458b_end_check"  # the run's posterior and its check's rows
s, post = np.load(CHK / "spot_check_rows.npz"), np.load(CHK / "nautilus_posterior.npz", allow_pickle=True)
i, run = s["posterior_index"], s["log_l_run"]
first, second = np.isfinite(s["log_l_cold"]), np.isfinite(s["log_l_cold_second"])
_, u0 = np.unique(i, return_index=True)
uniq = np.zeros(len(i), bool); uniq[u0] = True
g = np.random.default_rng(3)
pick = np.concatenate([g.choice(np.flatnonzero(uniq & np.logical_not(first | second)), n_lost, False), g.choice(np.flatnonzero(uniq & second), n_ok // 2, False), g.choice(np.flatnonzero(uniq & first), n_ok - n_ok // 2, False)])
kind = np.array(["lost"] * n_lost + ["second"] * (n_ok // 2) + ["first"] * (n_ok - n_ok // 2))
if only:
    pick, kind = pick[kind == only], kind[kind == only]

name = "hd209458b_all_nautilus_partial2"
rd = S / "runs" / name
d = json.loads((rd / "config.nas.json").read_text())
os.chdir(REPO)
X.HERE = W
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items() if k in {f.name for f in fields(C.Config)}}
kw.update(vulcan_cfg_name=str(rd / "vulcan_cfg.yaml"), out_dir=W, obs_dir=X.write_bins(name, d), cold_lanes=len(pick))
base = C.Config(**kw)
C.export_network(base)
from retrieval_framework import pipeline as P

case = provenance.write_case_variant(base.vulcan_cfg_name, W / f"cold_atol_{atol:g}.yaml", atol=atol, count_max=cap)
p = P.build_pipeline(replace(base, vulcan_cfg_name=str(case)))
o = np.load(rd / "observations.npz")
p.set_observations(o["depth"], o["sigma"])
Z = 1.0 / (1.0 + np.exp(-np.asarray(post["u"], float)[i[pick]]))
t0 = time.time()
L, frozen = chunks.cold_log_l(p, p.fwd.rt.jit(p._make_batch_eval("cold")), len(pick), Z)
best = np.where(first, s["log_l_cold"], s["log_l_cold_second"])[pick]
np.savez(W / f"cold_atol_{atol:g}{only or str()}.npz", index=i[pick], kind=kind, run=run[pick], cold=best, L=L, frozen=frozen, theta=post["theta"][i[pick]])
print(f"{time.time() - t0:.0f} s", flush=True)
for k, q, r, c, n, f in zip(kind, post["theta"][i[pick]][:, 2], run[pick], best, L, frozen):
    print(f"row {k:7s} Kzz {np.exp(q) * 1e9:.2e}  lnL run {r:.2f}  check {c:.2f}  loose floor {n:.2f}  frozen {bool(f)}", flush=True)
print("done", flush=True)
