"""The end check's second solve on another planet's rows, against the run's own columns: two.py NAME ATOL CAP LANES"""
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

name, atol, cap, lanes = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])

rd = S / "runs" / f"{name}_check"
d = json.loads((rd / "config.json").read_text())
os.chdir(REPO)
X.HERE = W
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items() if k in {f.name for f in fields(C.Config)}}
kw.update(vulcan_cfg_name=str(rd / "vulcan_cfg.yaml"), out_dir=W, obs_dir=X.write_bins(f"{name}_check", d), cold_lanes=lanes)
base = C.Config(**kw)
C.export_network(base)
import jax.numpy as jnp
from retrieval_framework import pipeline as P

case = provenance.write_case_variant(base.vulcan_cfg_name, W / f"{name}.yaml", atol=atol, count_max=cap)
p = P.build_pipeline(replace(base, vulcan_cfg_name=str(case)))
o = np.load(rd / "observations.npz")
p.set_observations(o["depth"], o["sigma"])
b, c = np.load(W / f"{name}.npz"), np.load(W / f"{name}_cols.npz")
assert np.array_equal(c["found"], np.arange(len(b["u"])))
th = np.asarray(p.theta_batch(jnp.asarray(b["u"])), float)
t0 = time.time()
Y, cd = p.fwd.rt.jit(p.fwd.chem_solve_cold_diag_batch)(jnp.asarray(th[:, : p.n_chem_tp]))
Y.block_until_ready()
print(f"{time.time() - t0:.0f} s for {len(th)} rows on {lanes} lanes", flush=True)
np.savez(W / f"{name}_out.npz", Y=np.asarray(Y, np.float32), ok=np.asarray(cd.conv_normal), acc=np.asarray(cd.accept_count), t=np.asarray(cd.t), why=np.asarray(cd.termination_reason))


def spectra(y):
    q = np.concatenate([np.asarray(p.observed_depth_from_y_jit(jnp.asarray(y[k : k + 12], float), jnp.asarray(th[k : k + 12])), float) for k in range(0, len(th), 12)])
    return q, np.array([float(p.nuisance.log_marginal(p.nuisance.stats(jnp.asarray(m), p.obs_depth_jax, p.obs_sigma_jax), p.obs_sigma_jax)) for m in q])


(mu, L), (mu0, L0) = spectra(np.asarray(Y)), spectra(c["Y"])
ok, acc = np.asarray(cd.conv_normal) > 0.5, np.asarray(cd.accept_count)
np.savez(W / f"{name}_out.npz", Y=np.asarray(Y, np.float32), ok=ok, acc=acc, t=np.asarray(cd.t), why=np.asarray(cd.termination_reason), mu=mu, L=L, mu_own=mu0, L_own=L0, kind=b["kind"], run=b["run"], cold=b["cold"], theta=th)
rms, dl = 1e6 * np.sqrt(((mu - mu0) ** 2).mean(1)), L - L0
for k in ("lost", "second", "first"):
    q = b["kind"] == k
    g = q & ok
    print(f"{k:7s} certified {g.sum()} of {q.sum()}; steps median {np.median(acc[q]):.0f} max {acc[q].max()}; against the run's own column: rms median {np.median(rms[g]):.2f} max {rms[g].max():.2f} ppm, |dlnL| median {np.median(np.abs(dl[g])):.3f} max {np.abs(dl[g]).max():.3f}, over 1: {(np.abs(dl[g]) > 1).sum()}; the check's own dlnL here: median {np.nanmedian(np.where(np.isfinite(b['cold'][q]), b['cold'][q] - b['run'][q], np.nan)):.2f}", flush=True)
for j in np.flatnonzero(np.logical_not(ok) | (np.abs(dl) > 0.5)):
    print(f"  row {j} {b['kind'][j]} Kzz {np.exp(th[j, 2]) * 1e9:.2e} ok {bool(ok[j])} steps {acc[j]} rms {rms[j]:.2f} ppm dlnL {dl[j]:.2f}")
print("done", flush=True)
