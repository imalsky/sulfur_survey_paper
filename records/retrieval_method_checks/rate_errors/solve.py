"""Chemistry of random posterior draws of one planet, solved cold in one batch, for adjoint.py.

Run in the vulcan-retrieval checkout, on one GPU. The run's two stages, at a tighter tolerance than the run's; writes
each draw's final solver state to OUT/CASE_NUMBER.pkl.

    python scratch/rate_errors/solve.py CASE OUT FIRST LAST     draws FIRST to LAST-1 of the seeded list
"""

import dataclasses
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C, provenance
from retrieval_framework.nautilus_report import config_from_json

N_LIST = 400  # length of the seeded list of draws; its first 24 are those of the HSO test
TIGHT = {"yconv_cri": 1e-3, "yconv_min": 1e-3, "rtol": 0.05, "count_max": 15000}  # the adjoint needs a fixed point

case, out, first, last = sys.argv[1], Path(sys.argv[2]).resolve(), int(sys.argv[3]), int(sys.argv[4])
run = Path("output/survey", f"{case}_all_nautilus").resolve()
work = out / f"{case}_cfg_{first}"
work.mkdir(parents=True, exist_ok=True)
cfg = config_from_json(run / "config.json")
name = provenance.write_case_variant(cfg.vulcan_cfg_name, work / "vulcan_cfg.yaml", **TIGHT)
cfg = dataclasses.replace(
    cfg,
    vulcan_cfg_name=str(name),
    out_dir=work,
    obs_dir=Path("data/survey", Path(cfg.obs_dir).name).resolve(),
    cold_lanes=1,
)
C.export_network(cfg)
os.environ["VULCAN3_SOLVER"] = "fast"  # the adjoint does not run through the CUDA kernel
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402
from vulcan3 import outer_loop  # noqa: E402

pipe = P.build_pipeline(cfg)
post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
pipe.set_observations(obs["depth"], obs["sigma"])
nui = P.make_nuisance_marginal(cfg, pipe.groups, pipe.obs["group"], obs["correlation"])  # the run's own errors
if [str(g) for g in obs["group"]] != [str(g) for g in pipe.obs["group"]]:
    raise RuntimeError("the bins of the run and of the data files are in different order")
chem = pipe.fwd.chem
integ = chem._integ
prep = jax.vmap(chem.run_diag.__self__.setup.seeded_prep, out_axes=(0, outer_loop.ATM_STATIC_BATCH_AXES))


@jax.jit
def solve(theta, y0):
    """Continue each draw from its column y0, solved at the baseline composition; None starts cold."""
    zero = jnp.zeros(theta.shape[0])
    init, atm = prep(theta, y0, zero, zero, zero)
    final = integ.run_batch(init, atm)
    return final, atm, jax.vmap(chem.conv_normal_at_exit)(final)


w = np.exp(post["log_w"] - post["log_w"].max())
rows = np.random.default_rng(0).choice(w.size, N_LIST, p=w / w.sum())[first:last]
theta = jnp.asarray(post["theta"][rows])
th = theta[:, : pipe.n_chem_tp]
t0 = time.time()
first_stage, _, _ = jax.block_until_ready(solve(pipe.fwd._baseline_composition(th, 1), None))
print(f"stage 1: {time.time() - t0:.0f} s, steps to {int(first_stage.accept_count.max())}", flush=True)
final, atm, ok = jax.device_get(solve(th, first_stage.y))
print(f"stage 2: {time.time() - t0:.0f} s, steps {np.sort(final.accept_count)}, certified {ok.sum()} of {ok.size}", flush=True)
for j, r in enumerate(rows):
    one = jax.tree.map(lambda a, j=j: a[j], final)
    axes = outer_loop.ATM_STATIC_BATCH_AXES
    one_atm = type(atm)(*[a if ax is None else a[j] for a, ax in zip(atm, axes, strict=True)])
    with open(out / f"{case}_{first + j:03d}.pkl", "wb") as f:
        pickle.dump({"row": r, "ok": bool(ok[j]), "theta": np.asarray(theta[j]), "final": one, "atm": one_atm}, f)
