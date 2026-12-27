"""Draws of a planet's current full fit solved again on the CPU: the saved rows of these planets come from fits to older spectra and match today's badly.

python draws.py PLANET PART N_PARTS   (from the repo root; one CPU each; writes draws/PLANET_NNN.npz as each draw finishes)
"""

import dataclasses
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json, weights

N_DRAWS = 40
case, part, n_part = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
here = Path("scratch/excess/draws").resolve()
run = Path("output/survey", f"{case}_all_nautilus").resolve()
cfg = config_from_json(run / "config.json")
work = here / f"{case}_{part}"
work.mkdir(exist_ok=True)
cfg = dataclasses.replace(
    cfg, out_dir=work, obs_dir=Path("data/survey", Path(cfg.obs_dir).name).resolve(), cold_lanes=1
)
C.export_network(cfg)
from retrieval_framework import hardware  # noqa: E402

hardware.choose_solver()
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

post = np.load(run / "nautilus_posterior.npz")
idx = np.random.default_rng(7).choice(len(post["log_w"]), size=N_DRAWS, p=weights(post["log_w"]))
pipe = P.build_pipeline(cfg)
if list(pipe.names) != [str(s) for s in post["param_names"]]:
    raise RuntimeError(f"pipeline parameters {pipe.names}, posterior {list(post['param_names'])}")
for k in range(part, N_DRAWS, n_part):
    t0 = time.time()
    Y, cd = pipe._solve_cold_batch(jnp.asarray(post["theta"][idx[k : k + 1]])[:, : pipe.n_chem_tp])
    ok = np.asarray(cd.conv_normal) > 0.5
    np.savez(
        here / f"{case}_{k:03d}.npz",
        idx=idx[k : k + 1],
        theta=post["theta"][idx[k : k + 1]],
        log_l=post["log_l"][idx[k : k + 1]],
        Y=np.asarray(Y),
        ok=ok,
    )
    print(f"{case} draw {k}: certified {ok[0]}, {time.time() - t0:.0f} s", flush=True)
