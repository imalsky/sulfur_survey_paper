"""log L of 24 random posterior draws of one planet, each solved again from a cold start (WASP-166b: all 48).

Run in the vulcan-retrieval checkout, on CPU. Saves the draw's row, the fit's own log L and the new one (NaN: not certified).

    python solve.py CASE OUT_DIR [NETWORK]     NETWORK: SNCHO_photo_network_2025.txt with added_reactions.txt put after
                                               its two-body reactions; left out, the fit's own network
"""
import dataclasses
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C, provenance
from retrieval_framework.nautilus_report import config_from_json

case, out = sys.argv[1], Path(sys.argv[2])
change = {"network": str(Path(sys.argv[3]).resolve())} if len(sys.argv) > 3 else {}
run = Path("output/survey", f"{case}_all_nautilus").resolve()
work = out / case
work.mkdir(parents=True, exist_ok=True)
cfg = config_from_json(run / "config.json")
name = provenance.write_case_variant(cfg.vulcan_cfg_name, work / "vulcan_cfg.yaml", **change)
cfg = dataclasses.replace(cfg, vulcan_cfg_name=str(name), out_dir=work, obs_dir=Path("data/survey", Path(cfg.obs_dir).name).resolve(), cold_lanes=1)
C.export_network(cfg)
from retrieval_framework import hardware  # noqa: E402

hardware.choose_solver()
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

pipe = P.build_pipeline(cfg)
post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
pipe.set_observations(obs["depth"], obs["sigma"])
nui = P.make_nuisance_marginal(cfg, pipe.groups, pipe.obs["group"], obs["correlation"])  # the run's own errors
if [str(g) for g in obs["group"]] != [str(g) for g in pipe.obs["group"]]:
    raise RuntimeError("the bins of the run and of the data files are in different order")
w = np.exp(post["log_w"] - post["log_w"].max())
rows = np.random.default_rng(0).choice(w.size, 48, p=w / w.sum())[:24]
got = []
for r in rows:
    t, th = time.time(), jnp.asarray(post["theta"][r][None])
    y, cd = pipe._solve_cold_batch(th[:, : pipe.n_chem_tp])
    ll = np.nan
    if np.asarray(cd.conv_normal)[0] > 0.5:
        m = pipe.observed_depth_from_y_jit(y, th)[0]
        ll = float(nui.log_marginal(nui.stats(m, pipe.obs_depth_jax, pipe.obs_sigma_jax), pipe.obs_sigma_jax))
    got.append((r, post["log_l"][r], ll))
    print(case, r, f"ln L {got[-1][1]:.2f} -> {ll:.2f}, {time.time() - t:.0f} s", flush=True)
    np.save(out / f"{case}.npy", np.array(got))
