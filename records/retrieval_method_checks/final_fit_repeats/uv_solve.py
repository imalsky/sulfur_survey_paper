"""ln L of WASP-80b's 48 random draws solved cold under another stellar file. python <this file> VARIANT PART PARTS OUT_DIR

OUT_DIR/files/VARIANT.txt is the light (uv_files.py; base.txt is a copy of the fit's own)."""
import dataclasses
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C, hardware, provenance
from retrieval_framework.nautilus_report import config_from_json

HERE = Path(sys.argv[4]).resolve()
variant, part, parts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
run = Path("output/survey/wasp80b_all_nautilus").resolve()
work = HERE / "out" / f"{variant}_{part}"
work.mkdir(parents=True, exist_ok=True)
cfg = config_from_json(run / "config.json")
name = provenance.write_case_variant(cfg.vulcan_cfg_name, work / "vulcan_cfg.yaml", sflux_file=str(HERE / f"files/{variant}.txt"))
cfg = dataclasses.replace(cfg, vulcan_cfg_name=str(name), out_dir=work, obs_dir=Path("data/survey/wasp80b").resolve(), cold_lanes=1)
C.export_network(cfg)
hardware.choose_solver()
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

pipe = P.build_pipeline(cfg)
post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
pipe.set_observations(obs["depth"], obs["sigma"])
nui = P.make_nuisance_marginal(cfg, pipe.groups, pipe.obs["group"], obs["correlation"])
if [str(g) for g in obs["group"]] != [str(g) for g in pipe.obs["group"]]:
    raise RuntimeError("the bins of the run and of the data files are in different order")
w = np.exp(post["log_w"] - post["log_w"].max())
rows, got = np.random.default_rng(0).choice(w.size, 48, p=w / w.sum())[24 if variant == "base" else 0 :][part::parts], []  # the first 24 have a cold base from the HSO check
for r in rows:
    t, th, ll = time.time(), jnp.asarray(post["theta"][r][None]), np.nan
    y, cd = pipe._solve_cold_batch(th[:, : pipe.n_chem_tp])
    if np.asarray(cd.conv_normal)[0] > 0.5:
        m = pipe.observed_depth_from_y_jit(y, th)[0]
        ll = float(nui.log_marginal(nui.stats(m, pipe.obs_depth_jax, pipe.obs_sigma_jax), pipe.obs_sigma_jax))
    got.append((r, post["log_l"][r], ll))
    print(variant, r, f"ln L {got[-1][1]:.2f} -> {ll:.2f}, {time.time() - t:.0f} s", flush=True)
    np.save(HERE / "out" / f"{variant}_{part}.npy", np.array(got))
