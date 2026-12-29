"""Depths of 64 random HD 189733b rows with one gas's opacity left out; the chemistry is the row's own. python <this file> GAS|none OUT_DIR"""
import dataclasses
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema, hardware
from retrieval_framework.nautilus_report import config_from_json

gas, out = sys.argv[1], Path(sys.argv[2]).resolve()
cfg = config_from_json(Path("output/survey/hd189733b_all_nautilus/config.json"))
work = out / gas
work.mkdir(parents=True, exist_ok=True)
if gas != "none" and gas not in cfg.molecules:
    raise ValueError(f"{gas} is not among {cfg.molecules}")
cfg = dataclasses.replace(cfg, out_dir=work, obs_dir=Path("data/survey/hd189b").resolve(), cold_lanes=1, molecules=tuple(m for m in cfg.molecules if m != gas))
config_schema.export_network(cfg)
hardware.choose_solver()
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline  # noqa: E402

pipe = pipeline.build_pipeline(cfg)
draws = Path(__file__).resolve().parents[3] / "scratch/ld_shift/gpu/hd189733b"
rows, saved = np.load(draws / "rows.npz"), np.load(draws / "mu.npz")["mu"]
pick = np.random.default_rng(0).choice(len(rows["iw"]), 64, p=rows["iw"] / rows["iw"].sum())
Y, theta, mu, start = rows["Y"][pick].astype(np.float64), rows["theta"][pick], [], time.time()
for i in range(64):
    mu.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(Y[i : i + 1]), jnp.asarray(theta[i : i + 1])))[0])
    if i % 8 == 0:
        print(gas, i, f"{time.time() - start:.0f} s, saved minus new {1e6 * np.abs(saved[pick[i]] - mu[-1]).max():.3f} ppm", flush=True)
np.savez(out / f"{gas}.npz", mu=np.array(mu), pick=pick, saved=saved[pick], wl=np.asarray(pipe.obs["wl"]))
