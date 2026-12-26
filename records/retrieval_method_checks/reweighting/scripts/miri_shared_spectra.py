"""Binned model depths of picked posterior rows of a finished survey fit, from their saved chemistry (radiative transfer only): rowspec.py CASE PART PARTS. Run from vulcan-retrieval."""
import dataclasses, sys, time
from pathlib import Path
import numpy as np
from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json
case, part, parts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); run = Path(f"output/survey/{case}_all_nautilus")
cfg = config_from_json(run / "config.json"); cfg = dataclasses.replace(cfg, out_dir=Path("/scratch/imalsky/unknowns/rew"), obs_dir=Path(f"data/survey/{dict(hd209458b='hd209b', wasp39b='w39b').get(case, case)}").resolve(), cold_lanes=1); C.export_network(cfg)
from retrieval_framework import hardware
hardware.choose_solver()
import jax.numpy as jnp
from retrieval_framework import pipeline as P
pipe = P.build_pipeline(cfg); r = np.load(f"/scratch/imalsky/unknowns/rew/{case}_final.npz"); o = np.load(run / "observations.npz")
assert list(r["names"]) == list(pipe.names) and np.allclose(np.asarray(pipe.obs["wl"]), o["wl"], rtol=0, atol=1e-9)
k = np.arange(len(r["iw"]))[part::parts]; Y, T, N, t, out = r["Y"][k], r["theta"][k], 9, time.time(), []
for i in range(0, len(k), N):
    q = np.minimum(np.arange(i, i + N), len(k) - 1); out.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(Y[q]), jnp.asarray(T[q])), np.float64))
    if i % (10 * N) == 0: print(i, len(k), round(time.time() - t), "s", flush=True)
np.savez(f"/scratch/imalsky/unknowns/rew/{case}_mu_{part}of{parts}.npz", k=k, mu=np.concatenate(out)[:len(k)]); print("done", flush=True)
