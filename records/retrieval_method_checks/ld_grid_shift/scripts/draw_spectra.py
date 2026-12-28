"""Binned model depths of picked posterior rows of a finished survey fit, from their saved chemistry.

Use, from vulcan-retrieval: draw_spectra.py CASE ROWS.npz OUT.npz
Only the radiative transfer is run. OUT holds `mu`, the depth of every row in every fitted bin, and for every
RADIUS_STRIDE-th row (`radius_row`) `dmu`, its change per unit of ln R0 at fixed gas amounts.
"""

import dataclasses
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema, hardware
from retrieval_framework.nautilus_report import config_from_json

RADIUS_STRIDE = 8
RADIUS_STEP = 2e-3  # in ln R0, about 80 ppm of a 2 % depth
BATCH = 9  # rows a call: the batch size the runs' own spectra were checked with
DATA_FOLDER = {"hd209458b": "hd209b", "hd189733b": "hd189b", "wasp39b": "w39b", "wasp107b": "w107b",
               "wasp166b": "w166b", "wasp96b": "w96b"}  # fmt: skip


def main():
    """Compute and save the depths of one case."""
    case, rows_file, out_file = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    run = Path(f"output/survey/{case}_all_nautilus")
    cfg = config_from_json(run / "config.json")
    data = Path(f"data/survey/{DATA_FOLDER.get(case, case)}").resolve()
    cfg = dataclasses.replace(cfg, out_dir=out_file.parent, obs_dir=data, cold_lanes=1)
    config_schema.export_network(cfg)
    hardware.choose_solver()
    import jax.numpy as jnp  # noqa: PLC0415  (after the solver choice)
    from retrieval_framework import pipeline  # noqa: PLC0415

    pipe = pipeline.build_pipeline(cfg)
    rows, obs = np.load(rows_file), np.load(run / "observations.npz")
    if list(rows["names"]) != list(pipe.names) or not np.allclose(pipe.obs["wl"], obs["wl"], rtol=0, atol=1e-9):
        raise ValueError(f"{case}: the rows' parameters or the data's bins are not those of the finished fit")
    gas, theta = rows["Y"].astype(np.float64), rows["theta"]

    def depths(gas_rows, theta_rows):
        out, start = [], time.time()
        for i in range(0, len(theta_rows), BATCH):
            q = np.minimum(np.arange(i, i + BATCH), len(theta_rows) - 1)
            out.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(gas_rows[q]), jnp.asarray(theta_rows[q]))))
            if i % (20 * BATCH) == 0:
                print(case, i, len(theta_rows), f"{time.time() - start:.0f} s", flush=True)
        return np.concatenate(out)[: len(theta_rows)].astype(np.float64)

    mu = depths(gas, theta)
    k = np.arange(0, len(theta), RADIUS_STRIDE)
    moved = theta[k].copy()
    moved[:, list(pipe.names).index("lnR0")] += RADIUS_STEP
    np.savez(out_file, mu=mu, radius_row=k, dmu=(depths(gas[k], moved) - mu[k]) / RADIUS_STEP)
    print(case, "done", flush=True)


if __name__ == "__main__":
    main()
