"""Binned depths of TOI-1130b posterior rows with SO2 set to zero and to fixed uniform mixing ratios.

    python toi1130b_so2_rows.py N_ROWS        from the vulcan-retrieval root, after spectra.py

Radiative transfer only, on the rows' saved chemistry columns. Writes toi1130b_so2_rows.npz beside the runs.
"""

import sys

import jax.numpy as jnp
import numpy as np
from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json
from spots import HERE

RUN = HERE / "runs" / "toi1130b_all_nautilus"
LEVELS = (0.0, 1e-5, 1e-4, 1e-3)  # SO2 volume mixing ratio at every level
BATCH = 8  # rows per pass, for a few CPU cores

cfg = config_from_json(HERE.parent / "survey_figures/toi1130b_all/run/config.json")
C.export_network(cfg)
from retrieval_framework import pipeline as P  # noqa: E402

pipe = P.build_pipeline(cfg)
rows = np.load(RUN / "rows.npz")
n = int(sys.argv[1])
pick = np.sort(np.random.default_rng(3).choice(len(rows["iw"]), n, p=rows["iw"] / rows["iw"].sum()))
y, theta = rows["Y"][pick], rows["theta"][pick]
so2 = pipe.fwd.chem.sidx["SO2"]
gas = (y * np.asarray(pipe.fwd.gas_mask, float)).sum(2)


def depths(column):
    """Return the binned depths [row, bin] of the picked rows on the given columns."""
    f = pipe.observed_depth_from_y_jit
    return np.concatenate(
        [
            np.asarray(f(jnp.asarray(column[i : i + BATCH]), jnp.asarray(theta[i : i + BATCH])))
            for i in range(0, n, BATCH)
        ]
    )


out = {}
for level in LEVELS:
    column = y.copy()
    column[:, :, so2] = level * gas
    out[f"{level:g}"] = depths(column)
np.savez(HERE / "toi1130b_so2_rows.npz", idx=pick, base=depths(y), **out)
