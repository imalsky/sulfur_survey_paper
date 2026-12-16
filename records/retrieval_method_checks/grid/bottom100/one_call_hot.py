"""One cold likelihood batch on a rebuilt survey spec (100 bar chemistry bottom), CPU, 2 lanes."""

import dataclasses
import sys
import time

import numpy as np

from retrieval_framework import config_schema as C
from retrieval_framework.run_setup import export_runtime, load_spec

spec = load_spec(sys.argv[1])
export_runtime(dataclasses.replace(spec.runtime, solver="fast"))  # no FFI kernel on daw
cfg = dataclasses.replace(spec.cfg, cold_lanes=2)
C.export_network(cfg)
from retrieval_framework import pipeline as P  # noqa: E402
from retrieval_framework.run_nautilus import make_loglike  # noqa: E402
from retrieval_framework.run_setup import set_observations  # noqa: E402

pipe = P.build_pipeline(cfg)
set_observations(cfg, pipe, P)
nd = len(C.active_parameters(cfg))
print(
    "n_dim",
    nd,
    "nz chem",
    len(pipe.fwd.p_chem_bar),
    "p_chem range",
    float(np.max(pipe.fwd.p_chem_bar)),
    float(np.min(pipe.fwd.p_chem_bar)),
    flush=True,
)
Z = np.full((2, nd), 0.5)
if (
    len(sys.argv) > 2
):  # the hot corner: TrES-4b at Tint 700 K, Kzz 1e9, round 2's kappa, gamma and Tirr, lnZ 0, C/O 0.549
    Z[:] = [0.575, 0.776, 0.4, 0.5, 0.3, 0.4, 0.757, 0.999, 0.5, 0.5, 0.5]
tally = {}
like = make_loglike(pipe, 2, tally)
t0 = time.perf_counter()
L = like(Z)
print("logL", L, "tally", tally, f"wall {time.perf_counter() - t0:.0f} s", flush=True)
