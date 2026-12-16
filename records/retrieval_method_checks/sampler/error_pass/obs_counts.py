"""Print the observation groups, bin counts per group and wavelength ranges of each survey run spec.

Usage (from the vulcan-retrieval root): python -I <this file>
"""

import os, sys

os.environ["JAX_PLATFORMS"] = "cpu"
sys.dont_write_bytecode = True
import numpy as np
from collections import Counter
from retrieval_framework import run_setup, observations

for s in ["wasp17b_all", "wasp17b_patchy", "wasp94ab_all", "ngts2b_all", "hatp30b_all", "wasp15b_all", "tres4b_all"]:
    spec = run_setup.load_spec("runs/survey/%s.yaml" % s)
    o = observations.load_real_observations(spec.cfg)
    cnt = Counter(o["group"].tolist())
    print(
        s,
        "groups(ref first):",
        o["groups"],
        "counts",
        dict(cnt),
        "total",
        len(o["wl"]),
        "wl %.4f-%.4f" % (o["wl"].min(), o["wl"].max()),
        "edges %.4f-%.4f" % (o["wl_lo"].min(), o["wl_hi"].max()),
    )
