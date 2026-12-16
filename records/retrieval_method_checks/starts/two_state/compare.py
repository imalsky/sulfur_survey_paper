"""Binned depth of each draw's cold and near columns before and after the continuation; the gaps between them."""

import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/ml_start")
import numpy as np

import common as K

OUT = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/two_state/out"
DRAWS = (37, 45, 46, 29)
spec, pipe = K.build()
import jax.numpy as jnp

from retrieval_framework import pipeline as P
from retrieval_framework.run_setup import set_observations

set_observations(spec.cfg, pipe, P)
T = np.load(f"{K.ROOT}out/main/test.npz")
cols, ths, names = [], [], []
for d in DRAWS:
    for a in ("cold", "near"):
        r = np.load(f"{OUT}/{a}_{d:03d}.npz")
        for k in ("y_start", "y"):
            cols.append(r[k])
            ths.append(T["theta"][d])
            names.append((d, a, k, r["stats"]))
mu = np.asarray(
    pipe.observed_depth_from_y_jit(jnp.asarray(np.stack(cols), pipe.dtype), jnp.asarray(np.stack(ths), pipe.dtype))
)
D = {(n[0], n[1], n[2]): m * 1e6 for n, m in zip(names, mu)}
for n in names[1::2]:
    d, a, _, st = n
    print(
        f"draw {d} {a}: continued {int(st[0])} accepts, cert {int(st[1])}, longdy {st[2]:.3g}, t {st[4]:.3g} s; "
        f"depth moved {np.abs(D[(d, a, 'y')] - D[(d, a, 'y_start')]).max():.2f} ppm"
    )
for d in DRAWS:
    g0 = np.abs(D[(d, "near", "y_start")] - D[(d, "cold", "y_start")]).max()
    g1 = np.abs(D[(d, "near", "y")] - D[(d, "cold", "y")]).max()
    print(f"draw {d}: near-cold gap {g0:.2f} ppm before, {g1:.2f} ppm after")
