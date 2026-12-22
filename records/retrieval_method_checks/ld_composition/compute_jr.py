"""d mu / d lnR0 for the top-weight posterior rows of mu_cache.npz, by a central finite difference of the run's RT.

    python scratch/ld_composition/compute_jr.py RUN_DIR CACHE N EPS   (repo root; GPU)

Used to test whether a flat depth change is absorbed by the sampled reference radius (transport of each row's lnR0).
"""

import sys
from pathlib import Path

import numpy as np

from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json

out, cache, N, EPS = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), int(sys.argv[3]), float(sys.argv[4])
here = Path(__file__).resolve().parent
cfg = config_from_json(out / "config.json")
C.export_network(cfg)
import jax.numpy as jnp  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

from retrieval_framework import pipeline as P  # noqa: E402

post = np.load(out / "nautilus_posterior.npz")
pipe = P.build_pipeline(cfg)
c = np.load(cache)
rows = c["rows"][:N]
TH = np.asarray(post["theta"], np.float64)[rows]
k = pipe.n_chem_tp
parts = sorted((out / "anchors").glob("anchors_*.npz"))
zs = [np.load(f)["z"] for f in parts]
offs = np.cumsum([0] + [len(z) for z in zs])
d, j = cKDTree(np.concatenate(zs)).query(1.0 / (1.0 + np.exp(-post["u"][rows, :k])))
if d.max() > 1e-9:
    raise RuntimeError("anchor mismatch")
part = np.searchsorted(offs, j, "right") - 1
Yall = {}
for p in np.unique(part):
    Yall[p] = np.load(parts[p])["Y"]
Y = np.stack([Yall[p][jj - offs[p]] for p, jj in zip(part, j)])
del Yall
ir = pipe.lnR0_idx
JR = []
B = 256
for s in range(0, N, B):
    th = TH[s : s + B]
    m = []
    for e in (EPS, -EPS):
        t2 = th.copy()
        t2[:, ir] += e
        m.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(Y[s : s + B]), jnp.asarray(t2)), np.float64))
    JR.append((m[0] - m[1]) / (2 * EPS))
    print(f"{s + len(th)}/{N}", flush=True)
JR = np.concatenate(JR)
np.savez(here / f"jr_{N}.npz", rows=rows, jr=JR, eps=EPS)
print("done", flush=True)
