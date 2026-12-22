"""WASP-107b: no trilinear Kurucz or MPS2 nodes are on disk, so nearest nodes, each against MPS1 at its nearest node."""
import contextlib
import io
import pickle
import runpy
import sys

sys.argv = ["x"]
import socket  # noqa: E402


def _no(*_a, **_k):
    raise RuntimeError("network blocked")


socket.socket.connect = _no
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path[:0] = [f"{P}/scratch/ld_grids", "/home/imalsky/tmp/advice_b"]
from pathlib import Path  # noqa: E402

import coeffs as K  # noqa: E402
import numpy as np  # noqa: E402
from lib import V, visits  # noqa: E402

G = pickle.load(open("grids.pkl", "rb"))
mode = {"order1": "SOSS1", "order2": "SOSS2", "mirimage": "MIRI", "nrs1": "G395H", "nrs2": "G395H"}
for T, d, f in visits():
    if not T.startswith("WASP-107b"):
        continue
    v, g = V(T, d, f), G[(T, d)]
    m = mode.get(d) or T.split("_")[1]
    for n, var in (("mps1_tri", "mps1"), ("kurucz_tri", "kurucz"), ("mps2_tri", "mps2")):
        for folder in (K.OUT / "exotic_ld_data_extra", Path(P) / "data/reduction_reference_files/exotic_ld_data"):
            K.LD_DATA = folder
            K._sld.cache_clear()
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    g[n] = np.array([K.coefficients(g["star"], m, np.array([a, b]), var)[0] for a, b in zip(v.wl, v.wh)])
                break
            except Exception as e:  # noqa: BLE001
                print(T, d, var, folder.name, repr(e)[:90], flush=True)
    print(T, d, {k: np.shape(x) for k, x in g.items()}, "mps1-ours max", np.abs(g.get("mps1_tri", np.nan) - g["ours"]).max(), flush=True)
pickle.dump(G, open("grids.pkl", "wb"))
