"""Limb-darkening coefficients of every grid on each detector's own science bins; writes grids.pkl. No network."""
import pickle
import re
import socket
import sys


def _no(*_a, **_k):
    raise RuntimeError("network blocked")


socket.socket.connect = _no
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, f"{P}/scratch/ld_grids")
sys.path.insert(0, "/home/imalsky/tmp/advice_b")
import contextlib  # noqa: E402
import io  # noqa: E402
import tomllib  # noqa: E402
from pathlib import Path  # noqa: E402

import coeffs as K  # noqa: E402
import numpy as np  # noqa: E402
from lib import V, visits  # noqa: E402

tg = tomllib.load(open(f"{P}/code/reduction_pipeline/targets.toml", "rb"))
MODE = {"order1": "SOSS1", "order2": "SOSS2", "mirimage": "MIRI"}
DIRS = [K.OUT / "exotic_ld_data_extra", Path(P) / "data/reduction_reference_files/exotic_ld_data"]
out = {}
for T, d, f in visits():
    c = tg[T]
    v = V(T, d, f)
    mode = MODE.get(d) or c["mode"]
    star = (c["teff"], c["logg"], c["feh"])
    r = {"ours": v.ld, "star": star, "w": v.w}
    for g in ["mps1_tri", "stagger", "kurucz_tri", "mps2_tri"]:
        for folder in DIRS:  # the nodes of one host are in one folder or the other
            K.LD_DATA = folder
            K._sld.cache_clear()
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    r[g] = np.array([K.coefficients(star, mode, np.array([a, b]), g)[0] for a, b in zip(v.wl, v.wh)])
                break
            except Exception as e:  # noqa: BLE001 - reported below, the grid is left out
                print(T, d, g, folder.name, "FAILED", re.sub(r"\s+", " ", repr(e))[:120], flush=True)
    print(T, d, mode, star, "mps1_tri-ours max", np.abs(r.get("mps1_tri", np.nan) - v.ld).max().round(4), [k for k in r], flush=True)
    out[(T, d)] = r
pickle.dump(out, open(f"{P}/scratch/ld_rule/grids.pkl", "wb"))
