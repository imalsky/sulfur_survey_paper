"""NRS2: gap measured against B's and the missing counts', by brightness. python nrs2.py (Eureka! python, from the survey folder)."""
import sys
from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "row_test")]
from implied import nbr, response  # noqa: E402
import importlib.util as u
s = u.spec_from_file_location("sumread", Path(__file__).resolve().parent / "read.py"); S = u.module_from_spec(s); s.loader.exec_module(S)
for v in ("WASP-107b_G395H", "HAT-P-1b"):
    q, a, keep, sh = nbr.setup(v + "_nrs2")
    y, g = q["lin"].astype(float), np.flatnonzero(q["good"])
    t, oot = q["t"], sh < 1e-6
    h = (y.shape[1] + 1) // 2
    light = y[oot][:, :, g].mean(0).sum(0)
    for lab, c in [("all", g)] + [(f"third {k + 1}", g[i]) for k, i in enumerate(np.array_split(np.argsort(light), 3))]:
        z = y[:, :, c].sum(2); f = z[oot].mean(0)
        m, e, d = S.gap(z[:, :h].sum(1), z[:, h:].sum(1), a, keep, sh, t)
        r = [response(f, *k) for k in ((1, 4), (3, 3))]
        print(f"{v} NRS2 {lab}: MEASURED {m:+.2f} +- {e:.2f}; B gap " + " ".join(f"{i[0] - i[1]:+.2f}" for i in r) + " depth error " + " ".join(f"{i[2]:+.2f}" for i in r) + f"; missing counts gap {S.missing(f)[0]:+.2f}, error {S.missing(f)[1]:+.2f}")
