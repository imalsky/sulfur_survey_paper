"""S/O with the Mie cloud switched off and the power-law cloud free to respond: python nomie.py NAME [NAME ...]

Needs grid.npz and grid_nomie.npz of the same rows. A row's weight without the Mie cloud is its likelihood integrated
over the power-law cloud, lnR0 and the offsets, over the same integral with the Mie cloud on (cloud_spots.py).
"""
import json
import sys

import numpy as np

import cloud_spots as C
import spots as S

for name in sys.argv[1:]:
    run = S.HERE / "runs" / name
    on, off = C.CloudRun(name), C.CloudRun(name, run / "grid_nomie.npz")
    if not np.array_equal(on.th[:, 0], off.th[:, 0]):
        raise ValueError(f"{name}: the two grids hold different rows")
    on.iw = on.iw / on.iw.sum()
    ones = np.ones(len(on.d))
    a, b = (r.integral(r.at_eps(ones), C.TOP) for r in (on, off))
    res = S.shifts(on, b - a, np.random.default_rng(0))
    res["dlnl_max"] = float((b - a).max())
    (run / "nomie.json").write_text(json.dumps(res, indent=1))
    print(f"{name}: rows {len(a)}, ln B of no Mie {res['lnB']:+.2f}, best row {res['dlnl_max']:+.2f}, ESS {res['ess']:.0f}/{res['ess0']:.0f}  "
          + "  ".join(f"{k} {res[k][0]:+.2f}+-{res[k][1]:.2f} (x{res[k][2]:.2f})" for k in S.PAR))
