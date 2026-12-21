"""WASP-107b MIRI: the trace's emcee variants (records/.../wasp107b) applied to the current products as per-bin deltas."""
import glob

import numpy as np
import pandas as pd

from lsqlib import OUT, PAPER, offset_change

R = PAPER + "/records/reduction_checks/miri_pass_bar_traces/wasp107b/"
base = pd.read_csv(OUT / "base_WASP-107b_MIRI_LRS.csv")
rows = []
for ctrl_file, pattern, kind in ((R + "stage13/mcmc_ctrl.csv", R + "stage13/mcmc_*.csv", "stage1-3"),
                                 (R + "mcmc_control.csv", R + "mcmc_*.csv", "fit")):
    c = pd.read_csv(ctrl_file)
    dc = (c.depth - base.d_ours) * 1e6
    print(f"{kind} control minus current production: mean {dc.mean():.2f} rms {dc.std():.2f}; bins 0-31 rms {dc[:32].std():.2f}")
    for f in sorted(glob.glob(pattern)):
        v = pd.read_csv(f)
        name = f.split("mcmc_")[-1][:-4]
        if name in ("ctrl", "control"):
            continue
        o = offset_change(base, v.depth, c.depth)
        # with the variant's own errors in the weights, as the trace scored it
        e = 2 * v.rp * v.err / (2 * v.rp) if "err" in v else None
        ev = v.err.to_numpy()
        w = 1 / (ev**2 + base.e_pub.to_numpy() ** 2)
        new = base.diff_ppm.to_numpy() + (v.depth - c.depth).to_numpy() * 1e6
        rows.append(dict(kind=kind, variant=name, **{x: round(y, 1) for x, y in o.items()},
                         offset_own_weights=round(float(np.sum(w * new) / np.sum(w)), 1)))
out = pd.DataFrame(rows)
print(out.to_string(index=False))
out.to_csv(OUT / "w107_variants.csv", index=False)
