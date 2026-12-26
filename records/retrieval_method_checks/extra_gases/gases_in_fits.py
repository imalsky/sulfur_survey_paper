"""CS2, CS, H2O2 and all sulfur in the survey fits' chemistry: 16, 50, 84 % of the log10 mixing ratio at some pressures.

Run with the workspace python. Reads the rows drawn from each fit (pick_rows.py); columns.json names their species.
"""

import json, re
from pathlib import Path

import numpy as np

ROWS = Path("/scratch/imalsky/unknowns")
FILES = dict(wasp107b="now/wasp107b_rows.npz", wasp80b="rew/wasp80b_final.npz", wasp39b="rew/wasp39b_final.npz")
col = json.loads((Path(__file__).parent / "columns.json").read_text())
names, p, gas = col["species"], np.array(col["p_bar"]), np.array(col["gas"]) > 0
sulfur = np.array([sum(int(n or 1) for n in re.findall(r"S(?!i)(\d*)", s)) for s in names])
for case, file in FILES.items():
    r = np.load(ROWS / file)
    y = r["Y"] / r["Y"][:, :, gas].sum(-1, keepdims=True)
    pick = np.random.default_rng(0).choice(len(y), 2000, p=r["iw"] / r["iw"].sum())
    for bar in (1e-2, 1e-3, 1e-4, 1e-5):
        x = y[pick, np.argmin(np.abs(np.log(p / bar)))]
        q = {s: x[:, names.index(s)] for s in ("CS2", "CS", "H2O2", "SO2", "CH4")} | {"all S": x @ sulfur}
        print(
            case,
            f"{bar:.0e} bar",
            {k: np.percentile(np.log10(v + 1e-30), [16, 50, 84]).round(1).tolist() for k, v in q.items()},
        )
