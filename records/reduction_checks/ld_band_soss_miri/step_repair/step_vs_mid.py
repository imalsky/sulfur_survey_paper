"""Largest difference between the driver's intervals (STEP) and midpoint intervals (MID), each against its truth.

usage: step_vs_mid.py   (reads logs/soss_miri_step.csv and logs/g395_step.csv beside it)
"""

from pathlib import Path

import pandas as pd

LOGS = Path(__file__).resolve().parent / "logs"
d = pd.read_csv(LOGS / "soss_miri_step.csv")
d["dd"] = d.stg_STEP_vs_STG - d.stg_MID_vs_STG
for m, g in d.groupby("mode"):
    i = g.dd.abs().idxmax()
    print(
        f"{m}: max |STEP - MID| {g.dd.abs().max():.3f} ppm at {0.5 * (g.lo_um[i] + g.hi_um[i]):.4f} um "
        f"{g.target[i]} {g.det[i]}"
    )
g = pd.read_csv(LOGS / "g395_step.csv")
g["dd"] = g.STEP - g.MID
i = g.dd.abs().idxmax()
print(f"G395: max |STEP - MID| {g.dd.abs().max():.3f} ppm at {g.mid_um[i]:.4f} um {g.target[i]} {g.det[i]}")
