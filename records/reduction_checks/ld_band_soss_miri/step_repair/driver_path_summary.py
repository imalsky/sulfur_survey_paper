"""Refusals and depth moves (shipped -> step) on every production band, against the earlier linear run.

usage: driver_path_summary.py   (reads logs/driver_path_step.csv and logs/driver_path_linear.csv beside it)
"""

from pathlib import Path

import pandas as pd

LOGS = Path(__file__).resolve().parent / "logs"
d = pd.read_csv(LOGS / "driver_path_step.csv")
o = pd.read_csv(LOGS / "driver_path_linear.csv")
print("cases", len(d), "(linear run", len(o), ")")
print("refused, step:")
print(d[d.refused.fillna("") != ""][["target", "det", "grid", "refused"]].to_string())
print("refused, linear:")
print(o[o.refused.fillna("") != ""][["target", "det", "grid"]].to_string())
print(d.groupby(["mode", "grid"]).agg(n=("nbins", "sum"), max_move=("max_abs_move_ppm", "max"),
                                      med_rms=("rms_move_ppm", "median")).round(2).to_string())
print(d.sort_values("max_abs_move_ppm", ascending=False).head(8)[["target", "det", "grid", "move_ppm", "at_um",
                                                                  "rms_move_ppm"]].to_string())
