"""Shift of S/C with the other stellar grids, from the shifts of S/O and C/O that shift_fits.py measured.

Use, from vulcan-retrieval: sc_shifts.py RESULTS_DIR   (reads shifts.csv and shifts_quoted.csv, writes sc_shifts.csv)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from retrieval_framework.nautilus_report import weights

results = Path(sys.argv[1])
key = ["case", "choice", "share"]
table = pd.read_csv(results / "shifts_quoted.csv")[key + ["pass"]].merge(
    pd.read_csv(results / "shifts.csv").drop(columns="pass"), on=key, validate="one_to_one"
)
table["sc_dex"] = (table.s_o * table.s_o_width - table.c_o * table.c_o_width) / np.log(10)
width = {}
for case in table.case.unique():
    post = np.load(f"output/survey/{case}_all_nautilus/nautilus_posterior.npz")
    w, names = weights(post["log_w"]), list(post["param_names"].astype(str))
    keep = w > 0
    x = (post["theta"][keep, names.index("s_o")] - post["theta"][keep, names.index("c_o")]) / np.log(10)
    width[case] = np.sqrt(w[keep] @ (x - w[keep] @ x) ** 2)
table["sc_widths"] = table.sc_dex / table.case.map(width)
table[key + ["pass", "sc_dex", "sc_widths"]].round(3).to_csv(results / "sc_shifts.csv", index=False)
