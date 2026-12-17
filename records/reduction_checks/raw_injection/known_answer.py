"""Known-answer test of compare_injection.py's joint feature fit on synthetic injected spectra.

usage: known_answer.py TOOL ORIG_CSV TABLE SPECDATA RECORD OUT_DIR
Runs the tool once with injected = orig to get the expected columns, then writes injected = orig + expected
(and with one feature scaled by 0.8) and runs the tool on each.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

tool, orig_csv, table, specdata, record, out = sys.argv[1:7]
out = Path(out)
py = [sys.executable, "-E", "-s", tool]


def run(inj: Path, name: str) -> int:
    """Run the tool on one injected spectrum, print its output and return its exit code."""
    r = subprocess.run(
        [*py, orig_csv, str(inj), table, specdata, record, str(out / f"{name}.csv")], capture_output=True, text=True
    )
    print(f"--- {name} (exit {r.returncode})\n{r.stdout}{r.stderr}")
    return r.returncode


run(Path(orig_csv), "zero")
exp = pd.read_csv(out / "zero.csv")
orig = pd.read_csv(orig_csv)
for name, scale in (
    ("perfect", {}),
    ("f430_x0.8", {"expected_feature_4.30um": 0.8}),
    ("f405_x0.8", {"expected_feature_4.05um": 0.8}),
):
    change = exp["expected_ppm"].to_numpy().copy()
    for col, s in scale.items():
        change += (s - 1.0) * exp[col].to_numpy()
    inj = orig.copy()
    inj["rp/rs"] = np.sqrt(orig["rp/rs"] ** 2 + change * 1e-6)
    path = out / f"inj_{name}.csv"
    inj.to_csv(path, index=False)
    run(path, name)
