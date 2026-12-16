"""Print the fitted depth of the bins that hold given wavelengths, for one reduction of a visit.

usage: one_bin.py PLANET_DIR DET GRID WAVE_UM [WAVE_UM ...]
Reads DET/bins_GRID.txt and the emcee fitparams table of each channel under DET/Stage5_GRID.
"""

import pathlib
import sys

import numpy as np
import pandas as pd

top, det, grid = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
waves = [float(w) for w in sys.argv[4:]]
PPM = 1e6
lo, hi = np.loadtxt(top / det / f"bins_{grid}.txt", unpack=True)[:2]
stage5 = top / det / f"Stage5_{grid}"
for w in waves:
    ch = int(np.flatnonzero((lo <= w) & (w < hi))[0])
    f = sorted(stage5.rglob(f"S5_emcee_fitparams_ch{ch:03d}.csv"))
    if len(f) != 1:
        raise SystemExit(f"channel {ch}: {len(f)} fit tables under {stage5}, expected 1")
    t = pd.read_csv(f[0], index_col=0, sep=None, engine="python")
    row = t.loc[[i for i in t.index if str(i).startswith("rp")][0]]
    rp = float(row["50th"])
    err = 0.5 * (float(row["+1sigma"]) + abs(float(row["-1sigma"])))
    print(f"{grid} ch {ch}: {lo[ch]:.4f}-{hi[ch]:.4f} um  depth {rp**2 * PPM:.0f} +- {2 * rp * err * PPM:.0f} ppm")
