"""Pass bar on a wavelength subset of a compared spectrum (spectra/<name>.csv), with its own offset.

usage: subset_bar.py NAME WMIN_UM WMAX_UM
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

name, wmin, wmax = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
t = pd.read_csv(HERE / "spectra" / f"{name}.csv")
w = 0.5 * (t.wave_low + t.wave_hig)
t = t[(w >= wmin) & (w <= wmax)]
sig = np.hypot(t.err_ppm_ours, t.err_ppm_published).to_numpy()
d = (t.depth_ppm_ours - t.depth_ppm_published).to_numpy()
off = float(np.sum(d / sig**2) / np.sum(1 / sig**2))
z = (d - off) / sig
res = {
    "name": name,
    "wave_range_um": [wmin, wmax],
    "n_bins": int(len(t)),
    "offset_ppm": off,
    "median_abs_z": float(np.median(np.abs(z))),
    "fraction_beyond_2sigma": float(np.mean(np.abs(z) > 2)),
    "median_error_ratio_ours_over_published": float(np.median(t.err_ppm_ours / t.err_ppm_published)),
}
res["pass"] = bool(
    res["median_abs_z"] < 0.5
    and res["fraction_beyond_2sigma"] < 0.05
    and 0.7 <= res["median_error_ratio_ours_over_published"] <= 1.4
)
(HERE / "results" / f"{name}_subset_{wmin}_{wmax}.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res))
