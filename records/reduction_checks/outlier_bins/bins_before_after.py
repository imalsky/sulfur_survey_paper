"""Compare the spectra of two reductions of one visit, bin by bin, and each with its pass-bar record.

usage: bins_before_after.py OLD_PLANET_DIR NEW_PLANET_DIR [N_WORST]
Each folder holds compare.json (the comparison on the published bins) and spectrum/*.csv (the science bins).
"""

import json
import pathlib
import sys

import numpy as np
import pandas as pd

old_dir, new_dir = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
n_worst = int(sys.argv[3]) if len(sys.argv) > 3 else 4
PPM = 1e6


def science(folder):
    """Read each science-bin csv of a planet folder as wavelength edges, depth (ppm) and depth error (ppm)."""
    out = {}
    for f in sorted((folder / "spectrum").glob("*.csv")):
        t = pd.read_csv(f)
        rp = t["rp/rs"].to_numpy()
        err = 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy())
        out[f.stem] = (t["wave_low"].to_numpy(), t["wave_hig"].to_numpy(), rp**2 * PPM, 2.0 * rp * err * PPM)
    return out


for label, folder in (("old", old_dir), ("new", new_dir)):
    c = json.loads((folder / "compare.json").read_text())
    for det, g in c["groups"].items():
        print(
            f"{label} {det}: pass {all(g['checks'].values())}, "
            f"median |resid| {g['median_abs_resid_sigma']:.3f} sigma, "
            f"beyond 2 sigma {g['fraction_beyond_2sigma']:.3f}, "
            f"error ratio {g['median_error_ratio_ours_over_published']:.3f}, "
            f"offset {g['offset_ppm']:+.1f} ppm, "
            f"median error multiplier of the bins {g.get('median_scatter_mult', float('nan')):.3f}"
        )
old, new = science(old_dir), science(new_dir)
for name in sorted(set(old) & set(new)):
    lo0, hi0, d0, e0 = old[name]
    lo1, hi1, d1, e1 = new[name]
    if len(d0) != len(d1) or not np.allclose(lo0, lo1, atol=1e-4):
        print(f"{name}: bins differ ({len(d0)} old, {len(d1)} new); not compared")
        continue
    diff, sig = d1 - d0, (d1 - d0) / e1
    print(
        f"{name} (science bins, new minus old): median |change| {np.median(np.abs(diff)):.1f} ppm, "
        f"mean {diff.mean():+.1f} ppm, "
        f"bins moved by more than 1 new error: {int(np.sum(np.abs(sig) > 1))} of {len(diff)}, "
        f"median error ratio new/old {np.median(e1 / e0):.3f}"
    )
    for k in np.argsort(-np.abs(sig))[:n_worst]:
        print(f"    {lo1[k]:.4f}-{hi1[k]:.4f} um: {d0[k]:.0f} -> {d1[k]:.0f} +- {e1[k]:.0f} ppm ({sig[k]:+.1f} sigma)")
