"""Change of each refitted visit: its science spectrum, and the comparison's offset, slope and orbit.

Usage: ld_change.py REDUCTIONS_DIR TARGET [TARGET ...]. "Old" is the visit's newest superseded_<time> folder.
"""

import glob
import json
import sys

import numpy as np
import pandas as pd

PPM = 1e6
root = sys.argv[1]
print(
    "visit det | science spectrum new - old: mean ppm, slope ppm/um, rms about line ppm | "
    "against published, old -> new: offset ppm, slope ppm/um (unscaled err)"
)
for target in sys.argv[2:]:
    old_dir = sorted(glob.glob(f"{root}/{target}/superseded_*"))[-1]
    new_rec = json.load(open(f"{root}/{target}/compare.json"))
    old_rec = json.load(open(f"{old_dir}/compare.json"))
    for path in sorted(glob.glob(f"{root}/{target}/spectrum/*_R100.csv")):
        name = path.split("/")[-1]
        det = name.split("_")[1].lower()
        new, old = pd.read_csv(path), pd.read_csv(f"{old_dir}/spectrum/{name}")
        assert np.allclose(new["wave"], old["wave"]), (target, det)
        d = (new["rp/rs"].to_numpy() ** 2 - old["rp/rs"].to_numpy() ** 2) * PPM
        x = new["wave"].to_numpy() - new["wave"].mean()
        coef = np.polyfit(x, d, 1)
        rms = float(np.std(d - np.polyval(coef, x)))
        go, gn = old_rec["groups"][det], new_rec["groups"][det]
        print(
            f"{target:10s} {det} | {d.mean():+7.1f} {coef[0]:+7.1f} {rms:5.1f} | offset {go['offset_ppm']:+6.1f} -> "
            f"{gn['offset_ppm']:+6.1f}, slope {go['slope_ppm_per_um']:+6.1f} -> {gn['slope_ppm_per_um']:+6.1f} "
            f"({gn['slope_err_ppm_per_um']:.1f}); orbit a/R* {old_rec['orbit'][det]['a_rs']:.3f} -> "
            f"{new_rec['orbit'][det]['a_rs']:.3f}, inc {old_rec['orbit'][det]['inc']:.2f} -> "
            f"{new_rec['orbit'][det]['inc']:.2f}"
        )
