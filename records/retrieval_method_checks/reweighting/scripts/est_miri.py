"""Write estimated corrected MIRI spectra, for combined.py --data, until the rebuilt ones exist.

    python est_miri.py LOG OUT      writes OUT/<planet>/MIRI.csv

Depth = the survey's, minus the sky bias of LOG (five3.py's table, read at the bin centre). The 6.75-7.00 um bin takes
the depth and error measured with only the flagged row masked. The error gains 15 % of the sky correction.
"""
import sys
from pathlib import Path

import numpy as np

from sky_shift import LABEL, read_bias

SPECTRA = Path(__file__).resolve().parents[3] / "sulfur_survey_paper/data/inhouse_reductions"
# ppm: depth and error of the 6.75-7.00 um bin (notes.md "MIRI neighbour rows of the static-flag rule")
ONE_ROW = {"hd209458b": (14352, 52), "wasp107b": (20531, 61), "hatp12b": (18472, 125), "wasp39b": (21320, 142), "wasp80b": (29502, 82)}
SCALE_ERROR = 0.15

for key, label in LABEL.items():
    f = SPECTRA / f"{label}_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100.csv"
    t = np.loadtxt(f, delimiter=",", skiprows=1)
    wl, rp = t[:, 1], t[:, 4]
    depth, err = rp**2, rp * (t[:, 5] + t[:, 6])
    k = np.flatnonzero(np.isclose(t[:, 2], 6.75))[0]
    old = depth[k] * 1e6
    depth[k], err[k] = (v * 1e-6 for v in ONE_ROW[key])
    bias = np.interp(wl, *read_bias(sys.argv[1], label))
    depth, err = depth - bias, np.hypot(err, SCALE_ERROR * bias)
    out = Path(sys.argv[2]) / key
    out.mkdir(parents=True, exist_ok=True)
    e = err / (2 * np.sqrt(depth))
    np.savetxt(out / "MIRI.csv", np.column_stack([t[:, 0], wl, t[:, 2], t[:, 3], np.sqrt(depth), e, e]), delimiter=",",
               header=",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih", comments="")
    print(f"{key}: 6.75-7.00 um was {old:.0f} ppm; sky correction {-bias.max() * 1e6:.0f} to {-bias.min() * 1e6:.0f} ppm")
