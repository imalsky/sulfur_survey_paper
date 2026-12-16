"""Write pass-bar reference tables from a published BOWIE-ALIGN transmission spectrum.

usage: make_reference.py OUT_DIR WIDTH DEPTH_UNIT TABLE [TABLE ...]

WIDTH says what the table's second column is: `half` or `full` bin width (um). DEPTH_UNIT is `fraction` or `ppm`.
Each table holds bin centre (um), width, transit depth and one or two depth errors. The rows are split at the
detector gap and written as G395H_NRS1_R100.csv and G395H_NRS2_R100.csv, in the columns compare.py reads
(Rp/R* and its errors). The script refuses a table whose bins do not touch, since that means WIDTH is wrong.
"""

import pathlib
import sys

import numpy as np
import pandas as pd

PPM = 1e-6
EDGE_TOLERANCE_UM = 2e-6  # published centres and widths are rounded to 1e-6 um
DETECTOR_GAP_UM = 0.05  # bins on one detector touch; NRS1 and NRS2 are 0.1 um apart

out, width_kind, unit = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
if width_kind not in ("half", "full") or unit not in ("fraction", "ppm"):
    sys.exit(f"WIDTH must be half or full and DEPTH_UNIT fraction or ppm, not {width_kind!r} and {unit!r}")
rows = np.vstack([np.loadtxt(f) for f in sys.argv[4:]])
rows = rows[np.argsort(rows[:, 0])]
centre, half = rows[:, 0], rows[:, 1] * (1.0 if width_kind == "half" else 0.5)
scale = PPM if unit == "ppm" else 1.0
depth, err_lo, err_hi = rows[:, 2] * scale, rows[:, 3] * scale, rows[:, -1] * scale
low, high = centre - half, centre + half
gap = low[1:] - high[:-1]
first_nrs2 = int(np.argmax(gap)) + 1
touching = np.delete(gap, first_nrs2 - 1)
if gap[first_nrs2 - 1] < DETECTOR_GAP_UM or np.abs(touching).max() > EDGE_TOLERANCE_UM:
    sys.exit(f"bins do not touch (largest mismatch {np.abs(touching).max():.2e} um): check WIDTH={width_kind}")
radius = np.sqrt(depth)
table = pd.DataFrame(
    {
        "wave": centre,
        "wave_low": low,
        "wave_hig": high,
        "rp/rs": radius,
        "rp/rs_err_low": err_lo / (2 * radius),
        "rp/rs_err_hih": err_hi / (2 * radius),
    }
)
for det, part in (("NRS1", table.iloc[:first_nrs2]), ("NRS2", table.iloc[first_nrs2:])):
    part.reset_index(drop=True).to_csv(out / f"G395H_{det}_R100.csv", float_format="%.10g")
    print(
        f"{det}: {len(part)} bins, {part['wave_low'].min():.4f}-{part['wave_hig'].max():.4f} um, "
        f"median depth error {np.median(2 * part['rp/rs'] * part['rp/rs_err_low']) / PPM:.0f} ppm"
    )
