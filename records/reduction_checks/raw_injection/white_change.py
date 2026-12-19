"""Compare the white-light depth change of an injected run with the injected table, and the two fitted orbits.

usage: white_change.py ORIG_ORBIT_JSON INJ_ORBIT_JSON DET DEPTH_TABLE_CSV SPECDATA_H5 STAGE3_RECORD LO_UM HI_UM
       [MASKED_WAVELENGTHS_JSON]

The expected change is the depth table at each column's wavelength, weighted by the column's median stellar flux
over the unmasked columns in LO_UM to HI_UM (the white-light band of the driver's science grid), as
compare_injection.py weights a bin (MASKED_WAVELENGTHS_JSON as there).
"""

import json
import pathlib
import sys

import numpy as np
import pandas as pd
from compare_injection import PPM, column_weights


def main() -> None:
    """Print the white-light depth change against the expected one, and the orbit change."""
    if len(sys.argv) not in (9, 10):
        raise SystemExit(__doc__)
    ranges = np.asarray(json.loads(sys.argv[9]) if len(sys.argv) == 10 else [], dtype=np.float64).reshape(-1, 2)
    orig, inj = (json.loads(pathlib.Path(p).read_text())["detectors"][sys.argv[3]] for p in sys.argv[1:3])
    table = pd.read_csv(sys.argv[4])
    lo, hi = np.array([float(sys.argv[7])]), np.array([float(sys.argv[8])])
    wave, weight = column_weights(pathlib.Path(sys.argv[5]), pathlib.Path(sys.argv[6]), lo, hi, ranges)
    expected = np.sum(weight * np.interp(wave, table["wave_um"], table["delta_depth_ppm"])) / weight.sum()
    got = (inj["rp"] ** 2 - orig["rp"] ** 2) * PPM
    print(f"{sys.argv[3]}: white-light depth {orig['rp'] ** 2 * PPM:.1f} to {inj['rp'] ** 2 * PPM:.1f} ppm, change "
          f"{got:+.1f} ppm; expected {expected:+.1f} ppm over {lo[0]}-{hi[0]} um; recovered over expected "
          f"{got / expected:.4f}")
    for k in ("a_rs", "inc", "t0_bmjd"):
        print(f"{k}: {orig[k]:.6f} to {inj[k]:.6f} (change {inj[k] - orig[k]:+.6f})")


if __name__ == "__main__":
    main()
