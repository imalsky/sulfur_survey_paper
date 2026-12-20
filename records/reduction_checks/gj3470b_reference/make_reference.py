"""Write the pass-bar references of GJ 3470b's two NIRCam visits from Beatty et al. 2024, Tables 3 and 4.

The machine-readable tables give bin edges (um), depth and its error (ppm). The pass bar reads rp/rs and its
errors and removes a weighted offset, so Table 3's applied -163 ppm offset does not enter the comparison.

usage: make_reference.py RAW_DIR OUT_DIR
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

TABLES = {"F322W2": "apjlad55e9t3_mrt.txt", "F444W": "apjlad55e9t4_mrt.txt"}


def read_mrt(path: Path) -> np.ndarray:
    """Rows of (lower um, upper um, depth ppm, error ppm): every line after the last dashed separator."""
    lines = path.read_text().splitlines()
    last_rule = max(i for i, line in enumerate(lines) if line.startswith("-----"))
    rows = np.array([[float(v) for v in line.split()] for line in lines[last_rule + 1 :] if line.strip()])
    if rows.ndim != 2 or rows.shape[1] != 4:
        raise ValueError(f"{path}: expected four columns per row, got shape {rows.shape}")
    return rows


def main() -> None:
    """Write one reference CSV per filter into OUT_DIR."""
    raw, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for band, name in TABLES.items():
        lo, hi, depth_ppm, err_ppm = read_mrt(raw / name).T
        depth, err = depth_ppm * 1e-6, err_ppm * 1e-6
        if np.any(depth <= 0) or np.any(err <= 0):
            raise ValueError(f"{name}: non-positive depth or error")
        rp = np.sqrt(depth)
        rp_err = err / (2 * rp)
        pd.DataFrame(
            {
                "wave": 0.5 * (lo + hi),
                "wave_low": lo,
                "wave_hig": hi,
                "rp/rs": rp,
                "rp/rs_err_low": rp_err,
                "rp/rs_err_hih": rp_err,
            }
        ).to_csv(out / f"{band}_R100.csv")
        print(f"{band}: {len(lo)} bins, {lo.min():.3f}-{hi.max():.3f} um")


if __name__ == "__main__":
    main()
