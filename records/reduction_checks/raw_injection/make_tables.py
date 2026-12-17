"""Write the injection inputs: depth-change tables and the limb-darkening table of one Stage 4 run.

usage:
  make_tables.py OUT_DIR S4_LCDATA_H5

Writes OUT_DIR/flat_200ppm.csv, flat_1000ppm.csv, flat_1pct.csv, structured.csv (slope plus two Gaussian
features; one column feature_<centre>um per feature holds that feature alone, for compare_injection.py) and
ld_quad.csv (the Stage 4 ExoTiC-LD quadratic coefficients of each bin, the ones Stage 5 holds fixed).
"""

import csv
import sys
from pathlib import Path

import h5py
import numpy as np

WAVE_LO_UM, WAVE_HI_UM, WAVE_STEP_UM = 2.70, 5.30, 0.001  # covers G395M and both G395H detectors
FLAT_SMALL_PPM = 200.0
FLAT_MID_PPM = 1000.0
FLAT_LARGE_PPM = 10000.0  # the 1 % proof
SLOPE_PPM_PER_UM = 50.0
SLOPE_PIVOT_UM = 2.70  # the slope is zero here, so the structured change is positive at every wavelength
# (centre um, amplitude ppm, Gaussian sigma um). The widths are this test's choice: about one and two R=100 bins
# of FWHM at 4.05 um and 4.3 um.
FEATURES = ((4.05, 75.0, 0.04), (4.30, 150.0, 0.08))


def _write(path: Path, header: list[str], rows: list[list[float]]) -> None:
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def main() -> None:
    """Write the five tables."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    out, lcdata = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    wave = np.round(np.arange(WAVE_LO_UM, WAVE_HI_UM + WAVE_STEP_UM / 2, WAVE_STEP_UM), 6)
    features = {
        f"feature_{centre:.2f}um": amp * np.exp(-0.5 * ((wave - centre) / sigma) ** 2)
        for centre, amp, sigma in FEATURES
    }
    structured = SLOPE_PPM_PER_UM * (wave - SLOPE_PIVOT_UM) + sum(features.values())
    for name, depth in (
        ("flat_200ppm", np.full_like(wave, FLAT_SMALL_PPM)),
        ("flat_1000ppm", np.full_like(wave, FLAT_MID_PPM)),
        ("flat_1pct", np.full_like(wave, FLAT_LARGE_PPM)),
    ):
        _write(
            out / f"{name}.csv",
            ["wave_um", "delta_depth_ppm"],
            [[w, round(d, 6)] for w, d in zip(wave, depth, strict=True)],
        )
    _write(
        out / "structured.csv",
        ["wave_um", "delta_depth_ppm", *features],
        [[w, *(round(c[i], 6) for c in (structured, *features.values()))] for i, w in enumerate(wave)],
    )
    with h5py.File(lcdata, "r") as f:
        lo, hi, u = f["wave_low"][:], f["wave_hi"][:], f["exotic-ld_quad"][:]
    _write(
        out / "ld_quad.csv",
        ["wave_lo_um", "wave_hi_um", "u1", "u2"],
        [[float(a), float(b), float(c[0]), float(c[1])] for a, b, c in zip(lo, hi, u, strict=True)],
    )


if __name__ == "__main__":
    main()
