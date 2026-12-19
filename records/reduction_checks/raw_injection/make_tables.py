"""Write the injection inputs: depth-change tables and the limb-darkening table of one Stage 4 run.

usage:
  make_tables.py OUT_DIR MODE S4_LCDATA_H5 [S4_LCDATA_H5 ...]

MODE is G395, F322W2, MIRI_LRS or SOSS (TABLES). Writes OUT_DIR/flat_200ppm.csv, flat_1000ppm.csv, flat_1pct.csv,
structured.csv (a level, a slope and two or three Gaussian features; one column feature_<centre>um per feature
holds that feature alone, for compare_injection.py) and ld_quad.csv (the Stage 4 ExoTiC-LD quadratic coefficients
of each bin, the ones Stage 5 holds fixed; with several LCData files, as SOSS's two orders, their bins are merged
by wavelength and must not overlap).
"""

import csv
import itertools
import sys
from pathlib import Path

import h5py
import numpy as np

WAVE_STEP_UM = 0.001
FLAT_SMALL_PPM = 200.0
FLAT_MID_PPM = 1000.0
FLAT_LARGE_PPM = 10000.0  # the 1 % proof
SLOPE_PPM_PER_UM = 50.0
# Per mode: table span (um, covering every injected column), structured level (ppm), slope pivot (um, the blue end
# of the fitted band, so the change rises with wavelength) and features (centre um, amplitude ppm, Gaussian sigma
# um). G395 is the first test's. The new modes add a level of 200 ppm so one run tests offset, slope and features;
# each feature sits inside a fitted band, with sigma of one and two R=100 bins at its centre (MIRI: one and two of
# its 0.25 um bins).
TABLES = {
    "G395": ((2.70, 5.30), 0.0, 2.70, ((4.05, 75.0, 0.04), (4.30, 150.0, 0.08))),
    "F322W2": ((2.30, 4.10), 200.0, 2.45, ((2.85, 75.0, 0.0285), (3.45, 150.0, 0.069))),
    "MIRI_LRS": ((4.50, 12.50), 200.0, 5.00, ((6.50, 75.0, 0.25), (8.50, 150.0, 0.50))),
    "SOSS": ((0.50, 3.00), 200.0, 0.63, ((0.74, 150.0, 0.0148), (1.40, 75.0, 0.014), (2.00, 150.0, 0.04))),
}


def _write(path: Path, header: list[str], rows: list[list[float]]) -> None:
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def main() -> None:
    """Write the five tables."""
    if len(sys.argv) < 4 or sys.argv[2] not in TABLES:
        raise SystemExit(__doc__)
    out, mode, lcdata = Path(sys.argv[1]), sys.argv[2], [Path(p) for p in sys.argv[3:]]
    (lo_um, hi_um), level, pivot, feats = TABLES[mode]
    out.mkdir(parents=True, exist_ok=True)
    wave = np.round(np.arange(lo_um, hi_um + WAVE_STEP_UM / 2, WAVE_STEP_UM), 6)
    features = {
        f"feature_{centre:.2f}um": amp * np.exp(-0.5 * ((wave - centre) / sigma) ** 2) for centre, amp, sigma in feats
    }
    structured = level + SLOPE_PPM_PER_UM * (wave - pivot) + sum(features.values())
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
    rows = []
    for path in lcdata:
        with h5py.File(path, "r") as f:
            lo, hi, u = f["wave_low"][:], f["wave_hi"][:], f["exotic-ld_quad"][:]
        rows += [[float(a), float(b), float(c[0]), float(c[1])] for a, b, c in zip(lo, hi, u, strict=True)]
    rows.sort()
    if any(b[0] < a[1] for a, b in itertools.pairwise(rows)):
        raise ValueError(f"the limb-darkening bins of {lcdata} overlap; give files of disjoint bins")
    _write(out / "ld_quad.csv", ["wave_lo_um", "wave_hi_um", "u1", "u2"], rows)


if __name__ == "__main__":
    main()
