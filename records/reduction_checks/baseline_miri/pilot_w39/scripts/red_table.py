"""Tabulate the 10-12 um depths of every Stage 5 run of the pilot beside the record's three spectra.

usage: red_table.py LABEL=STAGE5_DIR [LABEL=STAGE5_DIR ...]

One row per run: the depths (ppm) of the eight 0.25 um bins from 10.0 to 12.0 um, their error-weighted mean
(weights from the record's Eureka! errors) and that mean minus the run's own 9-10 um weighted mean (the size of
the drop past 10 um). The record's Eureka!, SPARTA and Tiberius spectra are printed the same way first.
"""

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # python -I drops the script folder
from compare_fit import NCHAN, depths, spectrum

RED = slice(20, 28)  # bins 10.0-12.0 um
NEAR = slice(16, 20)  # bins 9.0-10.0 um
FIRST_UM, WIDTH_UM = 5.125, 0.25  # centre of the first bin, bin width


def on_grid(name: str) -> np.ndarray:
    """Return one published spectrum on the 28 bins (NaN where it has no bin, e.g. Tiberius past 11.5 um)."""
    w, d, _ = spectrum(name)
    out = np.full(NCHAN, np.nan)
    out[np.rint((w - FIRST_UM) / WIDTH_UM).astype(int)] = d
    return out


def row(label: str, d: np.ndarray, w: np.ndarray) -> str:
    """Return one table row: red depths, their weighted mean and the drop from 9-10 um."""
    red = np.ma.masked_invalid(d[RED])
    mean_red = np.ma.average(red, weights=w[RED])
    mean_near = np.ma.average(np.ma.masked_invalid(d[NEAR]), weights=w[NEAR])
    cells = " ".join("     --" if np.ma.is_masked(v) else f"{v:7.0f}" for v in red)
    return f"{label:16s} {cells}  mean {mean_red:7.0f}  minus 9-10 um {mean_red - mean_near:+6.0f}"


def main() -> None:
    """Print the table."""
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    w = 1 / spectrum("Eureka!")[2] ** 2
    print("bins (um)        " + " ".join(f"{10.125 + 0.25 * i:7.3f}" for i in range(8)))  # noqa: T201
    for name in ("Eureka!", "SPARTA", "Tiberius"):
        print(row(f"record {name}", on_grid(name), w))  # noqa: T201
    for arg in sys.argv[1:]:
        label, folder = arg.split("=", 1)
        print(row(label, depths(pathlib.Path(folder)), w))  # noqa: T201


if __name__ == "__main__":
    main()
