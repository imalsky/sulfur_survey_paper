"""Compare seed repeats of one visit's spectrum with its first fit, bin by bin.

Usage: seed_scatter.py FIRST.csv REPEAT.csv [REPEAT.csv ...]

Each file is a science spectrum of the driver (`compare.write_science`: wave, rp/rs and its two errors). Prints,
per repeat, the difference of the transit depth from the first fit in ppm and in units of the first fit's bin
error, and the ratio of the two fits' bin errors.
"""

import sys

import numpy as np
import pandas as pd


def depth_ppm(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return wavelength (um), transit depth (ppm) and its mean 1-sigma error (ppm) of one spectrum file."""
    t = pd.read_csv(path)
    rp = t["rp/rs"].to_numpy()
    err = 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy())
    return t["wave"].to_numpy(), 1e6 * rp**2, 1e6 * 2.0 * rp * err


def main() -> None:
    """Print the scatter of each repeat about the first fit."""
    wave, first, err = depth_ppm(sys.argv[1])
    for path in sys.argv[2:]:
        w, d, e = depth_ppm(path)
        if not np.array_equal(w, wave):
            raise ValueError(f"{path}: its bins are not those of {sys.argv[1]}")
        z = (d - first) / err
        print(path)
        print(
            f"  bins {len(z)}; depth difference: mean {np.mean(d - first):+.2f} ppm, "
            f"standard deviation {np.std(d - first, ddof=1):.2f} ppm, largest {np.max(np.abs(d - first)):.2f} ppm"
        )
        print(
            f"  in bin errors: mean {np.mean(z):+.3f}, standard deviation {np.std(z, ddof=1):.3f}, "
            f"largest {np.max(np.abs(z)):.3f}; median bin error {np.median(err):.1f} ppm"
        )
        print(
            f"  bin error, repeat over first: median {np.median(e / err):.4f}, "
            f"range {np.min(e / err):.4f} to {np.max(e / err):.4f}"
        )


if __name__ == "__main__":
    main()
