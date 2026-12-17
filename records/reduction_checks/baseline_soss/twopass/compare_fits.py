"""Compare the least-squares depths of two fit tables written by fit_lightcurves.py.

usage: python -I compare_fits.py OURS.csv REFERENCE.csv [--names OURS_NAME,REF_NAME]

Per order: the white depths and their difference, and over the bins (matched by order and wavelength, which must be
identical) the median, median absolute and largest absolute depth difference in ppm and in units of OURS's error
(the earlier replica log divided by the reference's error, so its error ratios differ in the third digit), with the
wavelength of the worst bin.
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np


def read(path: Path) -> list[dict[str, str]]:
    """Return the rows of a fit table."""
    with path.open() as f:
        return list(csv.DictReader(f))


def main() -> None:
    """Print one block per order."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ours", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--names", default="ours,reference")
    args = parser.parse_args()
    n_o, n_r = args.names.split(",")
    ours, ref = read(args.ours), read(args.reference)
    for order in ("1", "2"):
        wo = next(r for r in ours if r["kind"] == "white" and r["order"] == order)
        wr = next(r for r in ref if r["kind"] == "white" and r["order"] == order)
        do, dr = float(wo["depth_ppm"]), float(wr["depth_ppm"])
        bo = [r for r in ours if r["kind"] != "white" and r["order"] == order]
        br = [r for r in ref if r["kind"] != "white" and r["order"] == order]
        wave_o = np.array([float(r["wave_um"]) for r in bo])
        if len(bo) != len(br) or not np.array_equal(wave_o, [float(r["wave_um"]) for r in br]):
            raise SystemExit(f"order {order}: bin grids differ ({len(bo)} vs {len(br)} bins)")
        d = np.array([float(a["depth_ppm"]) - float(b["depth_ppm"]) for a, b in zip(bo, br, strict=True)])
        e = d / np.array([float(a["err_ppm"]) for a in bo])
        worst = int(np.argmax(np.abs(d)))
        sys.stdout.write(f"order {order} white depth {n_o} {do:.1f}, {n_r} {dr:.1f}, diff {do - dr:.1f} ppm "
                         f"(err {float(wo['err_ppm']):.1f})\n   bins, {n_o} minus {n_r} ({len(d)}): median "
                         f"{np.median(d):.1f}, median|.| {np.median(np.abs(d)):.1f}, max|.| {np.abs(d).max():.1f} ppm; "
                         f"in errors median|.| {np.median(np.abs(e)):.3f} max|.| {np.abs(e).max():.3f}; worst bin "
                         f"wave {wave_o[worst]:.3f} um\n")  # fmt: skip


if __name__ == "__main__":
    main()
