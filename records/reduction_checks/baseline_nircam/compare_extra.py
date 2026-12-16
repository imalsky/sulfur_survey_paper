"""Compare what compare_lc.py leaves out of two Eureka! Stage 4 files and logs of one visit.

usage: compare_extra.py OURS_LCDATA.h5 PUBLISHED_LCDATA.h5 OURS.log PUBLISHED.log

Prints, for every array that both light-curve files hold and compare_lc.py does not compare (masks, drift and
centroid, limb-darkening coefficients): whether it is identical and its largest absolute difference. Then the
arrays only one file holds, and the "Stage 4 MAD" and per-channel "MAD" lines of the two logs.
"""

import pathlib
import re
import sys

import h5py
import numpy as np

SKIP = ("data", "err", "time", "wave_low", "wave_hi", "flux_white", "err_white", "mask_white")


def mads(path: str) -> tuple[float, list[float]]:
    """Return the Stage 4 MAD of the log and its per-channel MADs, in ppm."""
    text = pathlib.Path(path).read_text()
    total = float(re.search(r"Stage 4 MAD = ([\d.]+) ppm", text).group(1))
    return total, [float(m) for m in re.findall(r"^\s+MAD = ([\d.]+) ppm", text, flags=re.MULTILINE)]


def main() -> None:
    """Print the comparison named on the command line."""
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
        for key in sorted((set(a) & set(b)) - set(SKIP)):
            x, y = a[key][()], b[key][()]
            same = x.shape == y.shape
            diff = np.max(np.abs(x.astype(float) - y.astype(float))) if same else np.nan
            sys.stdout.write(f"{key}: shape {x.shape} vs {y.shape}, identical {same and np.array_equal(x, y)}, ")
            sys.stdout.write(f"largest |difference| {diff:.3e}\n")
        sys.stdout.write(
            f"only in ours: {sorted(set(a) - set(b))}; only in the published file: {sorted(set(b) - set(a))}\n"
        )
    (total_a, per_a), (total_b, per_b) = mads(sys.argv[3]), mads(sys.argv[4])
    sys.stdout.write(f"Stage 4 MAD: ours {total_a} ppm, published {total_b} ppm\n")
    if len(per_a) == len(per_b):
        largest = np.max(np.abs(np.subtract(per_a, per_b)))
        sys.stdout.write(f"per-channel MAD ({len(per_a)} channels): largest |difference| {largest:.3g} ppm\n")
    else:
        sys.stdout.write(f"per-channel MAD: {len(per_a)} lines in ours, {len(per_b)} in the published log\n")


if __name__ == "__main__":
    main()
