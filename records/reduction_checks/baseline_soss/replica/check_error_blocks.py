"""Predict the per-block flux-error ratio from the segment mean flux, to test the median-rate explanation.

usage: python -I check_error_blocks.py REFERENCE

If the Poisson variance of each integration scales with the mean rate of its file (stcal compute_median_rates),
the error ratio ours/record in a block is about sqrt(mean flux of our segment / mean flux of the record's segment),
read noise diluting it. Uses the record's order 1 white flux (sum over columns) as the rate proxy.
"""

import argparse
import sys

import numpy as np
from astropy.io import fits

OURS = ((0, 86), (86, 170), (170, 254))
RECORD = ((0, 94), (94, 188), (188, 254))
BLOCKS = ((0, 86), (86, 94), (94, 170), (170, 188), (188, 254))


def seg_mean(white: np.ndarray, segs: tuple[tuple[int, int], ...], i: int) -> float:
    """Return the mean white flux of the segment containing integration i."""
    lo, hi = next(s for s in segs if s[0] <= i < s[1])
    return float(np.mean(white[lo:hi]))


def main() -> None:
    """Print the predicted ratio - 1 per block."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference")
    args = parser.parse_args()
    with fits.open(args.reference) as h:
        white = np.nansum(np.asarray(h["Flux O1"].data, dtype=float), axis=1)
    for lo, hi in BLOCKS:
        pred = np.sqrt(seg_mean(white, OURS, lo) / seg_mean(white, RECORD, lo)) - 1
        sys.stdout.write(f"integrations {lo}-{hi - 1}: predicted error ratio - 1 = {pred:+.2e}\n")


if __name__ == "__main__":
    main()
