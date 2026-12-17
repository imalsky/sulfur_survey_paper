"""Test which baseline_ints made the record's first-pass lcestimate, by remaking it from a Stage 2 product.

usage: python -I test_baseline_lcestimate.py STAGE2_DIR RECORD_LCESTIMATE [--baselines 95,-52 50,-50]

exoTEDRF 2.0.0 TracingStep (stage2.py lines 1384-1400) makes the estimate as: the nansum of the deep-frame-free cube
over rows 20:60 and columns 1500:1550 per integration, divided by its nanmedian over the baseline integrations, then
median-filtered over int(0.02 * nint) integrations. The baseline integrations come from utils.format_out_frames: for
[a, -b] the integrations before a and the last b. Remakes it from the *badpixstep.fits files in STAGE2_DIR (the
cube TracingStep receives) for each candidate baseline and reports the ratio to the record's file: a wrong baseline
shows as a constant offset of the mean ratio from 1, beyond its scatter / sqrt(n).
"""

import argparse
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

ROWS, COLS = slice(20, 60), slice(1500, 1550)
SMOOTH_FRACTION = 0.02


def baseline(a: int, b: int, nint: int) -> np.ndarray:
    """Return the integration indices exoTEDRF uses for baseline_ints [a, b] (b negative)."""
    return np.concatenate([np.arange(a), np.arange(nint + b, nint)])


def main() -> None:
    """Remake the estimate for each baseline and print the ratio statistics."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage2", type=Path)
    parser.add_argument("record", type=Path)
    parser.add_argument("--baselines", nargs="+", default=["95,-52", "50,-50"])
    args = parser.parse_args()
    files = sorted(args.stage2.glob("*-seg00?_*badpixstep.fits"))
    postage = []
    for f in files:
        with fits.open(f, memmap=True) as h:
            postage.append(np.nansum(np.asarray(h["SCI"].data[:, ROWS, COLS], dtype=float), axis=(1, 2)))
    ts = np.concatenate(postage)
    ref = np.load(args.record)
    out = [f"stage2 files {[f.name for f in files]}; {ts.size} integrations; record estimate {ref.size} points"]
    for spec in args.baselines:
        a, b = (int(x) for x in spec.split(","))
        lc = median_filter(ts / np.nanmedian(ts[baseline(a, b, ts.size)]), int(SMOOTH_FRACTION * ts.size))
        r = ref / lc
        out.append(f"baseline [{a}, {b}]: record / remade mean - 1 = {np.mean(r) - 1:+.3e}, std {np.std(r):.2e}, "
                   f"std/sqrt(n) {np.std(r) / np.sqrt(r.size):.1e}, median - 1 = {np.median(r) - 1:+.3e}")  # fmt: skip
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
