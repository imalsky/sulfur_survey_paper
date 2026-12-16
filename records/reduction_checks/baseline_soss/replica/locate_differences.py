"""Locate the Stage 3 flux and error differences between our replica and the record against the segment splits.

usage: python -I locate_differences.py OURS REFERENCE

Our segments start at integrations 0, 86, 170 and the record's at 0, 94, 188 (0-based, from the uncal headers and
the record's pixel-flag shapes). Reports, per order, the share of the summed squared flux difference that lies within
NEAR integrations of the last integration of any segment (either split), the median and largest fractional flux
difference there and elsewhere, and the median error ratio ours/record in each run of integrations where both
splits are constant.
"""

import argparse
import itertools
import sys

import numpy as np
from astropy.io import fits

OUR_STARTS = (0, 86, 170)
RECORD_STARTS = (0, 94, 188)
N_INTS = 254
NEAR = 2


def main() -> None:
    """Print the location statistics."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ours")
    parser.add_argument("reference")
    args = parser.parse_args()
    ends = [s - 1 for s in OUR_STARTS[1:] + RECORD_STARTS[1:]]
    near = np.zeros(N_INTS, dtype=bool)
    for e in ends:
        near[max(e - NEAR, 0) : e + NEAR + 1] = True
    away = np.logical_not(near)
    cuts = [*sorted(set(OUR_STARTS + RECORD_STARTS)), N_INTS]
    out = [f"last integrations of segments {ends}, +-{NEAR}: {near.sum()} integrations"]
    with fits.open(args.ours) as a, fits.open(args.reference) as b:
        for o in (1, 2):
            f1, f2 = (np.asarray(h[f"Flux O{o}"].data, dtype=float) for h in (a, b))
            e1, e2 = (np.asarray(h[f"Flux Err O{o}"].data, dtype=float) for h in (a, b))
            d = f1 - f2
            fr = np.abs(d) / np.abs(f2)
            out.append(f"order {o}: share of summed squared flux difference near segment ends "
                       f"{np.nansum(d[near] ** 2) / np.nansum(d**2):.3f}; frac median away {np.nanmedian(fr[away]):.2e}"
                       f", near {np.nanmedian(fr[near]):.2e}; max away {np.nanmax(fr[away]):.2e}, near "
                       f"{np.nanmax(fr[near]):.2e}; points > 1e-4 near {(fr[near] > 1e-4).sum()} of "
                       f"{(fr > 1e-4).sum()}")  # fmt: skip
            r = np.nanmedian(e1 / e2 - 1, axis=1)
            for lo, hi in itertools.pairwise(cuts):
                out.append(f"  error ratio - 1, integrations {lo}-{hi - 1}: median {np.median(r[lo:hi]):+.2e}, "
                           f"spread of per-integration medians {np.ptp(r[lo:hi]):.1e}")  # fmt: skip
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
