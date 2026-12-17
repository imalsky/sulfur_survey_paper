"""Count the jump flags of each segment of one or more Stage 1 runs of WASP-39b MIRI.

usage: jump_stats.py RUN [RUN ...]

For every segment's rateints: the integrations it holds, and the fraction of pixel-integrations flagged JUMP_DET
on the trace (the record's aperture, columns 31-41) and off it (the background columns 11-24 and 48-59), inside
the record's rows 140-392. A pixel-integration counts once however many of its groups were flagged.
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits

JUMP_DET = 4
ROWS = slice(140, 393)
TRACE = slice(31, 42)
OFF = np.r_[11:25, 48:60]


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def main() -> None:
    """Print the table for the runs named on the command line."""
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    for run in map(pathlib.Path, sys.argv[1:]):
        tot = np.zeros(4)
        for seg in range(1, 10):
            path = next((run / f"seg{seg}" / "Stage1").glob("S1_*/*_rateints.fits"), None)
            if path is None:
                say(f"{run.name:6s} seg{seg} not processed")
                continue
            dq = fits.getdata(path, "DQ")
            jump = (dq[:, ROWS] & JUMP_DET) > 0
            on, off = jump[:, :, TRACE], jump[:, :, OFF]
            tot += [on.sum(), on.size, off.sum(), off.size]
            say(
                f"{run.name:6s} seg{seg} nints {dq.shape[0]:4d}  JUMP_DET on trace {on.mean():.5f}  off trace "
                f"{off.mean():.5f}"
            )
        say(f"{run.name:6s} all          JUMP_DET on trace {tot[0] / tot[1]:.5f}  off trace {tot[2] / tot[3]:.5f}")


if __name__ == "__main__":
    main()
