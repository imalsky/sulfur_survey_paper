"""Write throwaway copies of the first N integrations of uncal segments 1 and 2, for timing only.

usage: python -E -s make_timing_sample.py UNCAL_DIR OUTDIR [--nints 12]

The copies feed time_steps.py and the ramp-fit split test; no result of the replica is made from them. Each copy keeps
the segment's metadata and sets integration_end to the last integration kept, so per-integration logic (the detector
reset artifact uses integration numbers) sees the right numbers.
"""

import argparse
from pathlib import Path

import numpy as np
from jwst import datamodels

SEGMENTS = ("seg001", "seg002")


def main() -> None:
    """Write one shortened copy per segment in SEGMENTS."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("uncal_dir", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--nints", type=int, default=12)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    for seg in SEGMENTS:
        (src,) = args.uncal_dir.glob(f"*-{seg}_nis_uncal.fits")
        with datamodels.open(str(src)) as m:
            start = m.meta.exposure.integration_start
            m.data = m.data[: args.nints]
            keep = (m.int_times["integration_number"] >= start) & (
                m.int_times["integration_number"] < start + args.nints
            )
            m.int_times = m.int_times[np.flatnonzero(keep)]
            m.meta.exposure.integration_end = start + args.nints - 1
            m.save(str(args.outdir / src.name))


if __name__ == "__main__":
    main()
