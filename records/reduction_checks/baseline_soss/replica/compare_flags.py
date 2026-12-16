"""Compare our Stage 1 pixel flags, per integration, with the record's first-pass pixel-flag files.

usage: python -I compare_flags.py OUR_STAGE1_DIR RECORD_FIRST_RUN_DIR [--csv OUT.csv]

Our flags are made from each segment's *gainscalestep.fits DQ with exoTEDRF 2.0.0's own rule (stage1.py RampFitStep,
lines 1026-1049: DQ != 0 becomes 1, and for NIRISS the detector reset artefact rows 256-(jj+3) to 258-jj of each
integration jj < 256, counted from the exposure start, are set). The record's files are binary flags of its first
pass, cut 94/94/66 integrations; ours are cut 86/84/84. Both are joined in time before comparison, so integration i
is the same exposure integration on both sides. Reports per integration the flagged pixels on each side and the
pixels flagged on one side only, and summarises them away from and near each side's segment boundaries.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

RESET_ROWS = (3, 258)  # rows max(256 - (jj + 3), 0) to min(258 - jj, 256), stage1.py lines 1045-1047
RESET_LAST_INT = 256  # the artefact only affects the first 256 integrations (line 1040)
NEAR = 5  # integrations on each side of a segment boundary counted as "near"

log = logging.getLogger("compare_flags")


def our_flags(stage1: Path) -> tuple[np.ndarray, list[int]]:
    """Return our binary flags (ints, rows, cols) joined over segments, and the first integration of each segment."""
    files = sorted(stage1.glob("*-seg00?_*gainscalestep.fits"))
    if not files:
        raise SystemExit(f"no *gainscalestep.fits in {stage1}")
    parts, starts = [], []
    for f in files:
        with fits.open(f) as h:
            flags = (np.asarray(h["DQ"].data) != 0).astype(np.uint8)
            int_start = int(h[0].header["INTSTART"])
            int_end = min(int(h[0].header["INTEND"]), RESET_LAST_INT)
        if int_start < RESET_LAST_INT - 1:
            for j, jj in enumerate(range(int_start, int_end)):  # exoTEDRF's loop, including its range end
                flags[j, max(256 - (jj + RESET_ROWS[0]), 0) : min(RESET_ROWS[1] - jj, 256), :] = 1
        parts.append(flags)
        starts.append(int_start - 1)
    return np.concatenate(parts), starts


def record_flags(first_run: Path) -> tuple[np.ndarray, list[int]]:
    """Return the record's first-pass flags joined over segments, and the first integration of each file."""
    files = sorted(first_run.glob("*-seg00?_nis_pixelflags.fits"))
    parts = [np.asarray(fits.getdata(f, 1)).astype(np.uint8) for f in files]
    starts = list(np.cumsum([0] + [len(p) for p in parts[:-1]]))
    return np.concatenate(parts), [int(s) for s in starts]


def main() -> None:
    """Compare the two flag cubes integration by integration."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage1", type=Path)
    parser.add_argument("first_run", type=Path)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(message)s")
    ours, s_ours = our_flags(args.stage1)
    ref, s_ref = record_flags(args.first_run)
    if ours.shape != ref.shape:
        raise SystemExit(f"flag cubes differ in shape: ours {ours.shape}, record {ref.shape}")
    n_o, n_r = ours.sum(axis=(1, 2)), ref.sum(axis=(1, 2))
    only_o = (ours & ~ref.astype(bool)).sum(axis=(1, 2))
    only_r = (ref & ~ours.astype(bool)).sum(axis=(1, 2))
    log.info("segment starts: ours %s, record %s", s_ours, s_ref)
    for name, starts in (("our", s_ours[1:]), ("record", s_ref[1:])):
        near = np.zeros(len(n_o), dtype=bool)
        for s in starts:
            near[max(s - NEAR, 0) : s + NEAR] = True
        for label, sel in ((f"near {name} boundaries", near), (f"away from {name} boundaries", ~near)):
            log.info("%-28s %3d ints: flagged per int ours %.0f, record %.0f; ours only %.0f, record only %.0f "
                     "(medians)", label, sel.sum(), np.median(n_o[sel]), np.median(n_r[sel]),
                     np.median(only_o[sel]), np.median(only_r[sel]))  # fmt: skip
    log.info("all integrations: flagged pixels ours %d, record %d, ours only %d, record only %d, of %d",
             n_o.sum(), n_r.sum(), only_o.sum(), only_r.sum(), ours.size)  # fmt: skip
    if args.csv is not None:
        with args.csv.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["integration", "flagged_ours", "flagged_record", "ours_only", "record_only"])
            w.writerows(zip(range(len(n_o)), n_o, n_r, only_o, only_r, strict=True))


if __name__ == "__main__":
    main()
