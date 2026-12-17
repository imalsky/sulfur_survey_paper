"""Count the rows of the rotated MIRI window that hold a pixel masked in every integration, and compare two arms.

usage: mask_rows.py FLUXDATA.h5 [SPECDATA_A.h5 SPECDATA_B.h5]

Eureka!'s median-frame outlier test (`median_thresh`) clips each row of the rotated frame (one detector column,
along the dispersion) with statistics that turn NaN when the row holds a masked pixel, so such a row is not
tested (notes.md "Two repairs of Eureka! 1.4"). This prints how many of the window's rows and of the aperture's
rows hold a pixel masked in every integration (masked in the median frame). With two Stage 3 files it also
prints which detector rows (Eureka!'s x) changed between them and by how much in the time-median spectrum.
"""

import sys

import h5py
import numpy as np

SRC, HW = 25, 5
AP = slice(SRC - HW, SRC + HW + 1)


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def main() -> None:
    """Count and compare the files named on the command line."""
    if len(sys.argv) not in (2, 4):
        raise SystemExit(__doc__)
    with h5py.File(sys.argv[1]) as h:
        always = h["mask"][()].astype(bool).all(axis=0)
        cols = h["y"][()]
    rows_hit = always.any(axis=1)
    say(
        f"window rows (detector columns {cols[0]}-{cols[-1]}) holding a pixel masked in every integration: "
        f"{int(rows_hit.sum())} of {rows_hit.size}; in the aperture: {int(rows_hit[AP].sum())} of {AP.stop - AP.start}"
    )
    say(f"pixels masked in every integration: {int(always.sum())} of {always.size} ({always.mean():.4f})")
    if len(sys.argv) == 4:
        with h5py.File(sys.argv[2]) as a, h5py.File(sys.argv[3]) as b:
            sa, sb, x = a["optspec"][()], b["optspec"][()], a["x"][()]
        rel = np.nanmedian(sb, axis=0) / np.nanmedian(sa, axis=0) - 1
        changed = np.flatnonzero(np.abs(rel) > 1e-4)
        say(f"time-median spectrum B/A - 1: {changed.size} of {rel.size} detector rows differ by more than 1e-4")
        for i in changed[np.argsort(-np.abs(rel[changed]))][:10]:
            say(f"  detector row {x[i]}: {rel[i]:+.4f}")


if __name__ == "__main__":
    main()
