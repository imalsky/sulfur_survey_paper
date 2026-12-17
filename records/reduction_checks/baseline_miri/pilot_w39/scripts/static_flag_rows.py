"""The driver's static-flag rule as it acts on MIRI, and the same rule with the axes turned for MIRI.

usage: static_flag_rows.py CALINTS [CALINTS ...]

The driver's `static_dq_columns` (code/reduction_pipeline/reduce.py) takes the trace as the brightest detector row
of each detector column and returns detector columns; on MIRI the dispersion runs along detector rows, so its
output is detector columns 11-59, which Stage 4 looks up among Eureka!'s x values (detector rows 140-392). This
prints (1) what the driver's rule returns and how many of those numbers Stage 4 would match, and (2) the rule
turned for MIRI: the trace is the brightest detector column of each detector row, and a detector row is masked
when a pixel within one column of the trace is DO_NOT_USE in every integration, with the row on each side. The
published hand lists of two other MIRI records (WASP-80b and WASP-107b) are checked against (2).
"""

import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

ROWS = (140, 393)  # the record's ywindow, detector rows
COLS = (11, 60)  # the record's xwindow, detector columns
HALF = 1  # the driver's STATIC_FLAG_HALF_ROWS
SMOOTH = 21  # the driver's TRACE_SMOOTH_COLUMNS
DO_NOT_USE = 1
HAND_LISTS = {
    "WASP-80b": [389, 352, 193, 130, 127, 122, 120, 114, 112, 111],
    "WASP-107b": [352, 288, 193],
}


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def main() -> None:
    """Apply both forms of the rule to the files named on the command line."""
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    always, total, wave = None, 0.0, None
    for path in sys.argv[1:]:
        with fits.open(path) as h:
            flagged = (h["DQ"].data & DO_NOT_USE) > 0
            always = flagged.all(axis=0) if always is None else always & flagged.all(axis=0)
            total = total + np.nansum(np.where(flagged, 0.0, h["SCI"].data), axis=0)
            wave = h["WAVELENGTH"].data
    r0, r1 = ROWS
    c0, c1 = COLS
    # (1) the driver's rule as written: brightest row per column, returns columns
    trace_rows = median_filter(np.argmax(total[:, c0:c1], axis=0), size=SMOOTH, mode="mirror")
    near = np.abs(np.arange(always.shape[0])[:, None] - trace_rows[None, :]) <= HALF
    bad = c0 + np.flatnonzero((always[:, c0:c1] & near).any(axis=0))
    driver = sorted({int(c + d) for c in bad for d in (-1, 0, 1) if c0 <= c + d < c1})
    matched = [c for c in driver if r0 <= c < r1]
    say(f"driver's rule as written: returns {driver} (detector columns); Stage 4 x values are rows {r0}-{r1 - 1}:")
    say(f"  {len(matched)} of {len(driver)} returned numbers fall among Eureka!'s x values")
    # (2) turned for MIRI: brightest column per row, returns rows
    trace_cols = median_filter(np.argmax(total[r0:r1, c0:c1], axis=1), size=SMOOTH, mode="mirror") + c0
    near = np.abs(np.arange(always.shape[1])[None, :] - trace_cols[:, None]) <= HALF
    bad_rows = r0 + np.flatnonzero((always[r0:r1] & near).any(axis=1))
    rows = sorted({int(r + d) for r in bad_rows for d in (-1, 0, 1) if r0 <= r + d < r1})
    say(f"trace column per row: median {np.median(trace_cols):.0f}, range {trace_cols.min()}-{trace_cols.max()}")
    say(f"rule turned for MIRI: rows with a static flag within {HALF} column of the trace: {sorted(bad_rows.tolist())}")
    say(f"  masked rows with neighbours ({len(rows)}): {rows}")
    say("  their wavelengths (um, trace column): " + " ".join(f"{wave[r, 36]:.2f}" for r in rows))
    for name, hand in HAND_LISTS.items():
        inside = [r for r in hand if r0 <= r < r1]
        caught = [r for r in inside if r in rows]
        say(f"  {name} hand list in the window {inside}: caught {caught}, missed {sorted(set(inside) - set(caught))}")
    for r in sorted({r for h in HAND_LISTS.values() for r in h if r0 <= r < r1}):
        cols = np.flatnonzero(always[r, c0:c1]) + c0
        say(f"  row {r}: always-flagged columns {cols.tolist()} (trace column {trace_cols[r - r0]})")


if __name__ == "__main__":
    main()
