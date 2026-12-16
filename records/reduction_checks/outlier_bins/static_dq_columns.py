"""List detector columns with a pixel flagged DO_NOT_USE in every integration within HALF rows of the trace.

usage: static_dq_columns.py HALF COLUMN_LO COLUMN_HI CALINTS...
Reads the Stage 2 calints files of one detector. The trace row of a column is the row of the largest median flux.
Prints each such column (detector x) with the flagged rows, and the total.
"""

import sys

import numpy as np
from astropy.io import fits

DO_NOT_USE = 1
half, lo, hi = (int(v) for v in sys.argv[1:4])
always = None
flux_sum, n = 0.0, 0
for path in sys.argv[4:]:
    with fits.open(path) as hdul:
        dq = (hdul["DQ"].data & DO_NOT_USE) > 0
        x0 = hdul["SCI"].header.get("SLTSTRT1", 1) + hdul[0].header.get("SUBSTRT1", 1) - 1
        always = dq.all(axis=0) if always is None else always & dq.all(axis=0)
        flux_sum = flux_sum + np.nansum(hdul["SCI"].data, axis=0)
        n += dq.shape[0]
trace = np.nanargmax(np.where(np.isfinite(flux_sum), flux_sum, -np.inf), axis=0)
count = 0
for i in range(always.shape[1]):
    rows = [int(r) for r in np.nonzero(always[:, i])[0] if abs(r - trace[i]) <= half]
    if rows:
        count += 1
        if lo <= i + x0 - 1 <= hi:
            print(f"column {i + x0 - 1} (array {i}): trace row {trace[i]}, flagged rows {rows}")
print(
    f"{count} of {always.shape[1]} columns have a static DO_NOT_USE pixel within {half} rows of the trace; "
    f"{n} integrations; first array column is detector x = {x0 - 1} (0-based)"
)
