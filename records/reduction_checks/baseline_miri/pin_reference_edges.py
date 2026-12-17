"""Move the edges of the WASP-39b MIRI LRS pass-bar reference onto the pinned wavelength map, row for row.

usage: pin_reference_edges.py RECORD_CALINTS RECORD_COLUMN OUR_SPECDATA IN_CSV OUT_CSV

The record of Powell et al. 2024 binned on the specwcs_0006 map (RECORD_CALINTS: its seg002 Stage 2 file, read in
detector column RECORD_COLUMN, where its 1D wavelength was taken). Our reduction bins on the jwst_1535 map, which
moves 5.00 um to 5.17 um, so the same edges select other detector rows. Each edge is carried through the record's
map to a fractional detector row, then through our Stage 3 `wave_1d` (OUR_SPECDATA) to our wavelength. Both maps are
monotonic in row, so a bin keeps exactly the record's rows; the script checks that after rounding the edges as
reduce.py writes them. The depths and errors of IN_CSV are copied unchanged.
"""

import pathlib
import sys

import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

BIN_EDGE_DECIMALS = 6  # reduce.py's rounding of the edges it writes for Eureka!

record_calints, column = pathlib.Path(sys.argv[1]), int(sys.argv[2])
our_specdata, source, out = (pathlib.Path(p) for p in sys.argv[3:6])
rec_map = np.asarray(fits.getdata(record_calints, "WAVELENGTH")[:, column], dtype=np.float64)
with h5py.File(our_specdata, "r") as f:
    our_rows = np.asarray(f["x"][()], dtype=np.float64)
    our_wave = np.asarray(f["wave_1d"][()], dtype=np.float64)
order = np.argsort(our_rows)
our_rows, our_wave = our_rows[order], our_wave[order]
rows = our_rows.astype(int)
rec_wave = rec_map[rows]
for name, w in (("record", rec_wave), ("ours", our_wave)):
    if not (np.all(np.isfinite(w)) and np.all(np.diff(w) < 0)):
        sys.exit(f"the {name} map is not finite and decreasing over detector rows {rows[0]}-{rows[-1]}")


def to_ours(edge_um: np.ndarray) -> np.ndarray:
    """Our wavelength at the fractional detector row where the record's map reads `edge_um`."""
    row = np.interp(edge_um, rec_wave[::-1], our_rows[::-1], left=np.nan, right=np.nan)
    return np.interp(row, our_rows, our_wave)


table = pd.read_csv(source, index_col=0)
lo, hi = table["wave_low"].to_numpy(), table["wave_hig"].to_numpy()
new_lo, new_hi = np.round(to_ours(lo), BIN_EDGE_DECIMALS), np.round(to_ours(hi), BIN_EDGE_DECIMALS)
if not (np.all(np.isfinite(new_lo)) and np.all(np.isfinite(new_hi))):
    sys.exit(f"some edges of {source} lie outside the record's map over rows {rows[0]}-{rows[-1]}")
same = 0
for a, b, c, d in zip(lo, hi, new_lo, new_hi, strict=True):
    rec_in = set(rows[(rec_wave >= a) & (rec_wave < b)])
    our_in = set(rows[(our_wave >= c) & (our_wave < d)])
    if rec_in != our_in:
        sys.exit(f"bin {a:.3f}-{b:.3f} um: record rows {sorted(rec_in)}, ours {sorted(our_in)}")
    print(f"{a:7.3f}-{b:7.3f} um -> {c:9.6f}-{d:9.6f} um, {len(our_in):2d} rows")
    same += 1
table["wave_low"], table["wave_hig"] = new_lo, new_hi
table["wave"] = 0.5 * (new_lo + new_hi)
table.to_csv(out, float_format="%.10g")
print(
    f"{source.name}: {same} bins hold the record's detector rows on our map (column {column} of the record) -> "
    f"{out.name}"
)
