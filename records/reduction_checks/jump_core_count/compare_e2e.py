"""Compare the end-to-end Stage 1 pair (maximum_cores 1 against N): jump gdq and the rateints SCI/ERR/DQ.

usage: compare_e2e.py WORKDIR N
"""

import glob
import sys

import numpy as np
from astropy.io import fits

work, n = sys.argv[1], sys.argv[2]
g1, gn = np.load(f"{work}/dump_mc1_gdq.npy"), np.load(f"{work}/dump_mc{n}_gdq.npy")
print(
    f"jump gdq: identical={np.array_equal(g1, gn)} differing pixel-groups={int((g1 != gn).sum())} "
    f"JUMP pixel-groups={int(((g1 & 4) != 0).sum())}"
)
r1 = sorted(glob.glob(f"{work}/out_mc1/S1_*/*rateints.fits"))
rn = sorted(glob.glob(f"{work}/out_mc{n}/S1_*/*rateints.fits"))
assert len(r1) == len(rn) == 1, (r1, rn)
with fits.open(r1[0]) as a, fits.open(rn[0]) as b:
    for ext in ("SCI", "ERR", "DQ"):
        x, y = a[ext].data, b[ext].data
        same = np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y)
        print(f"rateints {ext}: identical={same}", end="")
        if not same:
            d = ~((x == y) | (np.isnan(x) & np.isnan(y))) if x.dtype.kind == "f" else x != y
            print(f" differing values={int(d.sum())} rows={np.unique(np.nonzero(d)[1])}", end="")
        print()
    sci1, scin = a["SCI"].data, b["SCI"].data
    prof = np.nanmedian(sci1, axis=(0, 2))
    rows = np.argsort(prof)[-8:]  # brightest 8 rows: the trace core
    lc1 = np.nansum(sci1[:, rows, :], axis=(1, 2))
    lcn = np.nansum(scin[:, rows, :], axis=(1, 2))
    print(
        f"trace rows (brightest 8): {sorted(rows.tolist())}; box light curve max |diff| "
        f"{1e6 * np.max(np.abs(lcn / lc1 - 1)):.3g} ppm"
    )
