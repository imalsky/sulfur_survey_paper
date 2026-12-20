"""Reference-pixel signal of NRS1 per integration, from the raw uncal groups.

usage: refpix_series.py UNCAL_DIR OUT_CSV
Reference pixels: columns 0-3 and 2044-2047 of the subarray (all 32 rows; jwst's REFERENCE_PIXEL columns), odd and
even columns apart as jwst's odd_even_columns. Per integration: mean of (last group - first group) of each set, and
the same for science pixels far from the trace (rows 0-3, columns 600-2039) for comparison, in DN. Prints the
in-transit (integrations 70-135) and out-of-transit (before 60, from 146) means.
"""

import glob
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

rows = []
k = 0
for f in sorted(glob.glob(f"{sys.argv[1]}/*nrs1_uncal.fits")):
    with fits.open(f, memmap=False) as h:
        sci = h["SCI"].data
        for i in range(sci.shape[0]):
            d = sci[i, -1].astype(float) - sci[i, 0].astype(float)
            left, right = d[:, 0:4], d[:, 2044:2048]
            rows.append(
                dict(
                    i=k,
                    left_even=left[:, 0::2].mean(),
                    left_odd=left[:, 1::2].mean(),
                    right_even=right[:, 0::2].mean(),
                    right_odd=right[:, 1::2].mean(),
                    far_rows=d[0:4, 600:2040].mean(),
                    trace_sum=d[8:24, 600:2040].sum(),
                )
            )
            k += 1
df = pd.DataFrame(rows)
df.to_csv(sys.argv[2], index=False)
tin = (df.i >= 70) & (df.i < 136)
oot = (df.i < 60) | (df.i >= 146)
for c in df.columns[1:]:
    print(
        f"{c:11s} out {df[c][oot].mean():12.3f}  in {df[c][tin].mean():12.3f}  in-out {df[c][tin].mean() - df[c][oot].mean():+10.3f}"
        f"  (sd/sqrt(n) out {df[c][oot].std() / np.sqrt(oot.sum()):.3f})"
    )
