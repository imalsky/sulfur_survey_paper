"""Ratio of the archive BANDWIDTH column to the spacing of the bin centres, per table.

Full width gives a ratio near 1, half width near 0.5.
"""

import glob
import re
import sys

import numpy as np

for f in sorted(glob.glob(sys.argv[1] + "/*/*.tbl")):
    lines = open(f).read().splitlines()
    hdr = [l for l in lines if l.startswith("|")][0]
    pos = [m.start() for m in re.finditer(r"\|", hdr)]
    names = [hdr[pos[k] + 1 : pos[k + 1]].strip() for k in range(len(pos) - 1)]
    data = [l for l in lines if not l.startswith(("\\", "|"))]

    def col(n):
        """Return the named table column as a float array, with null as NaN."""
        i = names.index(n)
        return np.array([float(l[pos[i] : pos[i + 1]].replace("null", "nan")) for l in data])

    w, bw = col("CENTRALWAVELNG"), col("BANDWIDTH")
    if np.all(np.isnan(bw)) or len(w) < 3:
        print(f.split("/")[-1], "no bandwidth")
        continue
    order = np.argsort(w)
    sp = np.diff(w[order])
    sp = np.append(sp, sp[-1])
    r = bw[order] / sp
    print(f.split("/")[-1], f"n={len(w)} median BANDWIDTH/spacing {np.nanmedian(r):.2f}")
