"""Size of the depth change across 10 um in the three published WASP-39b MIRI LRS spectra (Powell et al. 2024).

usage: published_drop.py TABLE...   (NASA Exoplanet Archive spectra tables)
Prints the weighted mean depth of 10-11 um minus that of 9-10 um, in ppm, with errors from the table's own.
"""

import sys

import numpy as np


def read(path):
    """Read one archive spectra table into an array of its first five columns, with nulls as NaN."""
    rows = []
    for line in open(path):
        if line.startswith(("\\", "|")) or not line.strip():
            continue
        rows.append([float(x) if x not in ("null", "") else np.nan for x in line.split()[:5]])
    return np.array(rows)


def mean(depth, err, sel):
    """Return the inverse-variance weighted mean of the selected depths and its error."""
    w = 1.0 / err[sel] ** 2
    return np.sum(w * depth[sel]) / np.sum(w), np.sqrt(1.0 / np.sum(w))


for path in sys.argv[1:]:
    t = read(path)
    wave, depth, err = t[:, 0], t[:, 2], np.nanmax(np.abs(t[:, 3:5]), axis=1)
    scale = 1e4 if np.nanmedian(depth) < 10 else 1.0  # percent to ppm
    a, ea = mean(depth * scale, err * scale, (wave >= 9) & (wave < 10))
    b, eb = mean(depth * scale, err * scale, (wave >= 10) & (wave < 11))
    print(
        f"{path.split('/')[-1]}: {len(t)} bins to {wave.max():.2f} um; 9-10 um {a:.0f}, 10-11 um {b:.0f}, "
        f"change {b - a:+.0f} +- {np.hypot(ea, eb):.0f} ppm"
    )
