"""Correlated-noise ratio of fitted light curves: the scatter of binned residuals over the white-noise expectation.

usage: beta.py TABLE...   (Eureka! Stage 5 "Table_Save" files, white or one per channel)
For each table and each bin length (2, 5, 10, 15, 20, 30 minutes): beta = std(bin means) * sqrt(N) / std(points),
with N points per bin and bins that do not overlap. A length with fewer than 10 full bins is skipped. Prints the
ratios, their median, and the 99th percentile of that median over 1000 shuffles of the residuals (the white-noise
null). Seed fixed, so the output repeats.
"""

import sys

import numpy as np
from astropy.table import Table

MINUTES = (2, 5, 10, 15, 20, 30)
MIN_BINS = 10
N_SHUFFLE = 1000


def betas(resid: np.ndarray, per_bin: list[int]) -> np.ndarray:
    """Return beta of the residuals for each bin length, given as a number of points per bin."""
    out = []
    for n in per_bin:
        m = resid.size // n
        means = resid[: m * n].reshape(m, n).mean(axis=1)
        out.append(means.std(ddof=1) * np.sqrt(n) / resid.std(ddof=1))
    return np.array(out)


rng = np.random.default_rng(0)
for path in sys.argv[1:]:
    table = Table.read(path, format="ascii.ecsv")
    resid = np.ma.filled(np.ma.asarray(table["lcdata"] - table["model"], dtype=np.float64), np.nan)
    time = np.asarray(table["time"], dtype=np.float64)
    keep = np.isfinite(resid)
    resid, time = resid[keep], time[keep]
    cadence_min = np.median(np.diff(time)) * 1440.0
    lengths = [(m, int(round(m / cadence_min))) for m in MINUTES]
    lengths = [(m, n) for m, n in lengths if n >= 2 and resid.size // n >= MIN_BINS]
    if not lengths:
        print(f"{path.split('/')[-1]}: too few points")
        continue
    b = betas(resid, [n for _, n in lengths])
    null = np.array([np.median(betas(rng.permutation(resid), [n for _, n in lengths])) for _ in range(N_SHUFFLE)])
    cells = " ".join(f"{m}min={v:.2f}" for (m, _), v in zip(lengths, b))
    print(
        f"{path.split('/')[-1]}: {resid.size} points, cadence {cadence_min * 60:.1f} s; {cells}; "
        f"median {np.median(b):.2f}; null 99% {np.percentile(null, 99):.2f}"
    )
