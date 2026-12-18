"""Stage 3 optimal spectra of the part-segment under three cuts: white sum and columns, cut over one file.

usage: compare_s3.py RUNS_DIR CONFIG [CONFIG ...]
White = sum of optspec over columns (masked points left out of both); per-column change in ppm as rms over
columns and integrations; the white change by integration (every 4th), within 5 integrations of a cut and elsewhere.
"""

import pathlib
import sys

import h5py
import numpy as np

runs, configs = pathlib.Path(sys.argv[1]), sys.argv[2:]
SUB = "s3nc"
CUTS = {"half": (60,), "third": (40, 80)}


def load(run):
    """The Stage 3 optimal spectra of a run, NaN where masked."""
    f = sorted(run.glob(SUB + "/S3_*/ap*/*SpecData.h5"))[-1]
    with h5py.File(f, "r") as h:
        spec = np.asarray(h["optspec"][:], float)
        mask = np.asarray(h["optmask"][:]).astype(bool)
    return np.where(mask, np.nan, spec)


for cfg in configs:
    a = load(runs / f"s1_same_{cfg}")
    print(f"\nconfig {cfg}: {a.shape[0]} integrations, {a.shape[1]} columns")
    for cut, edges in CUTS.items():
        b = load(runs / f"s1_{cut}_{cfg}")
        both = np.isfinite(a) & np.isfinite(b)
        wa, wb = np.nansum(np.where(both, a, np.nan), axis=1), np.nansum(np.where(both, b, np.nan), axis=1)
        r = (wb / wa - 1) * 1e6
        col = (b / a - 1) * 1e6
        near = np.zeros(r.size, bool)
        for e in edges:
            near[max(0, e - 5) : e + 5] = True
        print(
            f"  {cut:5s}: mask changes {int((np.isfinite(a) != np.isfinite(b)).sum())}; white rms {np.std(r):.2f} ppm,"
            f" mean {np.mean(r):+.2f}; within 5 of a cut {np.sqrt(np.mean(r[near] ** 2)):.2f}, elsewhere"
            f" {np.sqrt(np.mean(r[~near] ** 2)):.2f}; per column rms {np.sqrt(np.nanmean(col**2)):.1f} ppm"
        )
        print("         white ppm by integration (every 4th):", " ".join(f"{x:+.1f}" for x in r[::4]))
