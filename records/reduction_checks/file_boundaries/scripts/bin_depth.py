"""Depth change per bin implied by the Stage 3 cut-over-one-file ratio (tp arm), if the 120 integrations sit in transit.

usage: bin_depth.py RUNS_DIR N_IN
The time-varying part of each bin's ratio (ratio minus its median) is summed over the 120 integrations and divided
by N_IN, the in-transit integration count of a visit: the depth change if the whole window lies in transit with the
baseline fixed. Printed as rms and largest over 30 bins, for each cut.
"""

import pathlib
import sys

import h5py
import numpy as np

runs, n_in = pathlib.Path(sys.argv[1]), float(sys.argv[2])


def s3(run):
    """The Stage 3 optimal spectra of a run, NaN where masked."""
    f = sorted(run.glob("s3/S3_*/ap*/*SpecData.h5"))[-1]
    with h5py.File(f, "r") as h:
        s = np.asarray(h["optspec"][:], float)
        m = np.asarray(h["optmask"][:]).astype(bool)
    return np.where(m, np.nan, s)


a = s3(runs / "s1_same_tp")
groups = np.array_split(np.arange(a.shape[1]), 30)
for cut in ("half", "third"):
    b = s3(runs / f"s1_{cut}_tp")
    both = np.isfinite(a) & np.isfinite(b)
    aa, bb = np.where(both, a, np.nan), np.where(both, b, np.nan)
    d = []
    for g in groups:
        r = np.nansum(bb[:, g], 1) / np.nansum(aa[:, g], 1)
        d.append(np.nansum(r - np.nanmedian(r)) / n_in * 1e6)
    d = np.array(d)
    w = np.nansum(bb, 1) / np.nansum(aa, 1)
    print(
        f"{cut}: white {np.nansum(w - np.nanmedian(w)) / n_in * 1e6:+.2f} ppm; "
        f"30 bins rms {np.sqrt(np.mean(d**2)):.2f} ppm,"
        f" largest {d[np.argmax(np.abs(d))]:+.2f} ppm (N_in {n_in:.0f})"
    )
