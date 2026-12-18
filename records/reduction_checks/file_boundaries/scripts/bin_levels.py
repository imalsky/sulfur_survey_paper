"""Per-bin level change between files (cut over one file), at Stage 1 (rateints) and Stage 3 (optspec), several arms.

usage: bin_levels.py RUNS_DIR
30 bins of equal column count over columns 766-2039 (Stage 1: rows 11-18 summed; Stage 3: optimal spectrum). For
each cut, the mean ratio per file and bin; printed: the white level per file, and the rms over bins of the
file-to-file level change about the white one, with the largest.
"""

import pathlib
import sys

import h5py
import numpy as np
from astropy.io import fits

runs = pathlib.Path(sys.argv[1])
NBIN = 30
CUTS = {"half": (60,), "third": (40, 80)}


def s1(run):
    """The Stage 1 rate images of a run, trace rows and science columns."""
    files = sorted(run.glob("out/S1_*/*rateints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files])
    return sci[:, 11:19, 766:2040]


def s3(run, sub):
    """The Stage 3 optimal spectra of a run's output `sub`, NaN where masked."""
    f = sorted(run.glob(f"{sub}/S3_*/ap*/*SpecData.h5"))[-1]
    with h5py.File(f, "r") as h:
        s = np.asarray(h["optspec"][:], float)
        m = np.asarray(h["optmask"][:]).astype(bool)
    return np.where(m, np.nan, s)


def report(label, a, b, edges):
    """Print the per-file levels of `b` against `a` in white light and 30 bins, files split at `edges`."""
    both = np.isfinite(a) & np.isfinite(b)
    aa, bb = np.where(both, a, np.nan), np.where(both, b, np.nan)
    if aa.ndim == 3:
        aa, bb = np.nansum(aa, axis=1), np.nansum(bb, axis=1)
        aa[aa == 0], bb[bb == 0] = np.nan, np.nan
    groups = np.array_split(np.arange(aa.shape[1]), NBIN)
    bounds = np.r_[0, edges, aa.shape[0]]
    white = np.nansum(bb, 1) / np.nansum(aa, 1)
    binned = np.array([np.nansum(bb[:, g], 1) / np.nansum(aa[:, g], 1) for g in groups])
    lv = np.array([[np.nanmean(x[p:q]) for p, q in zip(bounds[:-1], bounds[1:])] for x in binned]) * 1e6
    wl = np.array([np.nanmean(white[p:q]) for p, q in zip(bounds[:-1], bounds[1:])]) * 1e6
    jumps = np.diff(lv, axis=1) - np.diff(wl)
    print(
        f"  {label:42s} white per file "
        + ", ".join(f"{x - 1e6:+.1f}" for x in wl)
        + f"; bin level change between files about the white: rms {np.sqrt(np.mean(jumps**2)):.1f},"
        f" largest {jumps.flat[np.argmax(np.abs(jumps))]:+.1f} ppm"
    )


for cut, edges in CUTS.items():
    print(f"{cut} (cuts at {edges})")
    for cfg in ("tp", "tp_nobias", "tp_nobias_noglbs"):
        report(f"Stage 1 {cfg}", s1(runs / f"s1_same_{cfg}"), s1(runs / f"s1_{cut}_{cfg}"), edges)
    for cfg, sub in (("tp", "s3"), ("tp_nobias_noglbs", "s3"), ("tp_nobias_noglbs", "s3nf")):
        label = f"Stage 3 {cfg} " + ("one batch" if sub == "s3nf" else "nfiles 1")
        report(label, s3(runs / f"s1_same_{cfg}", sub), s3(runs / f"s1_{cut}_{cfg}", sub), edges)
