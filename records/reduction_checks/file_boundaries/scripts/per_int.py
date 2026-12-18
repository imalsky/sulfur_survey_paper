"""Per-integration table of every Stage 1 arm, and the re-cut statistics on the Stage 3 white and binned ratios.

usage: per_int.py RUNS_DIR OUT_CSV
CSV: arm, integration, aperture sum of rateints (rows 11-18, columns 766 on, DN/s), jump-flagged pixels in the
frame, raw and smoothed group-1 bias scale factor. Printed: the raw scale-factor change per file for the cut arms;
the record's boundary step (recut_compare.py step_at, EDGE 20, cut over one file) on the Stage 3 white ratio and
on 30 bins of the ratio (sustained level per file too), for the tp arm.
"""

import csv
import pathlib
import sys

import h5py
import numpy as np
from astropy.io import fits
from astropy.table import Table

runs, out_csv = pathlib.Path(sys.argv[1]), sys.argv[2]
EDGE, NBIN = 20, 30
CUTS = {"same": (), "half": (60,), "third": (40, 80)}
rows = []
scale = {}
for run in sorted(runs.glob("s1_*")):
    if not (run / "DONE").exists():
        continue
    files = sorted(run.glob("out/S1_*/*rateints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files])
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
    ap = np.nansum(sci[:, 11:19, 766:], axis=(1, 2))
    jumps = ((dq & 4) > 0).sum(axis=(1, 2))
    rf = sorted(run.glob("out/S1_*/*_BiasScaleFactor.ecsv"))
    sf = sorted(run.glob("out/S1_*/*_BiasSmoothedScaleFactor.ecsv"))
    raw = (
        np.concatenate([np.asarray(Table.read(f, format="ascii.ecsv")["group1"]) for f in rf])
        if rf
        else np.full(ap.size, np.nan)
    )
    smo = (
        np.concatenate([np.asarray(Table.read(f, format="ascii.ecsv")["group1"]) for f in sf])
        if sf
        else np.full(ap.size, np.nan)
    )
    scale[run.name] = raw
    for i in range(ap.size):
        rows.append([run.name[3:], i, f"{ap[i]:.6e}", int(jumps[i]), f"{raw[i]:.8f}", f"{smo[i]:.8f}"])
with open(out_csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["arm", "integration", "aperture_dn_s", "jump_pixels", "bias_scale_raw_g1", "bias_scale_smoothed_g1"])
    w.writerows(rows)
print(f"wrote {out_csv}: {len(rows)} rows")

for cfg in ("tp", "surv"):
    for cut, edges in CUTS.items():
        if cut == "same" or f"s1_{cut}_{cfg}" not in scale:
            continue
        d = scale[f"s1_{cut}_{cfg}"] - scale[f"s1_same_{cfg}"]
        bounds = np.r_[0, edges, d.size]
        print(
            f"raw bias scale, {cfg} {cut} minus one file, mean per file: "
            + ", ".join(f"{d[a:b].mean():+.2e}" for a, b in zip(bounds[:-1], bounds[1:]))
        )


def load(run):
    """The Stage 3 optimal spectra of a run, NaN where masked."""
    f = sorted(run.glob("s3/S3_*/ap*/*SpecData.h5"))[-1]
    with h5py.File(f, "r") as h:
        s = np.asarray(h["optspec"][:], float)
        m = np.asarray(h["optmask"][:]).astype(bool)
    return np.where(m, np.nan, s)


def step_at(r, i):
    """Mean of the EDGE points from `i` minus that of the EDGE points before it."""
    return float(np.nanmean(r[i : i + EDGE]) - np.nanmean(r[i - EDGE : i]))


a = load(runs / "s1_same_tp")
groups = np.array_split(np.arange(a.shape[1]), NBIN)
for cut, edges in CUTS.items():
    if cut == "same":
        continue
    b = load(runs / f"s1_{cut}_tp")
    both = np.isfinite(a) & np.isfinite(b)
    aa, bb = np.where(both, a, np.nan), np.where(both, b, np.nan)
    white = np.nansum(bb, 1) / np.nansum(aa, 1)
    binned = np.array([np.nansum(bb[:, g], 1) / np.nansum(aa[:, g], 1) for g in groups])
    bounds = np.r_[0, edges, a.shape[0]]
    for e in edges:
        bs = np.array([step_at(x, e) for x in binned]) * 1e6
        print(
            f"Stage 3 tp {cut} cut at {e}: white step (EDGE {EDGE}) {step_at(white, e) * 1e6:+.1f} ppm;"
            f" {NBIN} bins: rms {np.sqrt(np.mean(bs**2)):.1f} ppm, largest {bs[np.argmax(np.abs(bs))]:+.1f} ppm"
        )
    lv = np.array([[np.nanmean(x[p:q]) for p, q in zip(bounds[:-1], bounds[1:])] for x in binned]) * 1e6
    jumps = np.diff(lv, axis=1)
    print(
        f"Stage 3 tp {cut}: white level per file (ppm) "
        + ", ".join(f"{(np.nanmean(white[p:q]) - 1) * 1e6:+.1f}" for p, q in zip(bounds[:-1], bounds[1:]))
        + f"; per-bin level change between files: rms {np.sqrt(np.mean((jumps - jumps.mean(0)) ** 2)):.1f} ppm"
        f" about the white, largest {jumps.flat[np.argmax(np.abs(jumps))]:+.1f} ppm"
    )
