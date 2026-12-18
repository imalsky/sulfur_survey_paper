"""Stage 1 rate images of one part-segment cut three ways: where and by how much does a cut change them?

usage: compare_s1.py RUNS_DIR CONFIG [CONFIG ...]
For each configuration, the half and third cuts are compared with the same data as one file, integration by
integration: pixels changed, the aperture sum (rows 11-18, columns 766 on, the trace of the injection test) and
the background rows (0-5, 26-31) in ppm of the aperture flux, and the change of the aperture sum within 5
integrations of each cut against the rest. Bias scale factors per integration are compared too.
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits
from astropy.table import Table

runs, configs = pathlib.Path(sys.argv[1]), sys.argv[2:]
AP, BG, COL0 = slice(11, 19), np.r_[0:6, 26:32], 766
CUTS = {"half": (60,), "third": (40, 80)}


def load(run: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return rateints (ints, rows, cols), dq, and the raw and smoothed bias scale factor of group 1 per integration."""
    out = run / "out"
    files = sorted(out.glob("S1_*/*rateints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files])
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
    raw_files = sorted(out.glob("S1_*/*_BiasScaleFactor.ecsv"))
    if not raw_files:
        return sci, dq, (np.zeros(sci.shape[0]), np.zeros(sci.shape[0]))
    raw = np.concatenate([np.asarray(Table.read(f, format="ascii.ecsv").columns[0]) for f in raw_files])
    smo = np.concatenate(
        [
            np.asarray(Table.read(f, format="ascii.ecsv").columns[0])
            for f in sorted(out.glob("S1_*/*_BiasSmoothedScaleFactor.ecsv"))
        ]
    )
    return sci, dq, (raw, smo)


for cfg in configs:
    ref_dir = runs / f"s1_same_{cfg}"
    if not (ref_dir / "DONE").exists():
        continue
    a, adq, (araw, asmo) = load(ref_dir)
    ap_a = np.nansum(a[:, AP, COL0:], axis=(1, 2))
    print(f"\nconfig {cfg}: aperture flux {np.median(ap_a):.4g} DN/s per integration")
    for cut, edges in CUTS.items():
        run = runs / f"s1_{cut}_{cfg}"
        if not (run / "DONE").exists():
            continue
        b, bdq, (braw, bsmo) = load(run)
        both = np.isfinite(a) & np.isfinite(b)
        diff = np.where(both, b - a, 0.0)
        changed = (diff != 0) | (np.isfinite(a) != np.isfinite(b))
        nan_change = int((np.isfinite(a) != np.isfinite(b)).sum())
        jump_a, jump_b = (adq & 4) > 0, (bdq & 4) > 0
        ap_b = np.nansum(np.where(both, b, np.nan)[:, AP, COL0:], axis=(1, 2))
        ap_a_common = np.nansum(np.where(both, a, np.nan)[:, AP, COL0:], axis=(1, 2))
        r = (ap_b / ap_a_common - 1) * 1e6
        bgd = (
            np.nanmean(diff[:, BG, COL0:], axis=(1, 2))
            * (AP.stop - AP.start)
            * (a.shape[2] - COL0)
            / np.median(ap_a)
            * 1e6
        )
        near = np.zeros(a.shape[0], bool)
        for e in edges:
            near[max(0, e - 5) : e + 5] = True
        print(
            f"  {cut:5s}: pixels changed {changed.mean():.2e} of all "
            f"({changed[:, AP, COL0:].mean():.2e} in the aperture),"
            f" NaN pattern changes {nan_change}; jump flags {jump_a.sum()} -> {jump_b.sum()}"
        )
        print(
            f"         aperture sum, cut over one file: rms {np.std(r):.2f} ppm, mean {np.mean(r):+.2f};"
            f" within 5 of a cut rms {np.sqrt(np.mean(r[near] ** 2)):.2f}, "
            f"elsewhere {np.sqrt(np.mean(r[~near] ** 2)):.2f}"
        )
        print(f"         background rows as aperture ppm: rms {np.std(bgd):.2f}, largest {np.max(np.abs(bgd)):.2f}")
        print(
            f"         bias scale factor (group 1): raw identical {np.array_equal(araw, braw)};"
            f" smoothed change rms {np.std(bsmo - asmo):.2e}, largest {np.max(np.abs(bsmo - asmo)):.2e}"
            f" (scatter of raw {np.std(araw):.2e})"
        )
        print("         aperture ppm by integration (every 4th):", " ".join(f"{x:+.1f}" for x in r[::4]))
