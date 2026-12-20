"""White-light transit depth of each detector row around the trace, from Stage 2 calints (NRS1).

usage: rowdepth.py STAGE2_RUN_DIR [STAGE2_RUN_DIR_B]
For each row offset from the trace centre (the brightest row of the median frame per column, median-filtered over
21 columns), the calints flux is summed over columns 600-2039 per integration (pixels flagged DO_NOT_USE in any
integration, or NaN, left out of every integration) and fitted with the paper's orbit and white-light quadratic
Stagger limb darkening (measure.py). Prints each row's depth and its share of the flux. With a second run, prints
the depth difference B - A per row as well.
"""

import glob
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

X0, X1 = 600, 2040
LO, HI = 2.87, 3.72  # um, the white band of the pub bins on NRS1 (only used for the limb darkening)


def load(run):
    files = sorted(glob.glob(f"{run}/*calints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, X0:X1]
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, X0:X1]
    time = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files])  # already BMJD_TDB
    bad = ((dq & 1) > 0).any(axis=0) | np.logical_not(np.isfinite(sci)).any(axis=0)
    return sci, bad, time


def depths(sci, bad, time, trace, u):
    rows = np.arange(sci.shape[1])
    out = {}
    for off in range(-7, 8):
        sel = (rows[:, None] == (trace + off)[None, :]) & np.logical_not(bad)
        f = np.where(sel[None], sci, 0.0).sum(axis=(1, 2))
        out[off] = (M.fit(time, f, np.zeros(f.size, bool), u), f.mean())
    return out


def main():
    a = load(sys.argv[1])
    med = np.nanmedian(np.where(a[1][None], np.nan, a[0]), axis=0)
    trace = median_filter(np.nanargmax(np.nan_to_num(med), axis=0), size=21, mode="mirror")
    u = M.stagger_quad([LO], [HI])[0]
    da = depths(*a, trace, u)
    db = None
    if len(sys.argv) > 2:
        b = load(sys.argv[2])
        bad = a[1] | b[1]
        da = depths(a[0], bad, a[2], trace, u)
        db = depths(b[0], bad, b[2], trace, u)
    tot = sum(v[1] for v in da.values())
    for off, (d, f) in da.items():
        line = f"row {off:+d}  flux share {f / tot:8.5f}  depth {d:9.1f}"
        if db:
            line += f"  B {db[off][0]:9.1f}  B-A {db[off][0] - d:+8.1f}"
        print(line)


if __name__ == "__main__":
    main()
