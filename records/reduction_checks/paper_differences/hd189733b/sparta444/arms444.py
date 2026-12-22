"""Bisect arms on SPARTA's own F444W cleaned images (work/p2/cleaned_*.fits, rows 18-48 kept), in data.pkl format
with SPARTA's integration rejection (bad_rows) and clean_pixels, so the scorer treats them like data.pkl.
  boxT       : SPARTA images and background, the 11-row box about our fixed trace (process_bg.box, flagged pixels
               = DQ > 0 or non-finite) in place of the optimal extraction            -> extraction change
  boxT_nobkd : boxT on SCI + BKD (SPARTA's 1/f row step and column background undone) -> SPARTA background vs none
  opt_noclean: SPARTA's optimal spectra without clean_pixels                         -> gather stage
boxT against arm_oursbkd (oursbkd444.py: SPARTA calibration, OUR background, the same box) is the background change.
Columns 0 in arm_eu / arm_oursbkd are set to 0 here too.
usage: arms444.py [NPROC]
"""
import glob
import pickle
import sys
from multiprocessing import get_context

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1")
import process_bg  # noqa: E402

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from sparta_arms import clean_pixels  # noqa: E402

S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444"
W = f"{S}/work/p2"
TRACE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/out/trace.npy"
Y0, XMIN, XMAX = 18, 821, 1900
process_bg.X0, process_bg.X1 = XMIN, XMAX  # box() reads the module's column range


def one(fn):
    yc = np.load(TRACE) - Y0
    with fits.open(fn, memmap=False) as h:
        sci = h["SCI"].data.astype(np.float64)
        bkd = h["BKD"].data.astype(np.float64)
        dq = np.array(h["DQ"].data)
    flag = (dq > 0) | np.logical_not(np.isfinite(sci))
    out = {}
    for name, img in (("boxT", sci), ("boxT_nobkd", sci + bkd)):
        out[name] = process_bg.box(np.where(flag, np.nan, img), yc, flag)[0]
    return out


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    files = sorted(glob.glob(f"{W}/cleaned_*.fits"))
    assert len(files) == 11, len(files)
    with open(f"{W}/data.pkl", "rb") as fh:
        Sd = pickle.load(fh)
    keep = np.logical_not(Sd["bad_rows"])
    with open(f"{S}/arm_eu.pkl", "rb") as fh:
        zero = np.all(pickle.load(fh)["data"] == 0.0, axis=0)
    with get_context("fork").Pool(nproc) as pool:
        parts = pool.map(one, files)
    base = {k: Sd[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    arm = dict(base, data=np.asarray(Sd["uncut_data"])[keep], errors=np.asarray(Sd["uncut_errors"])[keep])
    with open(f"{S}/arm_opt_noclean.pkl", "wb") as fh:
        pickle.dump(arm, fh)
    for name in ("boxT", "boxT_nobkd"):
        d = np.concatenate([p[name] for p in parts])
        assert d.shape == (len(Sd["uncut_times"]), len(Sd["wavelengths"])), d.shape
        dk = d[keep].copy()
        bad = zero | np.logical_not(np.isfinite(dk).all(axis=0))
        dk[:, bad] = 0.0
        dk[:, np.logical_not(bad)] = clean_pixels(dk[:, np.logical_not(bad)].copy())
        with open(f"{S}/arm_{name}.pkl", "wb") as fh:
            pickle.dump(dict(base, data=dk, errors=np.ones_like(dk)), fh)
        print(name, "written; zeroed columns", int(bad.sum()), flush=True)


if __name__ == "__main__":
    main()
