"""Bisect arms on SPARTA's own cleaned images (sparta_run/work/p2/cleaned_*.fits, rows 18-48 kept): one stage at a
time moved toward ours. Each arm writes a data.pkl-format file with SPARTA's integration rejection (bad_rows) and,
unless named, its clean_pixels (gather_and_filter.py), so score_sparta.py scores it unchanged.
  opt_noclean : SPARTA's optimal spectra without clean_pixels (gather stage toward ours: no per-pixel time clipping)
  box5        : box sum, rows Y_CENTER +- 5 (SPARTA window) in place of the optimal extraction
  box9        : box sum, rows Y_CENTER +- 9 (our aperture half-width) in place of the optimal extraction
  box9_nobkd  : box9 on SCI + BKD (SPARTA's background and 1/f row subtraction undone)
  box9_flat   : box9 on SCI / flat (jwst_nircam_flat_0756.fits, the flat production's Stage 2 used; SPARTA skips it)
usage: sparta_arms.py [NPROC]
"""
import glob
import pickle
import sys
from multiprocessing import get_context

import astropy.stats
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_run"
W = f"{O}/work/p2"
FLAT = "/scratch/imalsky/crds_cache/references/jwst/nircam/jwst_nircam_flat_0756.fits"
Y0, YC, X0, X1 = 18, 33, 4, 1645
ARMS = ("box5", "box9", "box9_nobkd", "box9_flat")


def clean_pixels(data, filter_width=21, sigma=5):
    """gather_and_filter.py clean_pixels, verbatim."""
    rows = np.arange(data.shape[0])
    for c in range(data.shape[1]):
        lc = data[:, c]
        detrended = lc - median_filter(lc, filter_width)
        outliers = astropy.stats.sigma_clip(detrended, sigma).mask
        good = np.logical_not(outliers)
        data[:, c] = np.interp(rows, rows[good], lc[good])
    return data


def one(fn):
    flat = fits.getdata(FLAT, "SCI").astype(np.float64)[Y0 : Y0 + 31, :]
    flat[np.logical_not(np.isfinite(flat))] = 1.0
    with fits.open(fn, memmap=False) as h:
        sci = h["SCI"].data.astype(np.float64)
        err = h["ERR"].data.astype(np.float64)
        bkd = h["BKD"].data.astype(np.float64)
    c = YC - Y0
    out = {}
    for name, img, hw in (("box5", sci, 5), ("box9", sci, 9), ("box9_nobkd", sci + bkd, 9), ("box9_flat", sci / flat, 9)):
        out[name] = img[:, c - hw : c + hw + 1, X0:X1].sum(axis=1)
        e = err if name != "box9_flat" else err / flat
        out[name + "_err"] = np.sqrt((e[:, c - hw : c + hw + 1, X0:X1] ** 2).sum(axis=1))
    return out


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    files = sorted(glob.glob(f"{W}/cleaned_*.fits"))
    assert len(files) == 14, len(files)
    with open(f"{W}/data.pkl", "rb") as fh:
        S = pickle.load(fh)
    keep = np.logical_not(S["bad_rows"])
    with get_context("fork").Pool(nproc) as pool:
        parts = pool.map(one, files)
    base = {k: S[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    # gather stage toward ours: SPARTA's optimal spectra, rows rejected, no clean_pixels
    arm = dict(base, data=np.asarray(S["uncut_data"])[keep], errors=np.asarray(S["uncut_errors"])[keep])
    with open(f"{O}/arm_opt_noclean.pkl", "wb") as fh:
        pickle.dump(arm, fh)
    for name in ARMS:
        d = np.concatenate([p[name] for p in parts])
        e = np.concatenate([p[name + "_err"] for p in parts])
        assert d.shape == (len(S["uncut_times"]), len(S["wavelengths"])), d.shape
        arm = dict(base, data=clean_pixels(d[keep].copy()), errors=e[keep])
        with open(f"{O}/arm_{name}.pkl", "wb") as fh:
            pickle.dump(arm, fh)
        print(name, "written", flush=True)


if __name__ == "__main__":
    main()
