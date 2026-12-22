"""Separate calibration from background in the SPARTA F322W2 run: SPARTA's calibrated images (calibrate.py pass 2,
uncropped rateints) with OUR background in place of remove_bkd.py, through the half-width 9 box.

Per segment (`seg` mode): flagged pixels (NaN or DQ > 0) interpolated along rows as remove_bkd.py does (rows >= 4),
then our production-like column background: per column a line in y fitted to rows 5-63 with |y - 33| > 14 (bg_hw 14,
bg_deg 1), three 7-sigma MAD passes; then the box sum of rows 24-42 (33 +- 9) over columns 4-1644. Writes
work/oursbkd/<seg>.npz. `pkl` mode joins the segments into arm_oursbkd.pkl in data.pkl format with SPARTA's
bad_rows and clean_pixels, like sparta_arms.py.
usage: sparta_oursbkd.py seg RATEINTS | sparta_oursbkd.py pkl
"""
import glob
import os
import pickle
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from sparta_arms import O, W, X0, X1, clean_pixels  # noqa: E402

OUT = f"{O}/work/oursbkd"
YC, HW, BG_HW, N_REF = 33, 9, 14, 4


def interp_flagged(data, dq):
    """remove_bkd.py remove_bkd_nircam, its first loop (rows N_REF and up)."""
    xs = np.arange(data.shape[2])
    for i in range(len(data)):
        mask = np.isnan(data[i]) | (dq[i] > 0)
        for y in range(N_REF, data.shape[1]):
            good = np.logical_not(mask[y])
            data[i, y] = np.interp(xs, xs[good], data[i, y][good])
    return data


def bg_ours(img):
    nint, ny, nx = img.shape
    rows = np.arange(ny)[:, None]
    sel = (rows >= 5) & (rows < 64) & (np.abs(rows - YC) > BG_HW) & np.ones((1, nx), bool)
    A1 = (np.arange(ny) - 32.0)[:, None]
    out = np.empty_like(img)
    for i in range(nint):
        d = img[i]
        w = sel & np.isfinite(d)
        for _ in range(3):
            Wt = w.astype(float)
            s0, s1, s2 = Wt.sum(0), (Wt * A1).sum(0), (Wt * A1**2).sum(0)
            dd = np.where(w, d, 0.0)
            t0, t1 = dd.sum(0), (dd * A1).sum(0)
            det = s0 * s2 - s1**2
            with np.errstate(invalid="ignore", divide="ignore"):
                b = (s2 * t0 - s1 * t1) / det
                m = (s0 * t1 - s1 * t0) / det
            model = b[None, :] + m[None, :] * A1
            res = np.where(w, d - model, np.nan)
            sd = 1.4826 * np.nanmedian(np.abs(res), axis=0)
            w = w & (np.abs(np.nan_to_num(res, nan=1e30)) <= 7 * sd[None, :])
        out[i] = d - model
    return out


def seg(path):
    with fits.open(path, memmap=False) as h:
        sci = np.array(h["SCI"].data, dtype=np.float64)
        dq = np.array(h["DQ"].data)
    sci = bg_ours(interp_flagged(sci, dq))
    box = sci[:, YC - HW : YC + HW + 1, X0:X1].sum(axis=1)
    os.makedirs(OUT, exist_ok=True)
    name = os.path.basename(path).replace(".fits", "")
    np.savez(f"{OUT}/{name}.tmp.npz", box=box)
    os.replace(f"{OUT}/{name}.tmp.npz", f"{OUT}/{name}.npz")


def pkl():
    files = sorted(glob.glob(f"{OUT}/rateints_*.npz"))
    assert len(files) == 14, len(files)
    with open(f"{W}/data.pkl", "rb") as fh:
        S = pickle.load(fh)
    keep = np.logical_not(S["bad_rows"])
    d = np.concatenate([np.load(f)["box"] for f in files])
    assert d.shape == (len(S["uncut_times"]), len(S["wavelengths"])), d.shape
    base = {k: S[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    arm = dict(base, data=clean_pixels(d[keep].copy()), errors=np.ones_like(d[keep]))
    with open(f"{O}/arm_oursbkd.pkl", "wb") as fh:
        pickle.dump(arm, fh)
    print("arm_oursbkd.pkl written", flush=True)


if __name__ == "__main__":
    seg(sys.argv[2]) if sys.argv[1] == "seg" else pkl()
