"""Separate calibration from background in the SPARTA F444W run: SPARTA's calibrated images (calibrate.py pass 2,
uncropped rateints) through EXACTLY the extraction of the earlier F444W 'eu' arm (scratch/nircam_miri_diffs/item1/
process_bg.py: flagged pixels NaN, our column-line background beyond 15 rows of the fixed trace out/trace.npy, the
11-row box about that trace with flagged pixels replaced by the scaled median-frame value, columns 738-1999).
Flags here are SPARTA's own: DQ > 0 or non-finite, plus pixels flagged in more than half the integrations.
So arm_oursbkd - arm_eu changes only the calibration (calibrate.py against our Eureka! Stage 1).

seg mode writes work/oursbkd/<rateints name>.npz (box, columns 738-1999). pkl mode joins the segments and also
puts the eu arm in the same data.pkl format (SPARTA's columns 821-1899, SPARTA's bad_rows and clean_pixels; columns
with any non-finite value in either arm are 0 in both), writing arm_oursbkd.pkl and arm_eu.pkl.
usage: oursbkd444.py seg RATEINTS | oursbkd444.py pkl
"""
import glob
import os
import pickle
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1")
from process_bg import X0, X1, bg_eu, box  # noqa: E402

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from sparta_arms import clean_pixels  # noqa: E402

S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444"
OUT = f"{S}/work/oursbkd"
EU = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg"
TRACE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/out/trace.npy"
XMIN, XMAX = 821, 1900


def seg(path):
    with fits.open(path, memmap=False) as h:
        sci = np.array(h["SCI"].data, dtype=np.float64)
        dq = np.array(h["DQ"].data)
    yc = np.load(TRACE)
    flag = (dq > 0) | np.logical_not(np.isfinite(sci))
    static = np.mean(flag, axis=0) > 0.5
    flag = flag | static[None]
    im0 = np.where(flag, np.nan, sci)
    spec, nbad = box(bg_eu(im0, yc), yc, flag)
    os.makedirs(OUT, exist_ok=True)
    name = os.path.basename(path).replace(".fits", "")
    np.savez(f"{OUT}/{name}.tmp.npz", box=spec, nbad=nbad)
    os.replace(f"{OUT}/{name}.tmp.npz", f"{OUT}/{name}.npz")
    print(name, "flagged box pixels", nbad, flush=True)


def pkl():
    files = sorted(glob.glob(f"{OUT}/rateints_*.npz"))
    assert len(files) == 11, len(files)
    with open(f"{S}/work/p2/data.pkl", "rb") as fh:
        Sd = pickle.load(fh)
    keep = np.logical_not(Sd["bad_rows"])
    n, nw = len(Sd["uncut_times"]), len(Sd["wavelengths"])
    assert nw == XMAX - XMIN, nw
    ob = np.concatenate([np.load(f)["box"] for f in files])[:, XMIN - X0 : XMAX - X0]
    ef = sorted(glob.glob(f"{EU}/seg*.npz"))
    assert len(ef) == 11, len(ef)
    eu = np.concatenate([np.load(f)["eu"] for f in ef])[:, XMIN - X0 : XMAX - X0]
    assert ob.shape == eu.shape == (n, nw), (ob.shape, eu.shape, n, nw)
    zero = np.logical_not(np.isfinite(ob).all(axis=0) & np.isfinite(eu).all(axis=0))
    ok = np.logical_not(zero)
    print(f"{ok.sum()} of {ok.size} columns used", flush=True)
    base = {k: Sd[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    for name, d in (("oursbkd", ob), ("eu", eu)):
        dk = d[keep].copy()
        dk[:, zero] = 0.0
        dk[:, ok] = clean_pixels(dk[:, ok].copy())
        with open(f"{S}/arm_{name}.pkl", "wb") as fh:
            pickle.dump(dict(base, data=dk, errors=np.ones_like(dk)), fh)
        print(f"arm_{name}.pkl written", flush=True)


if __name__ == "__main__":
    seg(sys.argv[2]) if sys.argv[1] == "seg" else pkl()
