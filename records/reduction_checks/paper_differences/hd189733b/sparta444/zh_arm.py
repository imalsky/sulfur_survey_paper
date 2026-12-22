"""The other order of the split: SPARTA's background on OUR calibration. Test 1's arms on our Eureka! Stage 1
(scratch/nircam_miri_diffs/item1/outbg): zh (paper reading: row median of columns 4-599, then column median of rows
4-10, 57-63) and sparta_coded (col_zh - rowoff_box, as Test 1), the same fixed-trace box as eu, in data.pkl format
with SPARTA's bad_rows and clean_pixels and the columns arm_eu.pkl leaves out set to 0.
usage: zh_arm.py   (after oursbkd444.py pkl)
"""
import glob
import pickle
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from sparta_arms import clean_pixels  # noqa: E402

S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444"
EU = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg"
X0, XMIN, XMAX = 738, 821, 1900


def main():
    with open(f"{S}/work/p2/data.pkl", "rb") as fh:
        Sd = pickle.load(fh)
    keep = np.logical_not(Sd["bad_rows"])
    with open(f"{S}/arm_eu.pkl", "rb") as fh:
        zero = np.all(pickle.load(fh)["data"] == 0.0, axis=0)
    segs = [np.load(f) for f in sorted(glob.glob(f"{EU}/seg*.npz"))]
    assert len(segs) == 11
    tt = np.concatenate([s["time"] for s in segs])
    assert np.max(np.abs(tt - np.asarray(Sd["uncut_times"]))) * 86400 < 0.01
    base = {k: Sd[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    arms = {"zh": np.concatenate([s["zh"] for s in segs]),
            "sparta_coded": np.concatenate([s["col_zh"] - s["rowoff_box"] for s in segs])}
    for name, d in arms.items():
        dk = d[:, XMIN - X0 : XMAX - X0][keep].copy()
        bad = zero | np.logical_not(np.isfinite(dk).all(axis=0))
        dk[:, bad] = 0.0
        dk[:, np.logical_not(bad)] = clean_pixels(dk[:, np.logical_not(bad)].copy())
        with open(f"{S}/arm_{name}.pkl", "wb") as fh:
            pickle.dump(dict(base, data=dk, errors=np.ones_like(dk)), fh)
        print(name, "written; zeroed columns", int(bad.sum()), flush=True)


if __name__ == "__main__":
    main()
