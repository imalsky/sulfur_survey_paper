"""Our Stage 1 arm 'eu' of Test 2 (out/seg*.npz: Eureka! S1 rateints, our background beyond 14 rows, box half-width 9
about the fitted trace, columns 15-1708) in SPARTA's data.pkl format (columns 4-1644, SPARTA's bad_rows and
clean_pixels), so boot_sparta.py can pair it against the SPARTA-calibration arm. Columns 4-14 have no eu value and
are set to 0 in both pickles (so bin 2.40-2.45 um sums the same 40 columns in each).
usage: eu_to_pkl.py
"""
import glob
import pickle
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
from sparta_arms import O, W, clean_pixels  # noqa: E402

E = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/out"


def main():
    with open(f"{W}/data.pkl", "rb") as fh:
        S = pickle.load(fh)
    keep = np.logical_not(S["bad_rows"])
    files = sorted(glob.glob(f"{E}/seg*.npz"))
    assert len(files) == 14, len(files)
    eu = np.concatenate([np.load(f)["eu"] for f in files])  # columns 15..1708
    n = len(S["uncut_times"])
    assert eu.shape[0] == n, eu.shape
    d = np.zeros((n, len(S["wavelengths"])))
    d[:, 15 - 4 :] = eu[:, : 1645 - 15]
    base = {k: S[k] for k in ("uncut_times", "uncut_x", "uncut_y", "wavelengths", "times", "x", "y", "bad_rows")}
    # columns with any non-finite eu value (flagged columns; fit322.py drops them too) are 0 in both pickles
    zero = np.logical_not(np.isfinite(d).all(axis=0))
    zero[: 15 - 4] = True
    d[:, zero] = 0.0
    ok = np.logical_not(zero)
    print(f"{ok.sum()} of {ok.size} columns used", flush=True)
    with open(f"{O}/arm_eu.pkl", "wb") as fh:
        dk = d[keep].copy()
        dk[:, ok] = clean_pixels(dk[:, ok].copy())
        pickle.dump(dict(base, data=dk, errors=np.ones_like(dk)), fh)
    with open(f"{O}/arm_oursbkd.pkl", "rb") as fh:
        A = pickle.load(fh)
    A["data"] = np.asarray(A["data"]).copy()
    A["data"][:, zero] = 0.0
    with open(f"{O}/arm_oursbkd_c15.pkl", "wb") as fh:
        pickle.dump(A, fh)
    print("arm_eu.pkl and arm_oursbkd_c15.pkl written", flush=True)


if __name__ == "__main__":
    main()
