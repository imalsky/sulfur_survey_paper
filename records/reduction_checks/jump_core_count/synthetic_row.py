"""Mechanism check on real data: add a step to every pixel of one row in one group of one integration, replay at
several core counts and count the JUMP flags in that row.

usage: synthetic_row.py DUMP_PKL INT GROUP STEP_ELECTRONS ROW... -- CORES...
"""

import copy
import pickle
import sys

import numpy as np
from stcal.jump.jump import detect_jumps_data

if __name__ == "__main__":
    argv = sys.argv[1:]
    sep = argv.index("--")
    pkl, integ, grp, step = argv[0], int(argv[1]), int(argv[2]), float(argv[3])
    rows = [int(r) for r in argv[4:sep]]
    cores = [int(c) for c in argv[sep + 1 :]]
    with open(pkl, "rb") as f:
        base = pickle.load(f)
    gain = np.nanmedian(base.gain_2d)
    for r in rows:
        base.data[integ, grp:, r, :] += step / gain  # a step from this group on, in DN
    for n in cores:
        jd = copy.deepcopy(base)
        jd.max_cores = str(n)
        gdq = detect_jumps_data(jd)[0]
        flagged = [int(((gdq[integ, grp, r] & jd.fl_jump) != 0).sum()) for r in rows]
        print(
            f"cores={n}: JUMP pixels in int {integ} group {grp}, rows {rows}: {flagged} of {gdq.shape[-1]} each",
            flush=True,
        )
