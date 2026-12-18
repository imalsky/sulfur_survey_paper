"""Replay stcal detect_jumps_data on a dumped JumpData at several core counts and compare the JUMP flags with 1 core.

usage: replay.py DUMP_PKL NINTS_CUT(0=all) TRACE_ROW_LO TRACE_ROW_HI CORES...
Prints, per core count: slices used, pixel-groups whose JUMP bit differs from 1 core, on the trace rows and off,
and pixels whose ramp-level DQ (OR over groups) differs. Also the slice-independence margins:
(a) the largest fraction of one row flagged JUMP or DO_NOT_USE in any (integration, group) after the 1-core run;
(b) rows that are all DO_NOT_USE in some group while the whole frame is not.
"""

import copy
import pickle
import sys
import time

import numpy as np
from stcal.jump.jump import detect_jumps_data
from stcal.multiprocessing import compute_num_cores

if __name__ == "__main__":
    pkl, cut, rlo, rhi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    cores = [int(c) for c in sys.argv[5:]]
    with open(pkl, "rb") as f:
        base = pickle.load(f)
    if cut:
        base.data = base.data[:cut].copy()
        base.gdq = base.gdq[:cut].copy()
    nints, ngroups, nrows, ncols = base.data.shape
    print(f"{pkl} nints={nints} ngroups={ngroups} rows={nrows} cols={ncols} trace rows {rlo}-{rhi}", flush=True)
    dnu, jump = base.fl_dnu, base.fl_jump

    # (b) on the input gdq: per-row all-DNU groups versus whole-frame all-DNU groups
    row_all_dnu = np.all(base.gdq & dnu != 0, axis=3)  # (nints, ngroups, nrows)
    frame_all_dnu = np.all(row_all_dnu, axis=2)
    rows_only = row_all_dnu & ~frame_all_dnu[:, :, None]
    print(
        f"(b) input: (int,group,row) all-DNU where the frame is not: {int(rows_only.sum())}; "
        f"rows involved: {sorted(set(np.nonzero(rows_only)[2].tolist()))[:20]}",
        flush=True,
    )

    results = {}
    for n in cores:
        jd = copy.deepcopy(base)
        jd.max_cores = str(n)
        t0 = time.time()
        gdq, pdq, ncr, next_ = detect_jumps_data(jd)
        nsl = compute_num_cores(str(n), nrows, __import__("multiprocessing").cpu_count())
        results[n] = (gdq & jump) != 0
        print(
            f"cores={n} slices={nsl} yinc={nrows // nsl} n_crs={ncr} flagged pixel-groups={int(results[n].sum())} "
            f"time={time.time() - t0:.1f}s",
            flush=True,
        )
        if n == cores[0]:
            frac = ((gdq & (jump | dnu)) != 0).mean(axis=3)  # (nints, ngroups, nrows)
            i, g, r = np.unravel_index(np.argmax(frac[:, 1:]), frac[:, 1:].shape)
            print(
                f"(a) {n} core(s): largest fraction of one row JUMP|DNU in one group: {frac[:, 1:].max():.4f} "
                f"(int {i}, group {g + 1}, row {r}); rows above 0.5: {int((frac[:, 1:] > 0.5).sum())}",
                flush=True,
            )
    ref = results[cores[0]]
    tr = np.zeros(nrows, bool)
    tr[rlo : rhi + 1] = True
    for n in cores[1:]:
        d = ref ^ results[n]
        pix = np.any(d, axis=1)  # (nints, nrows, ncols): ramp-level difference
        print(
            f"cores {cores[0]} vs {n}: differing pixel-groups {int(d.sum())} (trace rows {int(d[:, :, tr].sum())}, "
            f"off {int(d[:, :, ~tr].sum())}); differing pixel-integrations {int(pix.sum())}; "
            f"only at {cores[0]}: {int((ref & ~results[n]).sum())}, only at {n}: {int((results[n] & ~ref).sum())}",
            flush=True,
        )
        if d.any():
            rr = np.nonzero(d)[2]
            print(f"   rows of the differences: {np.unique(rr, return_counts=True)}", flush=True)
