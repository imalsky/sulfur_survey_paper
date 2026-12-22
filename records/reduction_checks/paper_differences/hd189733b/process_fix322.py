"""HD 189733b F322W2: SPARTA's fixed extraction window.

SPARTA's optimal_extract.py (scratch/nircam_miri_diffs/sparta_src/optimal_extract.py, get_profile and the main loop)
extracts rows Y_CENTER - OPT_EXTRACT_WINDOW to Y_CENTER + OPT_EXTRACT_WINDOW for every column, Y_CENTER 33 and
OPT_EXTRACT_WINDOW 5 for NIRCam (constants.py), i.e. rows 28-38, whatever the trace's curvature. On this visit the
trace centre runs from row 35.6 (2.45 um) to 32.5 (4.0 um), so the window holds only 2-3 rows above the centre at the
blue end. Here: optimal extraction (process_ap322.optimal's weights and 5-sigma rejection) in the fixed rows 28-38
with the median-image profile, against the same with the window centred on the trace (half-height 5), for the eu
and sparta backgrounds.

usage: process_fix322.py SEGFILE OUTDIR
Writes OUTDIR/fix_<seg>.npz with time and s_<bg>_<fix|trace>.
"""
import os
import shutil
import sys
import time as _t

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
import process_ap322 as pa  # noqa: E402
import process_bg322 as pb  # noqa: E402
import process_opt as po  # noqa: E402

Y_CENTER, WIN = 33, 5


def main():
    segfile, outdir = sys.argv[1], sys.argv[2]
    seg = os.path.basename(segfile).split("-")[1].split("_")[0]
    work = os.path.join(outdir, "work_fix_" + seg)
    os.makedirs(work, exist_ok=True)
    t0 = _t.time()
    A, dq, var = po.run_s1(segfile, work)
    with fits.open(segfile) as h:
        it = h["INT_TIMES"].data
        istart, iend = h[0].header["INTSTART"], h[0].header["INTEND"]
    sel = (it["integration_number"] >= istart) & (it["integration_number"] <= iend)
    tmid = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)
    nint = A.shape[0]
    yc = np.load(pa.TRACE)
    static = np.mean((dq & 1) > 0, axis=0) > 0.5
    flag = ((dq & 1) > 0) | static[None]
    spmask = ((dq & ~po.JUMP_DET) > 0) | ~np.isfinite(A)
    im0 = np.where(flag, np.nan, A)
    V = np.median(var, axis=0)
    del var
    img = {"eu": np.empty_like(A), "sparta": np.empty_like(A)}
    for i in range(nint):
        img["eu"][i] = pb.bg_eu(im0[i][None], yc)[0]
        I = po.interp_rows(A[i], spmask[i])
        B = np.nanmedian(I[:, pa.ONEF[0]:pa.ONEF[1]], axis=1)[:, None] + np.median(I[po.BKD_ROWS], axis=0)[None, :]
        img["sparta"][i] = A[i] - B
    cols = np.arange(pb.X0, pb.X1)
    flat_trace = np.full_like(yc, float(Y_CENTER))  # fixed rows 28-38 for every column
    out = {}
    for bg in img:
        out[f"s_{bg}_fix"] = pa.optimal(img[bg], flag, V, flat_trace, cols, WIN)
        out[f"s_{bg}_trace"] = pa.optimal(img[bg], flag, V, yc, cols, WIN)
        print(seg, "extracted", bg, flush=True)
    np.savez(os.path.join(outdir, f"fix_{seg}.npz"), time=tmid, **out)
    shutil.rmtree(work, ignore_errors=True)
    print(seg, f"DONE in {(_t.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
