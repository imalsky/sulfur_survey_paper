"""Is the F322W2 1/f window (columns 1894-2043) illuminated? Per-row profile of its median on our Stage 1 rateints.

usage: rowprof.py SEGFILE... (F322W2 segments; Stage 1 rerun as process_opt.run_s1, nothing kept but the table)
For each row: the time-median of the row median over columns 1894-2043 (flagged pixels NaN), in DN/s and as a
fraction of the trace's box flux per column (median over columns 15-1708 of the 19-row box); and the segment mean
of each row's level with its error, to compare in-transit segments (009, 010) with out-of-transit ones (005, 013).
If the window holds starlight, the level peaks at the trace rows and dips in transit; if it holds only 1/f noise and
bias residuals, it is flat in rows and its in-transit difference is noise.
Writes rowprof_<seg>.csv in logs/.
"""
import os
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope")
import process_bg322 as pb  # noqa: E402
import process_opt as po  # noqa: E402
from fitlib322 import ORBIT, PER, TIME_OFFSET  # noqa: E402

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
for segfile in sys.argv[1:]:
    seg = os.path.basename(segfile).split("-")[1].split("_")[0]
    work = f"{O}/out/work_rowprof_{seg}"
    os.makedirs(work, exist_ok=True)
    A, dq, _ = po.run_s1(segfile, work)
    with fits.open(segfile) as h:
        it = h["INT_TIMES"].data
        istart, iend = h[0].header["INTSTART"], h[0].header["INTEND"]
    sel = (it["integration_number"] >= istart) & (it["integration_number"] <= iend)
    t = np.array(it["int_mid_BJD_TDB"][sel]) - TIME_OFFSET
    flag = (dq & 1) > 0
    im0 = np.where(flag, np.nan, A)
    rowmed = np.nanmedian(im0[:, :, 1894:2044], axis=2)  # (nint, ny)
    yc = np.load(f"{O}/out/trace.npy")
    cols = np.arange(15, 1709)
    rr = np.round(yc[cols]).astype(int)[None, :] + np.arange(-9, 10)[:, None]
    box = np.nansum(np.nanmedian(im0, axis=0)[rr, cols[None, :]], axis=0)
    F = np.median(box)
    hrs = ((t - ORBIT["t0"]) / PER + 0.5) % 1 - 0.5
    hrs = hrs * PER * 24
    intr, oot = np.abs(hrs) < 0.5, np.abs(hrs) > 1.2
    out = pd.DataFrame({"row": np.arange(rowmed.shape[1]), "level_DNs": np.nanmedian(rowmed, axis=0)})
    out["level_over_boxflux_per_col_ppm"] = out.level_DNs / F * 1e6
    out["star_profile_frac"] = np.nanmedian(np.nanmedian(im0, axis=0)[:, 600:1400], axis=1) / F
    out["mean_level_DNs"] = np.nanmean(rowmed, axis=0)
    out["mean_level_err"] = np.nanstd(rowmed, axis=0) / np.sqrt(rowmed.shape[0])
    out["box_flux_DNs"] = F
    out["hours_from_mid"] = float(np.mean(hrs))
    print(seg, "in-transit", int(intr.sum()), "out", int(oot.sum()), "box flux per column (DN/s)", round(F, 1))
    print(out.round(4).to_string())
    out.to_csv(f"{O}/logs/rowprof_{seg}.csv", index=False)
    import shutil
    shutil.rmtree(work, ignore_errors=True)
