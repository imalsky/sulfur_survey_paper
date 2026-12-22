"""F444W (prediction test): Stage 1 of one GJ 3470b F444W segment with Eureka! (production F444W S1 ecf, paths
changed), cached as stage1_cache.py does (pre-flat sci full frame, err/errf/bad rows 0-89, refmask, flat, times).
The segment's uncal (downloaded by this item into f444w_uncal/) is deleted after caching.
usage: f444w_cache.py SEG"""
import glob
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

ITEM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3")
UNCAL = ITEM / "f444w_uncal"
PROD = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F444W")
NROW = 90


def main() -> None:
    seg = int(sys.argv[1])
    out = ITEM / "cache" / "f444w"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    work = ITEM / "work" / f"f444w_seg{seg:03d}"
    if work.exists():
        shutil.rmtree(work)
    (work / "uncal").mkdir(parents=True)
    src = glob.glob(f"{UNCAL}/**/jw01185017001_04103_00001-seg{seg:03d}_nrcalong_uncal.fits", recursive=True)
    assert len(src) == 1, src
    os.symlink(src[0], work / "uncal" / Path(src[0]).name)
    lines = []
    for line in open(PROD / "ecf/nrcalong/s1/S1_gj3470b_f444w_nrcalong.ecf"):
        key = line.split()[0] if line.split() else ""
        if key == "maximum_cores":
            line = "maximum_cores       '3'\n"
        elif key == "ncpu":
            line = "ncpu                3\n"
        elif key == "topdir":
            line = f"topdir              {work}/\n"
        elif key == "isplots_S1":
            line = "isplots_S1          0\n"
        lines.append(line)
    (work / "S1_item3.ecf").write_text("".join(lines))
    from eureka.S1_detector_processing.s1_process import rampfitJWST
    from jwst import datamodels
    from jwst.assign_wcs import AssignWcsStep
    from jwst.flatfield import FlatFieldStep

    rampfitJWST("item3", ecf_path=str(work) + "/")
    ri = glob.glob(f"{work}/nrcalong/Stage1/**/*rateints.fits", recursive=True)
    assert len(ri) == 1, ri
    with datamodels.open(ri[0]) as m:
        sci = np.array(m.data, dtype=np.float32)
        err = np.array(m.err[:, :NROW], dtype=np.float32)
        dq = np.array(m.dq)
        tmid = np.array(m.int_times["int_mid_BJD_TDB"]) - 2400000.5
        m2 = FlatFieldStep.call(AssignWcsStep.call(m))
        fa = np.array(m2.data, dtype=np.float64)
        errf = np.array(m2.err[:, :NROW], dtype=np.float32)
    with np.errstate(all="ignore"):
        flat = np.nanmedian(sci / fa, axis=0).astype(np.float32)
    del fa
    shutil.rmtree(work)
    tmp = out / f"seg{seg:03d}.tmp.npz"
    np.savez(tmp, sci=sci, err=err, errf=errf, bad=(dq[:, :NROW] & 1) > 0, refmask=(dq[0] & (1 << 31)) > 0, time=tmid, flat=flat)
    os.replace(tmp, out / f"seg{seg:03d}.npz")
    os.remove(src[0])
    (out / f"seg{seg:03d}.done").write_text("ok\n")
    print(f"f444w seg {seg}: cached in {time.time() - t0:.0f} s; uncal deleted", flush=True)


if __name__ == "__main__":
    main()
