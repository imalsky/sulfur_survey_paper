"""Row-by-row test: Eureka! Stage 3 of one visit from the production control file, one arm.

Arms:
  ctrl : production settings unchanged.
  rowa : Eureka!'s own bg_row_by_row (with one repair, below) = True with bg_x1, bg_x2 from rowcfg (s3_reduce.py:289-294 runs it on the
         untrimmed frames, then sets bg_deg = None, which SKIPS the column-by-column background later, :396 and
         background.py:39-44: this arm has no column background). Repair: Eureka! 1.4 runs the row fit (s3_reduce.py:289)
         before it masks non-finite pixels (:305-318) and DQ DO_NOT_USE pixels (:323-324), so one NaN among the
         fitted columns makes the row's background NaN; unrepaired, 100% of the flux was NaN. Here the mask is set
         from those two rules as the file is read, which the later masking would set anyway.
  rowb : the per-integration, per-row median of the unlit columns [c0, c1) (DQ DO_NOT_USE and non-finite pixels
         left out) subtracted from every column of the Stage 2 frame as it is read, before anything else in Stage 3;
         then production Stage 3 unchanged (its column background included).
Writes <R>/<target>/s3/<set>_<arm>/Stage3/S3_*/ with a STAGE3_COMPLETE record (static-flag columns from the
driver's rule).
usage: s3arm.py TARGET SET ARM CALDIR NCPU
"""
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rowcfg import FROZEN, P, R, VISITS  # noqa: E402

sys.path.insert(0, f"{FROZEN}/code/reduction_pipeline")
import reduce as RD  # noqa: E402


def setkey(text, key, value):
    new, n = re.subn(rf"(?m)^{key}\s+.*$", f"{key} {value}", text)
    if n != 1:
        raise ValueError(f"{key}: {n} lines")
    return new


def patch_rowb(c0, c1):
    from eureka.S3_data_reduction import nircam
    orig = nircam.read

    def read(filename, data, meta, log):
        data, meta, log = orig(filename, data, meta, log)
        f = data["flux"].values
        dq = data["dq"].values
        sub = np.where((dq[:, :, c0:c1] & 1) == 0, f[:, :, c0:c1], np.nan)
        sub = np.where(np.isfinite(sub), sub, np.nan)
        lev = np.nanmedian(sub, axis=2)
        lev = np.where(np.isfinite(lev), lev, 0.0)
        data["flux"].values = f - lev[:, :, None]
        log.writelog(f"  rowb: row median of columns {c0}-{c1 - 1} subtracted; median |level| "
                     f"{np.median(np.abs(lev)):.4g}")
        return data, meta, log

    nircam.read = read


def patch_rowa_mask():
    from eureka.S3_data_reduction import nircam
    orig = nircam.read

    def read(filename, data, meta, log):
        data, meta, log = orig(filename, data, meta, log)
        bad = np.logical_not(np.isfinite(data["flux"].values)) | ((data["dq"].values & 1) == 1)
        data["mask"].values = data["mask"].values | bad
        log.writelog(f"  rowa: {bad.mean():.4%} of pixels masked before the row fit")
        return data, meta, log

    nircam.read = read


def main():
    target, setname, arm, caldir, ncpu = sys.argv[1:6]
    v = VISITS[target]
    from eureka.S3_data_reduction.s3_reduce import reduce
    T = f"{P}/data/inhouse_reductions/{target}"
    t = open(glob.glob(f"{T}/ecf/nrcalong/s3/S3_*.ecf")[0]).read()
    label = f"{setname}_{arm}"
    top = f"{R}/{target}/s3/{label}/"
    os.makedirs(f"{top}ecf", exist_ok=True)
    os.makedirs(f"{top}cal", exist_ok=True)
    for f in sorted(glob.glob(f"{caldir}/*calints.fits")):
        dst = f"{top}cal/{os.path.basename(f)}"
        if not os.path.lexists(dst):
            os.symlink(os.path.realpath(f), dst)
    t = setkey(t, "topdir", top)
    t = setkey(t, "inputdir", "cal/")
    t = setkey(t, "outputdir", "Stage3/")
    t = setkey(t, "ncpu", ncpu)
    if arm == "rowa":
        t = setkey(t, "bg_row_by_row", "True")
        t = setkey(t, "bg_x1", str(v["rowa"][0]))
        t = setkey(t, "bg_x2", str(v["rowa"][1]))
        patch_rowa_mask()
    elif arm == "rowb":
        patch_rowb(*v["unlit"])
    elif arm != "ctrl":
        raise ValueError(arm)
    name = os.path.basename(glob.glob(f"{T}/ecf/nrcalong/s3/S3_*.ecf")[0])
    open(f"{top}ecf/{name}", "w").write(t)
    before = set(glob.glob(f"{top}Stage3/S3_*"))
    reduce(name[3:-4], ecf_path=f"{top}ecf/")
    new = set(glob.glob(f"{top}Stage3/S3_*")) - before
    if len(new) != 1:
        raise RuntimeError(new)
    cal = sorted(glob.glob(f"{top}cal/*calints.fits"))
    s = RD.load_settings(target, "nrcalong")
    masked = RD.static_dq_columns(cal, s["xwindow"], s["ywindow"])
    rec = {"target": target, "detector": "nrcalong", "stage": 3, "variant": "",
           "stage3_revision": s["stage3_revision"], "masked_columns": masked, "label": label, "arm": arm}
    run = new.pop()
    open(f"{run}/{RD.STAGE3_COMPLETE}", "w").write(json.dumps(rec) + "\n")
    print(f"S3DONE {label} {run} masked {len(masked)}", flush=True)


if __name__ == "__main__":
    main()
