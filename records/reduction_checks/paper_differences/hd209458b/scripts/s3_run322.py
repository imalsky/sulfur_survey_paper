"""HD 209458b F322W2: Eureka! Stage 3 from the production control file with KEY=VALUE changes, on a calints folder.

Writes s3/<LABEL>/Stage3/S3_*/ with a STAGE3_COMPLETE record (static-flag columns from the same rule as the driver).
usage: s3_run.py LABEL CALDIR NCPU [KEY=VALUE ...]
"""
import glob
import json
import os
import re
import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2/frozen/code/reduction_pipeline")
import reduce as R  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
T = f"{P}/data/inhouse_reductions/HD209458b_F322W2"
H = f"{P}/scratch/overnight/item2"


def setkey(text, key, value):
    new, n = re.subn(rf"(?m)^{key}\s+.*$", f"{key} {value}", text)
    if n != 1:
        raise ValueError(f"{key}: {n} lines")
    return new


def main():
    label, caldir, ncpu = sys.argv[1], sys.argv[2], sys.argv[3]
    from eureka.S3_data_reduction.s3_reduce import reduce

    t = open(glob.glob(f"{T}/ecf/nrcalong/s3/S3_*.ecf")[0]).read()
    top = f"{H}/s3_322/{label}/"
    os.makedirs(f"{top}ecf", exist_ok=True)
    os.makedirs(f"{top}cal", exist_ok=True)
    for f in sorted(glob.glob(f"{caldir}/*calints.fits")):  # inputdir must sit under topdir
        dst = f"{top}cal/{os.path.basename(f)}"
        if not os.path.lexists(dst):
            os.symlink(os.path.realpath(f), dst)
    t = setkey(t, "topdir", top)
    t = setkey(t, "inputdir", "cal/")
    t = setkey(t, "outputdir", "Stage3/")
    t = setkey(t, "ncpu", ncpu)
    for kv in sys.argv[4:]:
        k, v = kv.split("=", 1)
        t = setkey(t, k, v)
    open(f"{top}ecf/S3_hd209458b_f322w2_nrcalong.ecf", "w").write(t)
    before = set(glob.glob(f"{top}Stage3/S3_*"))
    reduce("hd209458b_f322w2_nrcalong", ecf_path=f"{top}ecf/")
    new = set(glob.glob(f"{top}Stage3/S3_*")) - before
    if len(new) != 1:
        raise RuntimeError(new)
    cal = sorted(glob.glob(f"{top}cal/*calints.fits"))
    s = R.load_settings("HD209458b_F322W2", "nrcalong")
    masked = R.static_dq_columns(cal, s["xwindow"], s["ywindow"])
    rec = {"target": "HD209458b_F322W2", "detector": "nrcalong", "stage": 3, "variant": "",
           "stage3_revision": s["stage3_revision"], "masked_columns": masked, "label": label, "changes": sys.argv[4:]}
    run = new.pop()
    open(f"{run}/{R.STAGE3_COMPLETE}", "w").write(json.dumps(rec) + "\n")
    print(f"S3DONE {label} {run} masked {len(masked)}", flush=True)


if __name__ == "__main__":
    main()
