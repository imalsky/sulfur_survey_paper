"""Rerun one Eureka! 1.4 stage of the production WASP-96b reduction in this scratch folder, with optional overrides.

The control file is the production one saved in data/inhouse_reductions/WASP-96b/ecf/<det>/s<n>/, with topdir,
inputdir, outputdir and the CPU count rewritten; KEY=VALUE arguments replace further lines. Stage 3 installs the two
repairs of code/reduction_pipeline/reduce.py, as the production run does.
usage: eu_run.py DET STAGE NAME INPUTDIR NCPU [KEY=VALUE ...]
  NAME      the run's folder under eu/<det>/ (Stage<n>_<NAME>)
  INPUTDIR  relative to eu/ (e.g. uncal/ or nrs1/Stage1_ctrl/S1_.../)
"""
import os
import re
import sys
from pathlib import Path

P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")


def main():
    EU = P / "scratch/overnight/wasp96b/eu"
    DET, STAGE, NAME, INPUTDIR, NCPU = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
    over = dict(a.split("=", 1) for a in sys.argv[6:])
    label = f"wasp96b_{DET}"
    src = P / f"data/inhouse_reductions/WASP-96b/ecf/{DET}/s{STAGE}/S{STAGE}_{label}.ecf"
    text = src.read_text()
    over.update(topdir=str(EU) + "/", inputdir=INPUTDIR, outputdir=f"{DET}/Stage{STAGE}_{NAME}/")
    if STAGE == 1:
        over.update(maximum_cores=f"'{NCPU}'", ncpu=NCPU)
    if STAGE == 3:
        over.update(ncpu=NCPU)
    for k, v in over.items():
        text, n = re.subn(rf"(?m)^{k}\s+.*$", f"{k}    {v}", text)
        if n != 1:
            raise SystemExit(f"{src}: key {k} found {n} times")
    ecf_dir = EU / "ecf" / NAME / DET / f"s{STAGE}"
    ecf_dir.mkdir(parents=True, exist_ok=True)
    (ecf_dir / src.name).write_text(text)
    sys.path.insert(0, str(P / "code/reduction_pipeline"))
    import reduce as R  # noqa: E402

    R.require_repaired_eureka()
    if STAGE == 3 and os.environ.get("NOREPAIR") != "1":  # NOREPAIR=1: stock Eureka! 1.4 Stage 3
        R.repair_gain_map_cut()
        R.repair_median_frame_clip()
    import importlib  # noqa: E402

    modname, func = R.STAGE_FUNCS[STAGE]
    getattr(importlib.import_module(modname), func)(label, ecf_path=str(ecf_dir) + "/")
    (EU / DET / f"Stage{STAGE}_{NAME}" / "DONE").write_text("ok\n")
    print("DONE", DET, STAGE, NAME, flush=True)


if __name__ == "__main__":  # Stage 1 ramp fitting spawns workers that re-import this file
    main()
