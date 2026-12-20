"""Write one Stage 5 control-file folder per channel for the common-mode arm of GJ3470b_F322W2.

Each folder copies the production chunk's saved files (ecf/nrcalong/s5_<grid>/chunkNN) and changes only:
topdir (scratch), outputdir (one folder per channel), skip_channels (all but that channel), run_myfuncs
(+ common_mode), common_mode_file and common_mode_name (Eureka! 1.4 CommonModeModel: the production white-light
fit's residuals), and the parameter file gets cm1 free (linear scaling; cm2 left at its 0 default).
Seed of a channel = production seed of its chunk (1000 + chunk).

usage: make_ecfs.py NSTEPS NBURN OUTROOT [CHANNELS_SPEC]   (CHANNELS_SPEC e.g. sci:0 for a smoke test)
"""
import glob
import re
import sys
from pathlib import Path

import numpy as np

PROD = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F322W2")
ARM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_tests/cm_arm")
TOPDIR = ARM / "GJ3470b_F322W2"
LABEL = "gj3470b_f322w2_nrcalong"
CM_FILE = glob.glob(str(PROD / "nrcalong/Stage5_white/S5_*/ap9_bg14/*Table_Save_white.txt"))
assert len(CM_FILE) == 1, CM_FILE
CM_FILE = CM_FILE[0]
CM1_LINE = "\n# Common mode (Eureka! 1.4 CommonModeModel): 1 + cm1 * (white-light residual - mean), cm1 free.\n" \
           "cm1          1.0      'free'      -10      10      U\n"


def set_key(text: str, key: str, value: str) -> str:
    new, n = re.subn(rf"(?m)^{key}\s.*$", f"{key} {value}", text)
    if n != 1:
        raise ValueError(f"{key}: {n} lines")
    return new


def main() -> None:
    nsteps, nburn, outroot = sys.argv[1], sys.argv[2], sys.argv[3]
    only = sys.argv[4] if len(sys.argv) > 4 else None
    jobs = []
    for grid in ("sci", "pub"):
        nch = len(np.atleast_2d(np.loadtxt(TOPDIR / "nrcalong" / f"bins_{grid}.txt")))
        for chunk_dir in sorted((PROD / "ecf/nrcalong" / f"s5_{grid}").glob("chunk*")):
            k = int(chunk_dir.name[5:])
            ecf = (chunk_dir / f"S5_{LABEL}.ecf").read_text()
            epf = (chunk_dir / "S5_fit_par.epf").read_text()
            skip = eval(re.search(r"(?m)^skip_channels (.*)$", ecf).group(1))
            mine = [c for c in range(nch) if c not in skip]
            for ch in mine:
                if only and only != f"{grid}:{ch}":
                    continue
                out = ARM / "ecf" / outroot / grid / f"ch{ch:03d}"
                out.mkdir(parents=True, exist_ok=True)
                e = set_key(ecf, "topdir", str(TOPDIR) + "/")
                e = set_key(e, "outputdir", f"nrcalong/{outroot}_{grid}/chunk_ch{ch:03d}/")
                e = set_key(e, "skip_channels", str([c for c in range(nch) if c != ch]))
                e = set_key(e, "run_myfuncs", "[batman_tr,polynomial,common_mode]")
                e = set_key(e, "run_nsteps", nsteps)
                e = set_key(e, "run_nburn", nburn)
                e += f"\ncommon_mode_file {CM_FILE}\ncommon_mode_name residuals\n"
                (out / f"S5_{LABEL}.ecf").write_text(e)
                (out / "S5_fit_par.epf").write_text(epf + CM1_LINE)
                jobs.append(f"{grid} {ch} {1000 + k} {out}")
    (ARM / "ecf" / outroot / "jobs.txt").write_text("\n".join(jobs) + "\n")
    print(len(jobs), "jobs")


if __name__ == "__main__":
    main()
