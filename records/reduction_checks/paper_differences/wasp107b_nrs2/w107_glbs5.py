"""WASP-107b G395H NRS2 (1224/3): Eureka! Stages 1-4 with the group-level background subtraction off in Stage 1, and
Stage 3 with and without background subtraction; everything else our production control files.

Generalised copy: env DET (nrs1|nrs2) and S1VAR (prod|glbsoff); outputs in red_<DET>_<S1VAR>/.
usage: w107_glbs2.py s1 | s2 noflat | s3 NAME noflat | s4 NAME_noflat ours
"""

import glob
import re
import shutil
import sys
from pathlib import Path
import os

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
FROZEN = f"{PAPER}/scratch/nirspec_slopes/frozen/code/reduction_pipeline"
sys.path.insert(0, FROZEN)
import reduce as R  # noqa: E402  (frozen copy: repairs only)

DET = os.environ["DET"]
S1VAR = os.environ["S1VAR"]
TOP = Path(f"{PAPER}/scratch/overnight/w107b_nrs2/redC_{DET}_{S1VAR}")
PROD_ECF = Path(f"{PAPER}/data/inhouse_reductions/WASP-107b_G395H/ecf/{DET}")
NCPU = int(os.environ.get("NCPU_EUREKA", "4"))

S1_VARS = {"prod": {}, "glbsoff": {"grouplevel_bg": "False"}, "mask4": {"expand_mask": "4"}, "mask12": {"expand_mask": "12"}, "glbsoff_nojump": {"grouplevel_bg": "False", "skip_jump": "True"}}  # variant: no group-level background (1/f) subtraction, as the MAST x1dints
S3_THEIRS = {"bg_thresh": "[3,3]", "p3thresh": "3", "median_thresh": "3", "window_len": "3", "p7thresh": "5",
             "expand": "5", "spec_hw": "3", "bg_hw": "8", "bg_method": "median", "bg_deg": "0", "dqmask": "True"}
S3_VARIANTS = {
    "ours": {},
    "bgoff": {"bg_deg": "None"},
    "bgoff_hw3": {"bg_deg": "None", "spec_hw": "3"},
    "theirs": S3_THEIRS,
    "theirs_expand1": {**S3_THEIRS, "expand": "1"},
    "theirs_p7_60": {**S3_THEIRS, "p7thresh": "60"},
    "theirs_hw4": {**S3_THEIRS, "spec_hw": "4"},
    "theirs_bghw6": {**S3_THEIRS, "bg_hw": "6"},
    "theirs_bghw12": {**S3_THEIRS, "bg_hw": "12"},
    "ours_expand5": {"expand": "5"},
    "ours_p7_5": {"p7thresh": "5"},
    "theirs_norep": S3_THEIRS,
    "theirs_bghw4": {**S3_THEIRS, "bg_hw": "4"},
    "theirs_bghw5": {**S3_THEIRS, "bg_hw": "5"},
}
NO_REPAIR = {"theirs_norep"}  # stock Eureka! 1.4 Stage 3, as their product was made
S4_VARIANTS = {"ours": {}, "theirs": {"sigma": "3", "box_width": "10"}, "nomask": {"mask_columns": "[]"},
               "theirs_nomask": {"sigma": "3", "box_width": "10", "mask_columns": "[]"}}


def edit(src: Path, dst: Path, changes: dict) -> None:
    """Copy a control file, replacing the value of each named key (the key must be present)."""
    lines = Path(src).read_text().splitlines()
    seen = set()
    for i, ln in enumerate(lines):
        m = re.match(r"^(\S+)(\s+)(.*)$", ln)
        if m and m.group(1) in changes:
            lines[i] = f"{m.group(1)}{m.group(2)}{changes[m.group(1)]}"
            seen.add(m.group(1))
    missing = set(changes) - seen
    if missing:
        raise KeyError(f"{src}: keys not found {missing}")
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("\n".join(lines) + "\n")


def only(pattern: str) -> str:
    hits = sorted(glob.glob(pattern))
    if len(hits) != 1:
        raise RuntimeError(f"{pattern}: {len(hits)} matches")
    return hits[0]


def main() -> None:
    R.require_repaired_eureka()
    step = sys.argv[1]
    if step == "s1":
        from eureka.S1_detector_processing.s1_process import rampfitJWST

        ecf = TOP / "ecf/s1"
        edit(only(f"{PROD_ECF}/s1/*.ecf"), ecf / f"S1_wasp107b_g395h_{DET}.ecf",
             {**S1_VARS[S1VAR], "maximum_cores": f"'{NCPU}'", "ncpu": str(NCPU), "topdir": f"{TOP}/",
              "inputdir": "uncal/", "outputdir": "Stage1/"})
        rampfitJWST(f"wasp107b_g395h_{DET}", ecf_path=f"{ecf}/")
    elif step == "s2":
        from eureka.S2_calibrations.s2_calibrate import calibrateJWST

        var = sys.argv[2]
        flat = {"noflat": "True", "flat": "False"}[var]
        s1dir = Path(only(f"{TOP}/Stage1/S1_*")).relative_to(TOP)
        ecf = TOP / f"ecf/s2_{var}"
        edit(only(f"{PROD_ECF}/s2/*.ecf"), ecf / f"S2_wasp107b_g395h_{DET}.ecf",
             {"skip_flat_field": flat, "skip_photom": flat, "topdir": f"{TOP}/", "inputdir": f"{s1dir}/",
              "outputdir": f"Stage2_{var}/"})
        calibrateJWST(f"wasp107b_g395h_{DET}", ecf_path=f"{ecf}/")
    elif step == "s3":
        from eureka.S3_data_reduction.s3_reduce import reduce

        name, s2var = sys.argv[2], sys.argv[3]
        s2dir = Path(only(f"{TOP}/Stage2_{s2var}/S2_*")).relative_to(TOP)
        ecf = TOP / f"ecf/s3_{name}_{s2var}"
        edit(only(f"{PROD_ECF}/s3/*.ecf"), ecf / f"S3_wasp107b_g395h_{DET}.ecf",
             {**S3_VARIANTS[name], "ncpu": str(NCPU), "topdir": f"{TOP}/", "inputdir": f"{s2dir}/",
              "outputdir": f"Stage3_{name}_{s2var}/"})
        if name not in NO_REPAIR:
            R.repair_gain_map_cut()
            R.repair_median_frame_clip()
        reduce(f"wasp107b_g395h_{DET}", ecf_path=f"{ecf}/")
    elif step == "s4":
        from eureka.S4_generate_lightcurves.s4_genLC import genlc
        from ld_repairs import repair_ld_bands, repair_ld_integration

        name = sys.argv[2]
        s4var = sys.argv[3] if len(sys.argv) > 3 else "ours"
        s3dir = Path(only(f"{TOP}/Stage3_{name}/S3_*")).relative_to(TOP)
        ecf = TOP / f"ecf/s4_{name}_{s4var}"
        prod = Path(only(f"{PROD_ECF}/s4_pub/S4_*.ecf"))
        ldfile = ecf / "S4_mps1_interpolated_intensity.txt"
        edit(prod, ecf / prod.name,
             {**S4_VARIANTS[s4var], "topdir": f"{TOP}/", "inputdir": f"{s3dir}/",
              "outputdir": f"Stage4_{name}_{s4var}/",
              "wave_input": f"{PAPER}/data/inhouse_reductions/WASP-107b_G395H/{DET}/bins_pub.txt",
              "exotic_ld_direc": f"{PAPER}/data/reduction_reference_files/exotic_ld_data",
              "custom_si_grid": str(ldfile)})
        shutil.copy(PROD_ECF / "s4_pub" / ldfile.name, ldfile)
        repair_ld_bands()
        repair_ld_integration()
        genlc(f"wasp107b_g395h_{DET}", ecf_path=f"{ecf}/")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
