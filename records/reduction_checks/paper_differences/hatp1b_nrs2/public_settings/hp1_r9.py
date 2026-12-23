"""HAT-P-1b NRS2 (5924/8): Eureka! Stages 1-4 with Ashtari et al. 2026's Fig. A1 NRS2 settings, on our uncal.

usage (HP1_TOP=<tree> [S1_SET="key=value ..."]): hp1_r7.py STEP [VARIANT]
  s1                      their Stage 1 (jump 5, GLBS bg_deg 0, bg_method std, p3thresh 3, window_len 3, expand_mask 7)
  s2 {noflat,flat}        our Stage 2 (flat and photom skipped) or theirs (flat-fielding and unit conversion done)
  s3 NAME S2VAR           Stage 3 variant NAME (see S3_VARIANTS) on Stage 2 output S2VAR
  s4 NAME [S4VAR]         Stage 4 on the pub grid of S3 run NAME; S4VAR 'ours' (sigma 5, box 5) or 'theirs' (3, 10)
Our production control files (data/inhouse_reductions/HAT-P-1b/ecf/nrs2) are the base; only the named keys change.
"""

import glob
import os
import re
import shutil
import sys
from pathlib import Path

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
FROZEN = f"{PAPER}/scratch/nirspec_slopes/frozen/code/reduction_pipeline"
sys.path.insert(0, FROZEN)
import reduce as R  # noqa: E402  (frozen copy: repairs only)

TOP = Path(os.environ["HP1_TOP"])  # one tree per Stage 1 variant
S1_EXTRA = dict(kv.split("=", 1) for kv in os.environ.get("S1_SET", "").split() if kv)  # Stage 1 keys changed
PROD_ECF = Path(f"{PAPER}/data/inhouse_reductions/HAT-P-1b/ecf/nrs2")
NCPU = int(os.environ.get("NCPU_EUREKA", "4"))

S1_THEIRS = {"jump_rejection_threshold": "5.0", "bg_method": "std", "p3thresh": "3", "window_len": "3",
             "expand_mask": "7"}
S3_THEIRS = {"bg_thresh": "[3,3]", "p3thresh": "3", "median_thresh": "3", "window_len": "3", "p7thresh": "5",
             "expand": "5", "spec_hw": "3", "bg_hw": "8", "bg_method": "median", "bg_deg": "0", "dqmask": "True"}
S3_VARIANTS = {
    "ours": {},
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
S3_VARIANTS.update({
    "theirs_bghw3": {**S3_THEIRS, "bg_hw": "3"},
    "theirs_norep_bghw4": {**S3_THEIRS, "bg_hw": "4"},
    "theirs_norep_bghw3": {**S3_THEIRS, "bg_hw": "3"},
    "ours_norep": {},
    "ours_hw3": {"spec_hw": "3"},
    "ours_hw5": {"spec_hw": "5"},
    "ours_nocurv": {"curvature": "None"},
    "ours_bghw6": {"bg_hw": "6"},
    "ours_bghw10": {"bg_hw": "10"},
    "ours_bias": {},
    "theirs_norep_bghw6": {**S3_THEIRS, "bg_hw": "6"},
    # the windows the authors' optimizer sets for NRS2 SUB2048 (Eureka! run_eureka_optimization_nirspec_G395H.py:246,256)
    "theirs_norep_win": {**S3_THEIRS, "ywindow": "[0, 32]", "xwindow": "[5, 2028]"},
})
NO_REPAIR = {"theirs_norep_win", "theirs_norep_bghw6", "theirs_norep", "theirs_norep_bghw4", "theirs_norep_bghw3", "ours_norep"}  # stock Eureka! 1.4 Stage 3, as their product was made
# one-key scan: leave one of their Stage 3 keys out (back to production) or add one to production; all stock (no repairs)
S3_DIFF = ["bg_thresh", "p3thresh", "median_thresh", "window_len", "p7thresh", "expand", "spec_hw"]
for _k in S3_DIFF:
    S3_VARIANTS[f"loo_{_k}"] = {kk: vv for kk, vv in S3_THEIRS.items() if kk != _k}
    S3_VARIANTS[f"add_{_k}"] = {_k: S3_THEIRS[_k]}
    NO_REPAIR.add(f"loo_{_k}")
    NO_REPAIR.add(f"add_{_k}")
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
        edit(only(f"{PROD_ECF}/s1/*.ecf"), ecf / "S1_hatp1b_nrs2.ecf",
             {"maximum_cores": f"'{NCPU}'", "ncpu": str(NCPU), "topdir": f"{TOP}/",
              "inputdir": "uncal/", "outputdir": "Stage1/", **S1_EXTRA})
        rampfitJWST("hatp1b_nrs2", ecf_path=f"{ecf}/")
    elif step == "s2":
        from eureka.S2_calibrations.s2_calibrate import calibrateJWST

        var = sys.argv[2]
        flat = {"noflat": "True", "flat": "False"}[var]
        s1dir = Path(only(f"{TOP}/Stage1/S1_*")).relative_to(TOP)
        ecf = TOP / f"ecf/s2_{var}"
        edit(only(f"{PROD_ECF}/s2/*.ecf"), ecf / "S2_hatp1b_nrs2.ecf",
             {"skip_flat_field": flat, "skip_photom": flat, "topdir": f"{TOP}/", "inputdir": f"{s1dir}/",
              "outputdir": f"Stage2_{var}/"})
        calibrateJWST("hatp1b_nrs2", ecf_path=f"{ecf}/")
    elif step == "s3":
        from eureka.S3_data_reduction.s3_reduce import reduce

        name, s2var = sys.argv[2], sys.argv[3]
        s2dir = Path(only(f"{TOP}/Stage2_{s2var}/S2_*")).relative_to(TOP)
        ecf = TOP / f"ecf/s3_{name}_{s2var}"
        edit(only(f"{PROD_ECF}/s3/*.ecf"), ecf / "S3_hatp1b_nrs2.ecf",
             {**S3_VARIANTS[name], "ncpu": str(NCPU), "topdir": f"{TOP}/", "inputdir": f"{s2dir}/",
              "outputdir": f"Stage3_{name}_{s2var}/"})
        if name not in NO_REPAIR:
            R.repair_gain_map_cut()
            R.repair_median_frame_clip()
        reduce("hatp1b_nrs2", ecf_path=f"{ecf}/")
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
              "wave_input": f"{PAPER}/data/inhouse_reductions/HAT-P-1b/nrs2/bins_pub.txt",
              "exotic_ld_direc": f"{PAPER}/data/reduction_reference_files/exotic_ld_data",
              "custom_si_grid": str(ldfile)})
        shutil.copy(PROD_ECF / "s4_pub" / ldfile.name, ldfile)
        repair_ld_bands()
        repair_ld_integration()
        genlc("hatp1b_nrs2", ecf_path=f"{ecf}/")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
