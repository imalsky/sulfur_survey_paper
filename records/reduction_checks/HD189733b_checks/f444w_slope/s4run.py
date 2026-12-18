"""Rerun Eureka! 1.4 Stage 4 of HD 189733b F444W from the kept Stage 3 output into this folder.

usage: s4run.py LABEL BINS_FILE RECORD_DRIFT(0|1) WORK_DIR
The driver's pub control file is copied with topdir, inputdir, outputdir, wave_input, the LD paths and
recordDrift changed. Stage 3 is linked read-only.
"""

from pathlib import Path
import os
import re
import sys

from eureka.S4_generate_lightcurves.s4_genLC import genlc

PAPER = str(Path(__file__).resolve().parents[4])
SRC = f"{PAPER}/data/inhouse_reductions/HD189733b_F444W"
S3 = "nrcalong/Stage3/S3_2026-12-17_hd189733b_f444w_nrcalong_run1/ap5_bg15/"

label, bins, drift = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3] == "1"
HERE = os.path.abspath(sys.argv[4])
top = f"{HERE}/{label}"
os.makedirs(f"{top}/nrcalong", exist_ok=True)
if not os.path.exists(f"{top}/nrcalong/Stage3"):
    os.symlink(f"{SRC}/nrcalong/Stage3", f"{top}/nrcalong/Stage3")
ecf = open(f"{SRC}/ecf/nrcalong/s4_pub/S4_hd189733b_f444w_nrcalong.ecf").read()
sub = {
    "topdir": top + "/",
    "inputdir": S3,
    "outputdir": "nrcalong/Stage4/",
    "wave_input": bins,
    "exotic_ld_direc": f"{PAPER}/data/reduction_reference_files/exotic_ld_data",
    "custom_si_grid": f"{SRC}/ecf/nrcalong/s4_pub/S4_mps1_interpolated_intensity.txt",
    "recordDrift": str(drift),
    "isplots_S4": "0",
}
for k, v in sub.items():
    ecf, n = re.subn(rf"^{k}\s+\S+", f"{k}  {v}", ecf, flags=re.M)
    if n != 1:
        raise SystemExit(f"{k}: {n} lines replaced")
os.makedirs(f"{top}/ecf", exist_ok=True)
open(f"{top}/ecf/S4_hd189733b_f444w_nrcalong.ecf", "w").write(ecf)
genlc("hd189733b_f444w_nrcalong", ecf_path=f"{top}/ecf/")
open(f"{top}/DONE", "w").write("done\n")
