"""Rerun Eureka! 1.4 Stage 4 of HD 189733b F322W2 from the kept Stage 3 output, with recordDrift on (x positions).

usage: s4run.py LABEL BINS_FILE WAVE_MIN WAVE_MAX WORK_DIR
The production pub control file is copied with topdir, inputdir, outputdir, wave_input, wave_min, wave_max, the LD
paths, recordDrift and plotting changed. Stage 3 is linked read-only.
"""

from pathlib import Path
import os
import re
import sys

from eureka.S4_generate_lightcurves.s4_genLC import genlc

PAPER = str(Path(__file__).resolve().parents[4])
SRC = f"{PAPER}/data/inhouse_reductions/HD189733b_F322W2"
S3 = "nrcalong/Stage3/S3_2026-12-18_hd189733b_f322w2_nrcalong_run1/"

label, bins, wmin, wmax = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3], sys.argv[4]
HERE = os.path.abspath(sys.argv[5])
top = f"{HERE}/{label}"
os.makedirs(f"{top}/nrcalong", exist_ok=True)
if not os.path.exists(f"{top}/nrcalong/Stage3"):
    os.symlink(f"{SRC}/nrcalong/Stage3", f"{top}/nrcalong/Stage3")
ecf = open(f"{SRC}/ecf/nrcalong/s4_pub/S4_hd189733b_f322w2_nrcalong.ecf").read()
sub = {
    "topdir": top + "/",
    "inputdir": S3,
    "outputdir": "nrcalong/Stage4_pub/",
    "wave_input": bins,
    "wave_min": wmin,
    "wave_max": wmax,
    "exotic_ld_direc": f"{PAPER}/data/reduction_reference_files/exotic_ld_data",
    "custom_si_grid": f"{SRC}/ecf/nrcalong/s4_pub/S4_mps1_interpolated_intensity.txt",
    "recordDrift": "True",
    "isplots_S4": "0",
}
for k, v in sub.items():
    ecf, n = re.subn(rf"^{k}\s+\S+", f"{k}  {v}", ecf, flags=re.M)
    if n != 1:
        raise SystemExit(f"{k}: {n} lines replaced")
os.makedirs(f"{top}/ecf", exist_ok=True)
open(f"{top}/ecf/S4_hd189733b_f322w2_nrcalong.ecf", "w").write(ecf)
genlc("hd189733b_f322w2_nrcalong", ecf_path=f"{top}/ecf/")
open(f"{top}/DONE", "w").write("done\n")
