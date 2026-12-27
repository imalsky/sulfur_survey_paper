"""Stages 3 and 4 of LTT 9779b NRS2 with Eureka! 1.1 itself, on the Stage 2 files of arm K, from N's control files. v11.py"""
import re
import sys

sys.path.insert(0, "/home/imalsky/tmp/eureka11/Eureka-1.1/src")
sys.path.append("/home/imalsky/tmp/eureka11/extra")  # h5netcdf, which the old environment lacks
from pathlib import Path

W = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace")
O = "data/inhouse_reductions/LTT9779b"
TOP = W / "V11" / O
C = W / "N" / O / "ecf/nrs2"
E = TOP / "ecf/nrs2"
E.mkdir(parents=True, exist_ok=True)
LABEL = "ltt9779b_nrs2"


def fill(t, **kv):
    for k, v in kv.items():
        t, n = re.subn(rf"^{k}\s.*$", f"{k} {v}", t, flags=re.M)
        assert n == 1, (k, n)
    return t


s2 = next((W / "K" / O / "nrs2/Stage2").glob("S2_*"))
inp = TOP / "nrs2/Stage2_files"  # the data files alone: the newer release's saved settings cannot be read by 1.1
inp.mkdir(parents=True, exist_ok=True)
for f in s2.glob("*_calints.fits"):
    if not (inp / f.name).exists():
        (inp / f.name).symlink_to(f)
(E / f"S3_{LABEL}.ecf").write_text(fill((C / f"s3/S3_{LABEL}.ecf").read_text(), topdir=f"{TOP}/", inputdir="nrs2/Stage2_files/"))
(E / f"S4_{LABEL}.ecf").write_text(fill((C / f"s4_pub/S4_{LABEL}.ecf").read_text(), topdir=f"{TOP}/", compute_ld="False", nspecchan="70", inputdir="nrs2/Stage3/S3_2026-12-27_ltt9779b_nrs2_run2/"))
import eureka

print("eureka from", eureka.__file__)
from eureka.S3_data_reduction.s3_reduce import reduce

m3 = None if "s4" in sys.argv else reduce(LABEL, ecf_path=str(E) + "/")[1]
from eureka.S4_generate_lightcurves.s4_genLC import genlc

genlc(LABEL, ecf_path=str(E) + "/", s3_meta=m3)
print("V11_DONE", flush=True)
