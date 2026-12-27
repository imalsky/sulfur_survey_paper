"""Stages 1 and 2 of LTT 9779b NRS2 with Eureka! 1.0 and jwst 1.12.2 at CRDS 1303, from C5's control files. old.py 1 SEG | old.py 2"""
import re, sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-30b_checks/test4/eureka_v1.0/src")
from pathlib import Path
W=Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace"); O="data/inhouse_reductions/LTT9779b"; TOP=W/"O5"/O; C=W/"C5"/O/"ecf/nrs2"
def fill(t,**kv):
    for k,v in kv.items():
        t,n=re.subn(rf"^{k}\s.*$",f"{k} {v}",t,flags=re.M); assert n==1,(k,n)
    return t
e=TOP/"ecf/nrs2"; e.mkdir(parents=True,exist_ok=True)
if sys.argv[1]=="1":
    s=sys.argv[2]; label=f"ltt9779b_nrs2_s{s}"; d=TOP/f"in{s}"; d.mkdir(exist_ok=True); f=next((W/"uncal").glob(f"*seg00{s}_nrs2_uncal.fits")); (d/f.name).exists() or (d/f.name).symlink_to(f)
    t=fill((C/"s1/S1_ltt9779b_nrs2.ecf").read_text(),topdir=f"{TOP}/",inputdir=f"in{s}/",outputdir=f"nrs2/Stage1_s{s}/",maximum_cores="'none'",ncpu="2",custom_mask="False",custom_bias="False")
    (e/f"S1_{label}.ecf").write_text(t)
    from eureka.S1_detector_processing.s1_process import rampfitJWST
    rampfitJWST(label,ecf_path=str(e)+"/")
else:
    label="ltt9779b_nrs2"; m=TOP/"nrs2/Stage1/S1_merged"; m.mkdir(parents=True,exist_ok=True); fs=sorted((TOP/"nrs2").glob("Stage1_s*/S1_*/*rateints.fits")); assert len(fs)==8,fs
    for f in fs: (m/f.name).symlink_to(f)
    t=fill((C/"s2/S2_ltt9779b_nrs2.ecf").read_text(),topdir=f"{TOP}/",inputdir="nrs2/Stage1/S1_merged/",outputdir="nrs2/Stage2/"); (e/f"S2_{label}.ecf").write_text(t)
    from eureka.S2_calibrations.s2_calibrate import calibrateJWST
    calibrateJWST(label,ecf_path=str(e)+"/")
print("OLD_DONE",sys.argv[1:],flush=True)
