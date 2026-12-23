"""run_chain.py LABEL SEG NINT: Stages 1-3 of NINT integrations of one F444W segment with Xue et al.'s stated settings."""
import glob, os, re, shutil, sys
if len(sys.argv) > 4: sys.path.insert(0, sys.argv[4])  # Eureka! source folder of the old environment
from jwst import datamodels
label, seg, nint = sys.argv[1], sys.argv[2], int(sys.argv[3])
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"; T = f"{P}/data/inhouse_reductions/HD209458b_F444W"; top = f"{P}/scratch/xue_errors/chain/{label}/"
def sk(t, k, v):
    t, n = re.subn(rf"(?m)^{k}\s+.*$", f"{k} {v}", t)
    if n != 1: raise ValueError(f"{k}: {n} lines")
    return t
TEMPL = sys.argv[4][:-len("src")] + "demos/JWST/" if len(sys.argv) > 4 else None
def fill(t, name):
    """Adds the keys that the old release's own template holds and our control file lacks."""
    if TEMPL is None: return t
    have = {l.split()[0] for l in t.splitlines() if l.strip() and not l.lstrip().startswith("#")}
    add = [l for l in open(TEMPL + name).read().splitlines() if l.strip() and not l.lstrip().startswith("#") and l.split()[0] not in have]
    print("ADDED", name, [a.split()[0] for a in add], flush=True); return t.rstrip() + "\n" + "\n".join(add) + "\n"
if os.path.exists(top): shutil.rmtree(top)
os.makedirs(top + "uncal"); os.makedirs(top + "ecf")
m = datamodels.open(glob.glob(f"{T}/uncal/*-seg{seg}_nrcalong_uncal.fits")[0]); p = m.copy(); p.data = m.data[:nint].copy()
if getattr(m, "zeroframe", None) is not None and m.zeroframe.size: p.zeroframe = m.zeroframe[:nint].copy()
p.int_times = m.int_times[:nint].copy(); s0 = m.meta.exposure.integration_start; p.meta.exposure.integration_end = s0 + nint - 1
fn = f"jw01274003001_04103_00001-seg{seg}_nrcalong_uncal.fits"; p.meta.filename = fn; p.save(top + "uncal/" + fn); p.close(); m.close()
from eureka.S1_detector_processing.s1_process import rampfitJWST
from eureka.S2_calibrations.s2_calibrate import calibrateJWST
from eureka.S3_data_reduction.s3_reduce import reduce
t = open(glob.glob(f"{T}/ecf/nrcalong/s1/S1_*.ecf")[0]).read()
for k, v in dict(topdir=top, inputdir="uncal/", outputdir="Stage1/", maximum_cores="'none'", ncpu="1", grouplevel_bg="True", bg_y1="20", bg_y2="47").items(): t = sk(t, k, v)
open(top + "ecf/S1_x.ecf", "w").write(fill(t, "S1_nirx_template.ecf")); rampfitJWST("x", ecf_path=top + "ecf/")
s1 = glob.glob(top + "Stage1/S1_*")[0]; t = open(glob.glob(f"{T}/ecf/nrcalong/s2/S2_*.ecf")[0]).read()
for k, v in dict(topdir=top, inputdir=os.path.relpath(s1, top) + "/", outputdir="Stage2/").items(): t = sk(t, k, v)
open(top + "ecf/S2_x.ecf", "w").write(fill(t, "S2_nircam_wfss_template.ecf")); calibrateJWST("x", ecf_path=top + "ecf/")
s2 = glob.glob(top + "Stage2/S2_*")[0]; t = open(glob.glob(f"{P}/scratch/stage_reruns/hd209/s3/glbs_xue/ecf/S3_*.ecf")[0]).read()
for k, v in dict(topdir=top, inputdir=os.path.relpath(s2, top) + "/", outputdir="Stage3/", ncpu="1").items(): t = sk(t, k, v)
open(top + "ecf/S3_x.ecf", "w").write(fill(t, "S3_nircam_wfss_template.ecf")); reduce("x", ecf_path=top + "ecf/")
shutil.rmtree(top + "uncal"); print("CHAINDONE", label, flush=True)
