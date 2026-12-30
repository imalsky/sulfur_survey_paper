"""Stages 1-2 of one MIRI LRS segment with production settings and with one-at-a-time changes; only cut-outs kept.
usage: s12.py UNCAL TAG VARIANT[,VARIANT...]      writes rate/<TAG>_<segNNN>_<variant>.npz: rate [int,row,col] DN/s, dq, jump share"""
import sys, os, copy, numpy as np, time
from jwst import datamodels
from jwst.group_scale import GroupScaleStep; from jwst.dq_init import DQInitStep; from jwst.emicorr import EmiCorrStep; from jwst.saturation import SaturationStep
from jwst.ipc import IPCStep; from jwst.firstframe import FirstFrameStep; from jwst.lastframe import LastFrameStep; from jwst.reset import ResetStep; from jwst.linearity import LinearityStep
from jwst.dark_current import DarkCurrentStep; from jwst.refpix import RefPixStep; from jwst.jump import JumpStep; from jwst.ramp_fitting import RampFitStep; from jwst.gain_scale import GainScaleStep
from jwst.assign_wcs import AssignWcsStep; from jwst.srctype import SourceTypeStep; from jwst.flatfield import FlatFieldStep
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; W=P+"scratch/w107_row_overnight/"
LIN=P+"records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits"
V={"prod":{}, "jump2":{"jump":dict(rejection_threshold=5.0,minimum_sigclip_groups=1000000)}, "rscd4":{"rscd":4}, "lin":{"lin":LIN},
   "dyr":{"jump":dict(rejection_threshold=5.0,minimum_sigclip_groups=1000000),"rscd":4,"lin":LIN}, "emi":{"emi":1}, "ipc":{"ipc":1}, "nojump":{"jump":None}, "grp0":{"first":1}, "unflag":{"unflag":1}}
C0,C1=4,68
def run(f,tag,v):
    o=V[v]; m=datamodels.RampModel(f); seg=os.path.basename(f).split("-")[1][:6]; t=time.time()
    c=lambda S,m,**k: S.call(m,skip=False,save_results=False,**k)
    m=c(GroupScaleStep,m); m=c(DQInitStep,m)
    if o.get("unflag"): print("pixeldq (352,36) was",m.pixeldq[352,36]); m.pixeldq[352,36]=0; m.groupdq[:,:,352,36]&=0xFE
    if o.get("emi"): m=c(EmiCorrStep,m); print("EMI",m.meta.cal_step.emicorr)
    m=c(SaturationStep,m)
    if o.get("ipc"): m=c(IPCStep,m)
    if o.get("first"): m=c(FirstFrameStep,m)
    m=c(LastFrameStep,m); m=c(ResetStep,m); m=c(LinearityStep,m,**({"override_linearity":o["lin"]} if "lin" in o else {}))
    if o.get("rscd"): m.groupdq[:,:o["rscd"]]|=1
    m=c(DarkCurrentStep,m); m=c(RefPixStep,m)
    j=o.get("jump",dict(rejection_threshold=7.0,minimum_sigclip_groups=100))
    if j is not None: m=c(JumpStep,m,maximum_cores="none",**j)
    R0,R1=(140,394) if v=="prod" else (330,376)
    js=((m.groupdq[:,:,330:376,C0:C1]&4)>0).mean(1).astype(np.float32); ng=((m.groupdq[:,:,330:376,C0:C1]&1)==0).sum(1).astype(np.int16)
    jg=((m.groupdq[:,:,330:376,C0:C1]&4)>0).mean(0).astype(np.float32)
    r=RampFitStep.call(m,maximum_cores="none"); r=r[1]; m.close(); r=GainScaleStep.call(r)
    r=AssignWcsStep.call(r); r=SourceTypeStep.call(r); r=FlatFieldStep.call(r,skip=False)
    np.savez_compressed(W+f"rate/{tag}_{seg}_{v}.npz",rate=r.data[:,R0:R1,C0:C1].astype(np.float32),err=r.err[:,330:376,C0:C1].astype(np.float16),dq=r.dq[:,R0:R1,C0:C1].astype(np.uint32),jump=js,ngood=ng,jgroup=jg,row0=R0,col0=C0,t=r.int_times["int_mid_BJD_TDB"] if r.int_times is not None else 0)
    print("DONE",tag,seg,v,f"{time.time()-t:.0f} s",r.data.shape,flush=True)
for v in sys.argv[3].split(","): run(sys.argv[1],sys.argv[2],v)
