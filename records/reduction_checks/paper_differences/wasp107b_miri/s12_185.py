"""jwst 1.8.5, CRDS 1030: Detector1 and Spec2 steps of one segment with Dyrek et al.'s stated Stage 1 choices.
usage: s12_185.py UNCAL OUTDIR"""
import sys, os
from jwst import datamodels
from jwst.group_scale import GroupScaleStep; from jwst.dq_init import DQInitStep; from jwst.saturation import SaturationStep
from jwst.lastframe import LastFrameStep; from jwst.reset import ResetStep; from jwst.linearity import LinearityStep; from jwst.rscd import RscdStep
from jwst.dark_current import DarkCurrentStep; from jwst.refpix import RefPixStep; from jwst.jump import JumpStep; from jwst.ramp_fitting import RampFitStep; from jwst.gain_scale import GainScaleStep
from jwst.assign_wcs import AssignWcsStep; from jwst.srctype import SourceTypeStep; from jwst.flatfield import FlatFieldStep
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
LIN=P+"records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits"
RSCD=P+"records/reduction_checks/miri_pass_bar_traces/wasp107b/stage13/rscd_4groups.fits"
f,out=sys.argv[1:]; m=datamodels.RampModel(f)
for S,k in ((GroupScaleStep,{}),(DQInitStep,{}),(SaturationStep,{}),(LastFrameStep,{}),(ResetStep,{}),(LinearityStep,{"override_linearity":LIN}),("RSCD",{}),
            (DarkCurrentStep,{}),(RefPixStep,{}),(JumpStep,{"rejection_threshold":5.,"maximum_cores":"none"})):
    if S=="RSCD": m.groupdq[:,:4]|=1; print("STEP groups 0-3 flagged",flush=True); continue   # what RscdStep does; its 1.8.5 schema refuses our table
    m=S.call(m,skip=False,save_results=False,**k); print("STEP",S.__name__,getattr(m.meta.cal_step,"",""),flush=True)
print("FLAGS groupdq per group (share DO_NOT_USE)",[(g,round(float((m.groupdq[:,g]&1).mean()),3)) for g in range(m.data.shape[1])][:7],"last",float((m.groupdq[:,-1]&1).mean()),"jump share",float(((m.groupdq&4)>0).mean()))
r=RampFitStep.call(m,maximum_cores="none"); r=r[1]; m.close(); r=GainScaleStep.call(r)
r=AssignWcsStep.call(r); r=SourceTypeStep.call(r); r=FlatFieldStep.call(r,skip=False)
print("REFS",{k:v for k,v in r.meta.ref_file.instance.items() if k!="crds"},"\nCRDS",r.meta.ref_file.crds.context_used,"jwst",r.meta.calibration_software_version)
name=os.path.basename(f).replace("_uncal","_calints"); r.save(os.path.join(out,name)); print("SAVED",name,flush=True)
