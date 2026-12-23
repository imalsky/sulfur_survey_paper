"""Stage 2 and extraction as the CASCADe group documents it for MIRI LRS (Dyrek et al. 2024 Suppl. 1.1), with its own
packages CASCADe-filtering 1.0.4 and CASCADe-jitter 0.9.7: row median sky of columns 12-19 and 52-59 per integration,
directional filter + cleaning, trace from the edge filter (cubic), box of 8 px about the time-averaged trace.
usage: extract.py RATE_DIR OUT_NPZ"""
import os, sys, glob, tempfile
W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight'
os.environ['CASCADE_STORAGE_PATH']='/scratch/imalsky/h12_cascade/storage'
for p in ('work/shim','dl/CASCADe-filtering','dl/CASCADe-jitter'): sys.path.insert(0,f'{W}/{p}')
import numpy as np
from astropy.io import fits
from cascade_filtering.filtering import DirectionalFilter
from cascade_filtering.kernel import FilterKernel
from cascade_jitter.utilities import create_mask_from_dq
from cascade_jitter.jitter import JitterDetector, Tracer
rate,out=sys.argv[1:3]
CONF=f'{W}/work/conf'
sci,err,dq,t=[],[],[],[]
for f in sorted(glob.glob(f'{rate}/*rateints.fits')):
    with fits.open(f) as h:
        sci.append(h['SCI'].data.astype(float)); err.append(h['ERR'].data.astype(float)); dq.append(h['DQ'].data.astype(np.uint32))
        t.append(np.array(h['INT_TIMES'].data['int_mid_BJD_TDB'],float))
sci=np.concatenate(sci); err=np.concatenate(err); dq=np.concatenate(dq); t=np.concatenate(t)
bad=((dq&1)>0)|np.logical_not(np.isfinite(sci))|np.logical_not(np.isfinite(err))
print('cube',sci.shape,'bad fraction',bad.mean(), 'NaT',np.isnan(t).sum())
cols=np.r_[12:20,52:60]
side=np.where(bad[:,:,cols],np.nan,sci[:,:,cols])
bkg=np.nanmedian(side,axis=2); bkg=np.where(np.isfinite(bkg),bkg,0.0)
sub=np.where(bad,0.0,sci-bkg[:,:,None]); err0=np.where(bad,0.0,err)
ROI=np.zeros(sci.shape[1:],bool); ROI[:,:9]=True; ROI[:,68:]=True; ROI[:100,:]=True; ROI[-20:,:]=True
K=FilterKernel(configuration_file='banana_kernel.conf',path=CONF).kernel_stack
clean=np.zeros_like(sub); cerr=np.zeros_like(sub); cmask=np.ones(sub.shape,bool); newbad=np.ones(sub.shape,bool)
n=len(sub); B=155
for a in range(0,n,B):
    s=slice(a,min(a+B,n))
    DF=DirectionalFilter(sigma=4.5,max_iterations=39,acceptance_treshold=0.00001)
    DF.load_filter_kernels(K); DF.run_filter(sub[s],bad[s],err0[s],ROI=ROI)
    clean[s],cerr[s],cmask[s]=DF.return_cleaned_data(); newbad[s]=DF.return_updated_mask()
inroi=np.logical_not(ROI)
print('flagged by the filter, fraction in ROI',newbad[:,inroi].mean(),'input bad',bad[:,inroi].mean())
tr=Tracer(configuration_file='tracer.conf',configuration_file_path=CONF)
tr.run_tracer(clean[:],cmask[:])
np.savez_compressed(out,clean=clean.astype(np.float32),cerr=cerr.astype(np.float32),newbad=newbad,bad=bad,bkg=bkg,t=t,ROI=ROI)
import pickle
pickle.dump({k:v for k,v in vars(tr).items()},open(out+'.tracer.pkl','wb'))
print({k:(type(v),getattr(v,'shape',None)) for k,v in vars(tr).items()})
