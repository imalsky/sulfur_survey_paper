import xarray as xr, numpy as np, glob
f=glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209/s3/glbs_xue/Stage3/S3_*/ap8_bg13/*SpecData.h5")[0]
d=xr.open_dataset(f); w=d.wave_1d.values; o=np.ma.masked_invalid(d.optspec.values[990:]); s=np.ma.masked_invalid(d.stdspec.values[990:]); m=d.optmask.values[990:]; o=np.ma.masked_where(m,o)
R=[]
for lo in np.arange(4.0,4.97,.04):
    i=(w>=lo)&(w<lo+.04); a=np.ma.mean(o[:,i],1); b=np.ma.median(s[:,i],1); b=np.ma.mean(np.ma.masked_where(m[:,i],s[:,i]),1)
    p=lambda x: 1.4826*np.ma.median(abs(np.ma.diff(x)-np.ma.median(np.ma.diff(x))))/np.sqrt(2)/np.ma.median(x)*1e6
    R.append((lo,p(a),p(b)))
R=np.array(R); print(np.round(R[::4])); print("box/optimal scatter median %.3f range %.3f-%.3f"%(np.median(R[:,2]/R[:,1]),*np.percentile(R[:,2]/R[:,1],[0,100])))
