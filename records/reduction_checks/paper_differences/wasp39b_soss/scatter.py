"""Out-of-transit point scatter (successive differences) of each chain, order 1, white, per detector quarter, and median 20-column bin; ppm."""
import numpy as np,h5py,sys,os; from astropy.io import fits
X="/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"; E="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss/emul/"
D={n:fits.getdata(E+n+X,3).astype(float) for n in ("ctl","ctl_noint","ctl_badpix","bg","full","oof","jump","paper","paper_badpix") if os.path.exists(E+n+".DONE")}
sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2","/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets"]
import wasp39_soss_stage3 as S3
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: D["ERS box"]=h["flux_order_1"][()].T
sd=lambda y:1e6*1.4826*np.median(abs(np.diff(y/np.nanmedian(y))[np.r_[0:180,400:530]]))/2**.5
for n,d in D.items():
    d=d if d.shape[0]==2048 else d.T
    d=np.where(np.isfinite(d),d,0); c=[d[a:a+500].sum(0) for a in (20,520,1020,1520)]; b=[sd(d[a:a+20].sum(0)) for a in range(40,2000,20)]; print("%-11s white %4.0f  quarters "%(n,sd(d[20:2020].sum(0))),np.round([sd(q) for q in c])," 20-column bins %4.0f"%np.nanmedian(b))
