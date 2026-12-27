"""How well each arm's NRS2 white light curve follows the paper's, integration by integration. match.py ROOT..."""
import sys, glob, h5py, numpy as np
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white
tt,f=white()
def med(x,n=9): return np.array([np.median(x[max(0,k-n):k+n+1]) for k in range(len(x))])
for R in sys.argv[1:]:
    p=[q for q in glob.glob(R+"/data/inhouse_reductions/LTT9779b/nrs2/Stage4_pub/**/*LCData.h5",recursive=True)]; h=h5py.File(p[-1],"r")
    O=np.argsort(h["time"][()]); t=h["time"][()][O]; F=h["data"][()].astype(float)[:,O]; m=h["mask"][()].astype(bool)[:,O]; lo,hi=h["wave_low"][()],h["wave_hi"][()]
    s=np.nanmedian(F,1); N=np.where(np.logical_or(m,np.isnan(F)),np.nan,F)/s[:,None]; r=np.nanmean(N,0); fill=np.where(np.isnan(N),r[None,:],N); w=(fill*s[:,None]).sum(0)/s.sum()
    i=np.round((tt-t[0])/np.median(np.diff(t))).astype(int); ok=(i<len(t))&(i>=0); i=i[ok]; b=f[ok]/np.median(f[ok]); a=w[i]/np.median(w[i])
    ra,rb=a-med(a),b-med(b); g=(abs(ra)<8e-4)&(abs(rb)<8e-4); x,y=ra[g]*1e6,rb[g]*1e6
    d=(a-b)*1e6; hh=(t[i]-60600.8008)*24; inn=(abs(hh)<.25)&g; out=(abs(hh)>.45)&g
    print(f"{R.split('/')[-1]:10s} band {lo.min():.3f}-{hi.max():.3f} n {g.sum()} scatter ours {x.std():.0f} theirs {y.std():.0f} corr {np.corrcoef(x,y)[0,1]:.3f} rms of difference {(x-y).std():.0f} | depth ours-theirs {-(d[inn].mean()-d[out].mean()):+.1f} +- {d[g].std()*(1/inn.sum()+1/out.sum())**.5:.1f} ppm")
