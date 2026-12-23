"""One step at a free time added to each single-row fit: how strong, when, and what depth is left. Row 352 against all rows (production spectra)."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from multiprocessing import Pool
L=load("WASP-107b"); t=L["t"]; h=(t-L["orb"]["t0"])*24; cand=np.arange(-4.2,3.2,.1)
def one(a):
    i=int(np.flatnonzero(L["x"]==a)[0]); f=np.where(L["optmask"][:,i],np.nan,L["opt"][:,i]); r1=np.geomspace(5,100,7)
    d0=fit(L,L["wave"][i],f,full=True,r1grid=r1); c0=(d0[2]["resid"]**2).sum(); s2=np.var(np.diff(d0[2]["resid"]))/2; b=(-1,0,0,0)
    for c in cand:
        d=fit(L,L["wave"][i],f,full=True,r1grid=r1,extra=[(h>c).astype(float)]); x=(c0-(d[2]["resid"]**2).sum())/s2
        if x>b[0]: b=(x,c,d[0],d[1])
    return (a,d0[0],d0[1],*b)
if __name__=="__main__":
    with Pool(3) as p: z=np.array(p.map(one,range(300,390),chunksize=5))
    np.save(W+"b20.npy",z); i=z[:,0]==352; o=np.logical_not(i)
    print("row 352: depth %.0f+-%.0f; best step delta chi2 %.0f at %.1f h; depth with it %.0f+-%.0f"%tuple(z[i][0,1:])); print("other rows: step delta chi2 median %.0f, 90 %% %.0f, max %.0f; share >= 352's %.2f"%(np.median(z[o,3]),np.percentile(z[o,3],90),z[o,3].max(),np.mean(z[o,3]>=z[i,3])))
