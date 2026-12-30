"""Scan of the map: w = w0006 + f (w0009 - w0006). Production-like fit, optimal extraction, cut 6, and linear, cut 195."""
import sys
sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work')
import numpy as np, engine as E, lcs, xarray as xr, pandas as pd
from concurrent.futures import ProcessPoolExecutor
W=f'{lcs.PAPER}/scratch/h12_overnight/work'
m=np.load(f'{W}/wavemaps.npz'); w6,w9=m['w0006'][:,36],m['w0009'][:,36]
raw=pd.read_csv(f'{lcs.PAPER}/records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke.csv',index_col=0)
raw=raw[(raw.wave>5)&(raw.wave<10)]; rp=raw['rp/rs'].to_numpy(); dp=rp**2*1e6; ep=2*rp*raw['rp/rs_err_low'].to_numpy()*1e6
d=xr.open_dataset(lcs.S3); x=d.x.values.astype(int); t0=d.time.values.astype(float); pos=d.centroid_y.values.astype(float); wid=d.centroid_sy.values.astype(float)
F0,E0=d.optspec.values.astype(float),d.opterr.values.astype(float)
good=np.logical_not(np.isin(x,lcs.MASK_X))&np.all(np.isfinite(F0),0)
orb=E.orbit()
def run(a):
    f,mod=a; w=w6[x]+f*(w9[x]-w6[x]); o=[];cut=6 if mod=='ramp' else 195
    for lo,hi in raw[['wave_low','wave_hig']].to_numpy():
        s=good&(w>=lo)&(w<hi); fl=F0[:,s].sum(1); er=np.sqrt((E0[:,s]**2).sum(1)); g=np.logical_not(lcs.clip(fl)); g[:cut]=False
        u=E.ld_for(np.array([w9[x][s].mean()]))[0]
        if mod=='ramp': o.append(E.fit_ramp(t0[g],fl[g],er[g],u,orb))
        else:
            z=lambda v:(v-v.mean())/v.std(); o.append(E.fit_param(t0[g],fl[g],er[g],u,orb,[z(t0[g]),z(pos[g]),z(wid[g])]))
    o=np.array(o)*1e6; r=o-dp; X=raw.wave.to_numpy()-7.5; c=np.polyfit(X,r,1,w=1/ep); l=(r-np.polyval(c,X))
    return a,c[0],np.sum((l/ep)**2),np.std(l),np.corrcoef(o-np.polyval(np.polyfit(X,o,1),X),dp-np.polyval(np.polyfit(X,dp,1),X))[0,1]
if __name__=='__main__':
    jobs=[(f,m) for m in ('ramp','lin') for f in (-1,-.5,0,.25,.5,.75,.9,1,1.1,1.25,1.5,2)]
    with ProcessPoolExecutor(8) as ex:
        for a,s,c,r,k in ex.map(run,jobs): print(a,f'slope {s:.0f} chi2_line {c:.1f} rms {r:.0f} corr {k:.2f}',flush=True)
