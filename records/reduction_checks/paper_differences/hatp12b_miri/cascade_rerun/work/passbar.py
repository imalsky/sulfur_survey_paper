"""The pass bar's own formula (compare.py group_bar) on least-squares ramp depths from our Stage 3 optimal light curves: published edges carried through specwcs_0006 (as the bar does) against the edges as published.
Our errors: the production channel errors (Stage 5 'pub'), interpolated in wavelength."""
import sys; sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work')
import numpy as np,pandas as pd,engine as E,lcs
from concurrent.futures import ProcessPoolExecutor
P=lcs.PAPER; R=f'{P}/records/published_spectra/pass_bar_references/HAT-P-12b'
pin=pd.read_csv(f'{R}/MIRI_LRS_Heinke_pinned.csv',index_col=0); raw=pd.read_csv(f'{R}/MIRI_LRS_Heinke.csv',index_col=0); orb=E.orbit()
def bar(o,eo,p,ep,x):
    s=np.hypot(eo,ep); w=1/s**2; off=np.sum(w*(o-p))/w.sum(); d=o-off-p; r=d/s; c,cov=np.polyfit(x-x.mean(),d,1,w=1/s,cov='unscaled'); ch=np.sum(((d-np.polyval(c,x-x.mean()))/s)**2)/(len(x)-2); es=np.sqrt(cov[0,0]*ch)
    return dict(offset=off,median=np.median(abs(r)),beyond2=int((abs(r)>2).sum()),errratio=np.median(eo/ep),slope=c[0],slope_err=es,nsig=abs(c[0])/es,chi2dof=ch,r=r,d=d)
prod=E.production_pub(); pw=pin.iloc[:25][['wave_low','wave_hig']].mean(axis=1).to_numpy()
def one(a):
    b,cut=a; sel=raw[(raw.wave>5)&(raw.wave<10)] if b!='pinned' else pin.iloc[:25]; bins=sel[['wave_low','wave_hig']].to_numpy()
    d=lcs.build('optspec',bins); U=E.ld_for(d['wave']); t=d['t'][cut:]; o=[]
    for i in range(len(bins)):
        g=np.logical_not(d['mask'][i,cut:]); o.append(E.fit_ramp(t[g],d['flux'][i,cut:][g],d['err'][i,cut:][g],U[i],orb))
    r=sel['rp/rs'].to_numpy(); return a,np.array(o)*1e6,r**2*1e6,2*r*sel['rp/rs_err_low'].to_numpy()*1e6,d['wave'],d['ncol']
if __name__=='__main__':
    dp,ep=[np.array(v)*(1e6 if np.median(v)<1 else 1) for v in prod]; print('production',len(dp),dp[:3].round(0),ep[:3].round(0))
    with ProcessPoolExecutor(2) as ex:
        for a,o,p,e,x,nc in ex.map(one,[('pinned',6),('published edges',6)]):
            eo=np.interp(x,pw,ep[:25]); k=bar(o,eo,p,e,x); r=k.pop('r'); d=k.pop('d'); print(a,{q:round(float(v),3) for q,v in k.items()}); print('  resid sigma',r.round(1)); print('  diff',d.round(0),'cols',nc)
            np.save(f'{P}/scratch/h12_overnight/work/passbar_{a[0].split()[0]}.npy',np.array([x,o,eo,p,e]))
