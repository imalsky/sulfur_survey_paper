"""Which wavelength map does the published CASCADe spectrum sit on? Same light curves (our Stage 3), two bin sets:
0006: published edges carried to our map through rows (the pass bar's assumption); 0009: published edges as they are."""
import sys, json
sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work')
import numpy as np, pandas as pd, engine as E, lcs
from concurrent.futures import ProcessPoolExecutor
P=lcs.PAPER; R=f'{P}/records/published_spectra/pass_bar_references/HAT-P-12b'
pin=pd.read_csv(f'{R}/MIRI_LRS_Heinke_pinned.csv',index_col=0); raw=pd.read_csv(f'{R}/MIRI_LRS_Heinke.csv',index_col=0)
raw=raw.set_index(np.round(raw['wave'],3))
orb=E.orbit()
def dep(t): r=t['rp/rs'].to_numpy(); return r**2*1e6, 2*r*t['rp/rs_err_low'].to_numpy()*1e6
sel=raw[(raw.wave>5)&(raw.wave<10)]
sets={'0006':(pin.iloc[:25][['wave_low','wave_hig']].to_numpy(),*dep(pin.iloc[:25])),'0009':(sel[['wave_low','wave_hig']].to_numpy(),*dep(sel))}
def run(a):
    name,kind,cut,model=a
    bins,dp,ep=sets[name]; d=lcs.build(kind,bins)
    t=d['t'][cut:]; F=d['flux'][:,cut:]; Er=d['err'][:,cut:]; M=d['mask'][:,cut:]; pos=d['pos'][cut:]; wid=d['width'][cut:]
    U=E.ld_for(d['wave']); out=[]
    for i in range(len(bins)):
        g=np.logical_not(M[i])
        if model=='ramp': out.append(E.fit_ramp(t[g],F[i][g],Er[i][g],U[i],orb))
        else:
            z=lambda v:(v-v.mean())/v.std()
            out.append(E.fit_param(t[g],F[i][g],Er[i][g],U[i],orb,[z(t[g]),z(pos[g]),z(wid[g])]))
    return a,np.array(out)*1e6,d['wave'],d['ncol']
jobs=[(n,k,c,m) for n in sets for k in ('stdspec','optspec') for c,m in ((6,'ramp'),(120,'lin'),(195,'lin'))]
res={}
with ProcessPoolExecutor(8) as ex:
    for a,o,w,nc in ex.map(run,jobs): res[a]=(o,w,nc)
def score(o,dp,ep,x):
    w=1/ep**2; r=o-dp
    c0=np.sum(w*(r-np.sum(w*r)/w.sum())**2)
    co=np.polyfit(x-x.mean(),r,1,w=1/ep); l=r-np.polyval(co,x-x.mean()); 
    return dict(mean=np.sum(w*r)/w.sum(),slope=co[0],chi2_off=c0,chi2_line=np.sum(w*l*l),rms_line=np.std(l),corr=np.corrcoef(o-np.polyval(np.polyfit(x,o,1),x),dp-np.polyval(np.polyfit(x,dp,1),x))[0,1])
for a in jobs:
    o,w,nc=res[a]; _,dp,ep=sets[a[0]]; s=score(o,dp,ep,w); print(a,' '.join(f'{k}={v:.2f}' for k,v in s.items()), 'res5.1',(o-dp)[0].round(0))
np.save(f'{P}/scratch/h12_overnight/work/maptest.npy',res,allow_pickle=True)
