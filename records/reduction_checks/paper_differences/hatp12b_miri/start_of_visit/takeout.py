"""HAT-P-12b MIRI on the final light curves: how the depth level and slope move with the start-of-visit model, against both published spectra."""
import glob,json,numpy as np,pandas as pd,xarray as xr,batman
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; T=P+"data/inhouse_reductions/HAT-P-12b_MIRI_LRS/"
d=xr.open_dataset(glob.glob(T+"mirimage/Stage4_pub/S4*/*/*LCData.h5")[0]); o=json.load(open(T+"orbit.json"))["detectors"]["mirimage"]
t=d.time.values; F=np.where(d.mask.values,np.nan,d.data.values); w=d.wavelength.values; LD=d["exotic-ld_quad"].values; y=d.centroid_y.values; s=d.centroid_sy.values
print(len(t),"integrations, from",round((t[0]-o["t0_bmjd"])*24,2),"to",round((t[-1]-o["t0_bmjd"])*24,2),"h")
def pub(f):
    r=pd.read_csv(P+"records/published_spectra/pass_bar_references/HAT-P-12b/"+f); return r.wave.to_numpy(),r["rp/rs"].to_numpy()**2*1e6,(r["rp/rs"]*(r["rp/rs_err_low"]+r["rp/rs_err_hih"])).to_numpy()*1e6
wC,dC,eC=pub("MIRI_LRS_Heinke_pinned.csv"); wT,dT,eT=pub("MIRI_LRS_TEATRO.csv")
C=np.interp(w,wC,dC); EC=np.interp(w,wC,eC); TE=np.interp(w,wT,dT)
def tr(i,rp):
    p=batman.TransitParams(); p.t0,p.per,p.a,p.inc,p.ecc,p.w=o["t0_bmjd"],3.21305992,o["a_rs"],o["inc"],0,90; p.rp=rp; p.limb_dark="quadratic"; p.u=list(LD[i]); return batman.TransitModel(p,t).light_curve(p)
rp0=.1366; TR=np.array([tr(i,rp0) for i in range(len(w))]); DD=np.array([(tr(i,rp0+1e-4)-TR[i])/((rp0+1e-4)**2-rp0**2)*1e-6 for i in range(len(w))])
f=F/np.nanmedian(F[:,-200:],1)[:,None]
for i in range(len(w)):
    m=pd.Series(f[i]).rolling(21,center=True,min_periods=1).median().to_numpy(); r=f[i]-m; k=1.4826*np.nanmedian(abs(r)); f[i]=np.where((abs(r)>5*k)|np.isnan(r),m,f[i])
SYS=f/TR; SYS/=SYS.mean(1)[:,None]; SYS-=1; x=(t-t.mean())/(t[-1]-t[0]); n=len(t); z=lambda a:(a-a.mean())/a.std()*1e-3
def fit(i,ramp=0,deg=1,cut=0,npc=0,pos=0):
    g=np.arange(n)>=cut; A=[DD[i],TR[i]]+[TR[i]*x**k for k in range(1,deg+1)]
    if pos: A+=[TR[i]*z(y),TR[i]*z(s)]
    if npc:
        q=np.delete(SYS,[k for k in range(i-1,i+2) if 0<=k<len(w)],0)[:,g]; q=q-q.mean(1)[:,None]; q=pd.DataFrame(q.T).rolling(9,center=True,min_periods=1).mean().to_numpy().T
        for v in np.linalg.svd(q,full_matrices=False)[2][:npc]: h=np.zeros(n); h[g]=v/v.std()*1e-3; A.append(TR[i]*h)
    best=None
    for r in (np.geomspace(3,100,25) if ramp else [0]):
        B=np.array(A+([TR[i]*np.exp(-r*(t-t[0]))] if ramp else [])).T[g]; c=np.linalg.lstsq(B,f[i][g],rcond=None)[0]; e=f[i][g]-B@c; ch=e@e
        if best is None or ch<best[0]: V=np.linalg.inv(B.T@B)*ch/g.sum(); best=(ch,rp0**2*1e6+c[0]/c[1],V[0,0]**.5/abs(c[1]))
    return best[1:]
def rep(name,D):
    W=1/(EC**2+120**2); a=D-C; off=(a*W).sum()/W.sum(); sl=np.polyfit(w,a,1,w=W**.5)[0]; b=D-TE; print(f"{name:42s} minus CASCADe: mean {off:+5.0f} median {np.median(a):+5.0f} slope {sl:+5.0f} | minus TEATRO: median {np.median(b):+5.0f} slope {np.polyfit(w,b,1)[0]:+5.0f} | median depth {np.median(D):.0f}")
prod=pd.concat([pd.read_csv(c).set_index("Parameter")["50th"].rename(int(c.rsplit("_ch",1)[1].split(".")[0])) for c in glob.glob(T+"mirimage/Stage5_pub/**/S5_emcee_fitparams_ch*.csv",recursive=True)],axis=1); rep("production (sampled, with GP)",np.array([prod[i]["rp"]**2*1e6 for i in range(len(w))]))

import sys; sys.path.insert(0,P+"records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
S=xr.open_dataset(sorted(glob.glob(T+"mirimage/Stage3/S3_2026-12-24*/*/*SpecData.h5"))[0]); Z=np.load(sorted(glob.glob(T+"mirimage/Stage3/S3_2026-12-24*/*/S3_miri_sky_excess.npz"))[0])["correction"]
yc=np.median(S.centroid_y.values)-S.y.values[0] if np.median(S.centroid_y.values)>S.y.values[0] else np.median(S.centroid_y.values)
if not 5<yc<44: yc=np.argmax(np.median(S.medflux.values,1))
star=np.median(S.stdspec.values,0); sky=np.median(S.skylev.values,0); dt=np.median(np.diff(t))*24; print("cadence h",dt,"trace at",yc)
ww=S.wave_1d.values; edges=(d.wave_low.values,d.wave_hi.values)
def dil(hw):
    j=np.abs(np.arange(Z.shape[0])-yc)<=hw; e=Z[j].sum(0)*sky/star; return np.array([np.median(e[(ww>=a)&(ww<b)]) for a,b in zip(*edges)])
def checks(name,D,E,Rw,Rd,Re):
    k=(Rw>=edges[0].min())&(Rw<=edges[1].max()); Rw,Rd,Re=Rw[k],Rd[k],Re[k]
    ri=np.interp(Rw,w,D); re_=np.interp(Rw,w,E); q=np.hypot(re_,Re); a=ri-Rd; W=1/q**2; r=a-(a*W).sum()/W.sum(); X=np.stack([np.ones_like(Rw),Rw],1); C=np.linalg.inv((X.T*W)@X); c=C@((X.T*W)@a); chi=((a-X@c)**2*W).sum()/(len(a)-2); se=C[1,1]**.5*chi**.5
    print(f"{name:40s} n{len(Rw)} offset {(a*W).sum()/W.sum():+5.0f} median {np.median(abs(r/q)):.2f} beyond2 {np.mean(abs(r/q)>2):.2f} ratio {np.median(re_/Re):.2f} slope {c[1]:+5.0f} ({abs(c[1])/se:.1f})")
PE=np.array([prod[i]["rp"] for i in range(len(w))]); pe=pd.concat([((lambda q:(q["84th"]-q["16th"])/2)(pd.read_csv(c).set_index("Parameter"))).rename(int(c.rsplit("_ch",1)[1].split(".")[0])) for c in glob.glob(T+"mirimage/Stage5_pub/**/S5_emcee_fitparams_ch*.csv",recursive=True)],axis=1)
pE=np.array([2*PE[i]*pe[i]["rp"]*1e6 for i in range(len(w))]); pD=PE**2*1e6
for hw,cuth,R,nm in((4,1.3,(wC,dC,eC),"CASCADe"),(6,1.4,(wT,dT,eT),"TEATRO")):
    f0=np.array([fit(i,ramp=1,pos=1) for i in range(len(w))]); 
    print(nm,"sky dilution of the depth, ppm per bin",np.round(dil(hw)*pD).astype(int))
    checks("production",pD,pE,*R)
    for ch in (cuth-.3,cuth,cuth+.3):
        L=np.array([fit(i,cut=int(ch/dt)) for i in range(len(w))]); checks(f"line after {ch:.1f} h",L[:,0],L[:,1],*R); checks(f"  and the sky left in",L[:,0]*(1-dil(hw)),L[:,1],*R)
    checks("sky left in only",pD*(1-dil(hw)),pE,*R)
R=(wC,dC,eC); k=(wC>=edges[0].min())&(wC<=edges[1].max())
for nm,D,E in [("production",pD,pE)]+[(f"line {c} h",*np.array([fit(i,cut=int(c/dt)) for i in range(len(w))]).T) for c in (1.0,1.3,1.6)]:
    q=np.hypot(E,eC[k]); a=D-dC[k]; W=1/q**2; r=(a-(a*W).sum()/W.sum())/q; print(nm,"largest residuals:",[(round(float(w[j]),2),round(float(r[j]),2)) for j in np.argsort(-abs(r))[:4]])
