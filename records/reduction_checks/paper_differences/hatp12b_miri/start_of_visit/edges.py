"""HAT-P-12b MIRI on the final light curves: how the depth level and slope move with the start-of-visit model, against both published spectra."""
import glob,json,numpy as np,pandas as pd,xarray as xr,batman
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; T=P+"data/inhouse_reductions/HAT-P-12b_MIRI_LRS/"
d=xr.open_dataset(glob.glob(T+"mirimage/Stage4_pub/S4*/*/*LCData.h5")[0]); o=json.load(open(T+"orbit.json"))["detectors"]["mirimage"]

S=xr.open_dataset(sorted(glob.glob(T+"mirimage/Stage3/S3_2026-12-24*/*/*SpecData.h5"))[0]); ww=S.wave_1d.values
_r=pd.read_csv(P+"records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke.csv"); _r=_r[(_r.wave_low>=5-1e-6)&(_r.wave_hig<=10+1e-6)].reset_index(drop=True)
sp=np.where(S.optmask.values,np.nan,S.optspec.values); FF=[]
for lo,hi in zip(_r.wave_low,_r.wave_hig):
    q=sp[:,(ww>=lo)&(ww<hi)]; m_=np.nanmedian(q,0); FF.append(np.nansum(np.where(np.isfinite(q),q,m_),1))
t=d.time.values; F=np.array(FF); w=_r.wave.to_numpy(); LD=np.array([[np.interp(x,d.wavelength.values,d["exotic-ld_quad"].values[:,k]) for k in (0,1)] for x in w]); y=d.centroid_y.values; s=d.centroid_sy.values
print(len(t),"integrations, from",round((t[0]-o["t0_bmjd"])*24,2),"to",round((t[-1]-o["t0_bmjd"])*24,2),"h")
def pub(f):
    r=pd.read_csv(P+"records/published_spectra/pass_bar_references/HAT-P-12b/"+f); return r.wave.to_numpy(),r["rp/rs"].to_numpy()**2*1e6,(r["rp/rs"]*(r["rp/rs_err_low"]+r["rp/rs_err_hih"])).to_numpy()*1e6
wC,dC,eC=pub("MIRI_LRS_Heinke.csv"); wT,dT,eT=pub("MIRI_LRS_TEATRO.csv")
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

import sys; sys.path.insert(0,P+"records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
S=xr.open_dataset(sorted(glob.glob(T+"mirimage/Stage3/S3_2026-12-24*/*/*SpecData.h5"))[0]); Z=np.load(sorted(glob.glob(T+"mirimage/Stage3/S3_2026-12-24*/*/S3_miri_sky_excess.npz"))[0])["correction"]
yc=np.median(S.centroid_y.values)-S.y.values[0] if np.median(S.centroid_y.values)>S.y.values[0] else np.median(S.centroid_y.values)
if not 5<yc<44: yc=np.argmax(np.median(S.medflux.values,1))
star=np.median(S.stdspec.values,0); sky=np.median(S.skylev.values,0); dt=np.median(np.diff(t))*24; print("cadence h",dt,"trace at",yc)
ww=S.wave_1d.values; edges=(_r.wave_low.to_numpy(),_r.wave_hig.to_numpy())
def dil(hw):
    j=np.abs(np.arange(Z.shape[0])-yc)<=hw; e=Z[j].sum(0)*sky/star; return np.array([np.median(e[(ww>=a)&(ww<b)]) for a,b in zip(*edges)])
def checks(name,D,E,Rw,Rd,Re):
    k=(Rw>=edges[0].min())&(Rw<=edges[1].max()); Rw,Rd,Re=Rw[k],Rd[k],Re[k]
    ri=np.interp(Rw,w,D); re_=np.interp(Rw,w,E); q=np.hypot(re_,Re); a=ri-Rd; W=1/q**2; r=a-(a*W).sum()/W.sum(); X=np.stack([np.ones_like(Rw),Rw],1); C=np.linalg.inv((X.T*W)@X); c=C@((X.T*W)@a); chi=((a-X@c)**2*W).sum()/(len(a)-2); se=C[1,1]**.5*chi**.5
    print(f"{name:40s} n{len(Rw)} offset {(a*W).sum()/W.sum():+5.0f} median {np.median(abs(r/q)):.2f} beyond2 {np.mean(abs(r/q)>2):.2f} ratio {np.median(re_/Re):.2f} slope {c[1]:+5.0f} ({abs(c[1])/se:.1f})")

wp=d.wavelength.values; _q={int(c.rsplit("_ch",1)[1].split(".")[0]):pd.read_csv(c).set_index("Parameter").loc["rp"] for c in glob.glob(T+"mirimage/Stage5_pub/**/S5_emcee_fitparams_ch*.csv",recursive=True)}
pE=np.interp(w,wp,np.array([_q[i]["50th"]*(_q[i]["84th"]-_q[i]["16th"])*1e6 for i in range(len(wp))]))
def rr(nm,D,E):
    q=np.hypot(E,_r_e); a=D-_r_d; W=1/q**2; r=(a-(a*W).sum()/W.sum())/q; print("      largest residuals",[(round(float(w[j]),1),round(float(r[j]),2)) for j in np.argsort(-abs(r))[:3]])
_r_d=_r["rp/rs"].to_numpy()**2*1e6; _r_e=(_r["rp/rs"]*(_r["rp/rs_err_low"]+_r["rp/rs_err_hih"])).to_numpy()*1e6; R=(_r.wave.to_numpy(),_r_d,_r_e)
f0=np.array([fit(i,ramp=1,pos=1) for i in range(len(w))]); checks("our curve, published edges (errors of the GP fit)",f0[:,0],pE,*R); rr("",f0[:,0],pE)
for ch in (.7,1.0,1.3,1.6):
    L=np.array([fit(i,cut=int(ch/dt)) for i in range(len(w))]); checks(f"line after {ch:.1f} h",L[:,0],L[:,1],*R); checks(f"  and the sky left in",L[:,0]*(1-dil(4)),L[:,1],*R); rr("",L[:,0]*(1-dil(4)),L[:,1])
for ch,n_ in ((.7,3),(1.0,1)):
    L=np.array([fit(i,cut=int(ch/dt),npc=n_) for i in range(len(w))]); checks(f"line after {ch} h and {n_} common modes",L[:,0],L[:,1],*R); rr("",L[:,0],L[:,1])
