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
        if best is None or ch<best[0]: best=(ch,rp0**2*1e6+c[0]/c[1])
    return best[1]
def rep(name,D):
    W=1/(EC**2+120**2); a=D-C; off=(a*W).sum()/W.sum(); sl=np.polyfit(w,a,1,w=W**.5)[0]; b=D-TE; print(f"{name:42s} minus CASCADe: mean {off:+5.0f} median {np.median(a):+5.0f} slope {sl:+5.0f} | minus TEATRO: median {np.median(b):+5.0f} slope {np.polyfit(w,b,1)[0]:+5.0f} | median depth {np.median(D):.0f}")
prod=pd.concat([pd.read_csv(c).set_index("Parameter")["50th"].rename(int(c.rsplit("_ch",1)[1].split(".")[0])) for c in glob.glob(T+"mirimage/Stage5_pub/**/S5_emcee_fitparams_ch*.csv",recursive=True)],axis=1); rep("production (sampled, with GP)",np.array([prod[i]["rp"]**2*1e6 for i in range(len(w))]))
M={"ramp+line+position (production, no GP)":dict(ramp=1,pos=1),"ramp+line":dict(ramp=1),"line, cut 50":dict(cut=50),"line, cut 100":dict(cut=100),"line, cut 200":dict(cut=200),"line, cut 250":dict(cut=250),"line+position, cut 200":dict(cut=200,pos=1),"ramp+line, cut 50":dict(cut=50,ramp=1),"ramp+line, cut 100":dict(cut=100,ramp=1),"quadratic, cut 200":dict(cut=200,deg=2),"1 common mode+line, cut 0":dict(npc=1),"3 common modes+line, cut 0":dict(npc=3),"1 common mode+line, cut 100":dict(npc=1,cut=100),"3 common modes+line, cut 100":dict(npc=3,cut=100),"3 common modes+line, cut 200":dict(npc=3,cut=200)}
for k,v in M.items(): rep(k,np.array([fit(i,**v) for i in range(len(w))]))
print("published CASCADe minus TEATRO: median %+.0f"%np.median(C-TE))
