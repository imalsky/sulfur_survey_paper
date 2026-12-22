"""WASP-39b MIRI, step past 10 um from raw ramps: group windows, brighter-fatter file, columns across the trace, background. Block bootstrap (20 integrations), paired."""
import sys; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py,json
from mirilib import fit,transit,blocks
from lcfit5 import s3file,VISITS
from scipy.ndimage import median_filter
def pclip(c):
    """replace per-pixel 4.5 sigma outliers in time (cosmic rays, no jump step here) by a 21-point running median"""
    c=c[:,:,11:61].copy(); k=0
    for r in range(c.shape[1]):
        m=median_filter(c[:,r],size=(21,1),mode="nearest"); q=c[:,r]-m; b=abs(q)>4.5*1.4826*np.median(abs(q),0); c[:,r]=np.where(b,m,c[:,r]); k+=b.sum()
    z=np.full(c.shape[:2]+(72,),np.nan,np.float32); z[:,:,11:61]=c; print("clipped %.4f"%(k/c.size),flush=True); return z
Z_=np.load("cube_w39.npz"); Z={k:(pclip(Z_[k]) if k in ("all","early","mid","late","no5","last","deflin","custom") else Z_[k]) for k in Z_.files}; P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
with h5py.File(s3file("W39"),"r") as f: x=f["x"][:].astype(int); w=f["wave_1d"][:].astype(float); t=f["time"][:].astype(float)
wl=dict(zip(x,w)); rows=np.arange(130,400); W=np.array([wl.get(r,np.nan) for r in rows]); d=json.load(open(P+"data/inhouse_reductions/WASP-39b_MIRI_LRS/orbit.json"))["detectors"]["mirimage"]
o=dict(t0=d["t0_bmjd"],per=VISITS["W39"]["period"],a=d["a_rs"],inc=d["inc"]); 
try: transit(t[:3],o,(.08,.1),.14)
except Exception as e: import inspect; print(inspect.getsource(transit)); raise
CUT=6; rng=np.random.default_rng(5); n=len(t)-CUT; L=20; IDX=[np.concatenate([np.arange(a,a+L) for a in rng.integers(0,n-L+1,n//L+1)])[:n] for _ in range(600)]
AP=np.arange(31,42); BG=np.r_[11:25,48:61]
def clip(y):
    s=np.copy(y); m=np.zeros(len(s),bool)
    import pandas as pd
    for _ in range(3): r=s-pd.Series(np.where(m,np.nan,s)).rolling(21,center=True,min_periods=5).median().to_numpy(); m=abs(r)>5*1.4826*np.nanmedian(abs(r))
    return m
def dep(y):
    m=clip(y); q=fit(t[CUT:],y[CUT:],np.full(n,np.median(y)*1e-2),m[CUT:],o,(.08,.10)); H,r=q[1],q[2]-q[2].mean(); return q[0]*1e6,np.array([(H*r[j]).sum() for j in IDX])*1e6
sel=lambda a,b:(W>=a)&(W<b); row=lambda a,b:(rows>=a)&(rows<b)
B={"9-10":sel(9,10),"10-10.5":sel(10,10.5),"10-11":sel(10,11),"242-261":row(242,262),"222-241":row(222,242),"7-9":sel(7,9)}
CON=(("10-10.5","9-10"),("10-11","9-10"),("222-241","242-261"))
def series(K,b): C=Z[K][:,b]; return (C[...,AP].sum(-1)-len(AP)*C[...,BG].mean(-1)).sum(1).astype(float)
S={}
for K in ("all","early","mid","late","no5","last","deflin","custom"): S[K]={b:dep(series(K,m)) for b,m in B.items()}
print("windows",Z["wins"].tolist()); print("%-8s"%"window"+"".join("%30s"%f"{a} minus {b}" for a,b in CON)+"%24s"%"9-10 depth")
c=lambda K,a,b:(S[K][a][0]-S[K][b][0],S[K][a][1]-S[K][b][1])
for K in S: print("%-8s"%K+"".join("%30s"%("%+.0f +- %.0f"%(c(K,a,b)[0],c(K,a,b)[1].std())) for a,b in CON)+"%24s"%("%.0f +- %.0f"%(S[K]["9-10"][0],S[K]["9-10"][1].std())))
print("paired differences")
for a_,b_ in (("deflin","all"),("custom","deflin"),("late","early"),("mid","early"),("no5","all"),("last","all")): print("%-16s"%f"{a_} - {b_}"+"".join("%30s"%("%+.0f +- %.0f"%(c(a_,a,b)[0]-c(b_,a,b)[0],(c(a_,a,b)[1]-c(b_,a,b)[1]).std())) for a,b in CON))
print("\ncolumns across the trace, window all, own depth of each column set (background subtracted): rows 222-241 minus 242-261; a brighter-fatter effect has core and wing of opposite sign")
C=Z["all"]; bg=C[...,BG].mean(-1)
for nm,cc in (("36",[36]),("35,37",[35,37]),("34,38",[34,38]),("33,39",[33,39]),("32,40",[32,40]),("31,41",[31,41]),("31-35",range(31,36)),("37-41",range(37,42))):
    q={b:dep((C[:,B[b]][...,list(cc)].sum(-1)-len(cc)*bg[:,B[b]]).sum(1).astype(float)) for b in ("222-241","242-261","9-10","10-10.5")}
    print("%-7s"%nm,"  ".join("%s minus %s: %+6.0f +- %4.0f"%(a,b,q[a][0]-q[b][0],(q[a][1]-q[b][1]).std()) for a,b in (("222-241","242-261"),("10-10.5","9-10"))))
print("\nbackground columns: transit-shaped part, % of the aperture star flux per 11 columns (a glow that follows the star would show here)")
T=transit(t,o,(.08,.1),.1448)-1; tm=t-t.mean(); X=np.column_stack([np.ones_like(t),tm,tm**2,np.exp(-40*(t-t[0])),T])[CUT:]
for nm,cc in (("11-24",range(11,25)),("48-60",range(48,61)),("25-30",range(25,31)),("42-47",range(42,48))):
    r=[]
    for b in ("242-261","222-241"):
        y=C[:,B[b]][...,list(cc)].mean(-1).mean(1).astype(float)[CUT:]; F=(series("all",B[b]).mean()/B[b].sum()); H=np.linalg.pinv(X)[-1]; a=H@y; e=(y-X@np.linalg.lstsq(X,y,rcond=None)[0]); s=np.std([(H*e[j]).sum() for j in IDX]); r.append("rows %s: %+.2f +- %.2f %%"%(b,1100*a/F,1100*s/F))
    print("%-6s"%nm,"  ".join(r))
print("\nper-row curvature of the mean ramp (last third minus first third pair difference, % of mean), trace columns summed minus background; a charge-level cause at row 242 needs a jump there")
R=Z["ramp"].astype(float); ng=R.shape[0]; s=(R[...,AP].sum(-1)-11*R[...,BG].mean(-1))[5:ng-1]; dd=np.diff(s,axis=0); k=len(dd)//3; cv=100*(dd[-k:].mean(0)-dd[:k].mean(0))/dd.mean(0)
print([("%d-%d"%(r,r+9),round(float(np.median(cv[(rows>=r)&(rows<r+10)])),2)) for r in range(202,292,10)])

print("\ncharge-level response: mean of ln(late/early slope) of the aperture star flux per row, out of transit; -4.6 % of response is needed for the step")
oot=np.ones(len(t),bool); oot[:CUT]=False; oot&=(transit(t,o,(.08,.1),.1448)==1)
g=lambda K:(Z[K][oot][...,AP].sum(-1)-11*Z[K][oot][...,BG].mean(-1)).mean(0).astype(float)
q=100*np.log(g("late")/g("early"))
for a,b in ((282,302),(262,282),(242,262),(222,242),(202,222)): v=q[row(a,b)]; print("rows %d-%d: %+.2f +- %.2f %%"%(a,b-1,np.median(v),1.25*1.4826*np.median(abs(v-np.median(v)))/20**.5))
