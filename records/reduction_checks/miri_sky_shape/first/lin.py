"""Paired depths of the arms from their Stage 4 light curves: same linear model, same bad points, same block resamples (block 20 min / 16 s)."""
import sys,glob,os; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py,json,pandas as pd
from mirilib import transit
from lcfit5 import orbit
NOT=np.logical_not
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_MIRI_LRS/"; o=orbit("W39"); u=(.08,.10)
def load(d): f=glob.glob(d+"/mirimage/Stage4_sci/S4_*/*/S4_*LCData.h5"); h=h5py.File(f[-1]); return h["time"][:].astype(float),h["data"][:].astype(float),h["mask"][:].astype(bool)
arms=[a for a in ("a","b","b2","c","d","db") if os.path.exists(B+a+"/DONE4")]; S={a:load(B+a+"/data/inhouse_reductions/WASP-39b_MIRI_LRS") for a in arms}; S["prod"]=load(P); t=S["a"][0]; keep=(t-t[0])*86400>=144
for a in S: assert np.allclose(S[a][0],t)
nb=S["a"][1].shape[0]; assert nb==20,nb
print("arm a against production light curves: max |relative difference| by channel, ppm",np.round([np.nanmax(abs(S["a"][1][i]/S["prod"][1][i]-1))*1e6 for i in range(20)],0),"masks equal",np.array_equal(S["a"][2],S["prod"][2]))
lo=5+.25*np.arange(20); hi=lo+.25; tk=t[keep]; n=len(tk); L=75; rng=np.random.default_rng(5); IDX=[np.concatenate([np.arange(a,a+L) for a in rng.integers(0,n-L+1,n//L+1)])[:n] for _ in range(500)]
r1=o["r1"] or 30.; tz=tk-tk.mean(); BB=np.column_stack([np.ones(n),tz,np.exp(-r1*(tk-tk[0]))])
def dep(y,g):
    d=o["rp"]**2
    for _ in range(4):
        T=transit(tk,o,u,np.sqrt(d)); dT=(transit(tk,o,u,np.sqrt(d+1e-5))-transit(tk,o,u,np.sqrt(d-1e-5)))/2e-5; A=np.column_stack([dT,BB*T[:,None]])*g[:,None]; H=np.linalg.pinv(A); c=H@(y*g); d+=c[0]/c[1]
    c=H@(y*g); z=(y-A@c)*g; z-=z.mean(); return d*1e6,np.array([(H[0]/c[1]*z[j]).sum() for j in IDX])*1e6
def series(a,i): y=S[a][1][i][keep]; return np.where(S[a][2][i][keep],np.nan,y)
def bad(y): q=y-pd.Series(y).rolling(21,center=True,min_periods=5).median().to_numpy(); return NOT(np.isfinite(y))|(abs(q)>5*1.4826*np.nanmedian(abs(q)))
bins=[("%.2f-%.2f"%(lo[i],hi[i]),[i]) for i in range(20)]+[("%d-%d"%(5+k,6+k),list(range(4*k,4*k+4))) for k in range(5)]; five=np.load(B+"five3.npz")["WASP-39b"]; R={}
print("%-10s %16s "%("um","arm a depth")+" ".join("%14s"%(x+" - a") for x in arms[1:]+["prod"])+("%14s"%"db - d" if "db" in S else "")+"   predicted rise (optimal, k = 1)")
for nm,ii in bins:
    q={}
    for a in arms+["prod"]:
        ds=[]
        for i in ii: y=series(a,i); b=bad(series("a",i))|NOT(np.isfinite(y)); ds.append(dep(np.where(b,0,y),NOT(b)*1.))
        q[a]=(np.mean([x[0] for x in ds]),np.mean([x[1] for x in ds],0))
    R[nm]={a:v[0] for a,v in q.items()}; f=lambda x,y:"%+7.0f +-%4.0f"%(q[x][0]-q[y][0],(q[x][1]-q[y][1]).std())
    pr=np.mean([-five[i,6]*five[i,2]*1e6 for i in ii]); print("%-10s %8.0f +-%4.0f "%(nm,q["a"][0],q["a"][1].std())+" ".join("%14s"%f(x,"a") for x in arms[1:]+["prod"])+("%14s"%f("db","d") if "db" in S else ""),"  %+.0f"%pr)
json.dump(R,open(B+"lin.json","w"))
