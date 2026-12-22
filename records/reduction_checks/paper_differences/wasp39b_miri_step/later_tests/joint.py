"""Joint fit per integration and row of the raw group differences: D(col) = a P(col) + level [+ m Q(col)], columns 28-44 (level local) against the standard level from the side columns.
P = out-of-transit profile (window by window), Q = second difference of P*S (zero-sum charge redistribution, S total signal). Transit fit to sum_rows a*F. Paired block bootstrap. usage: joint.py TAG VISIT"""
import sys; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py,pickle,pandas as pd
from mirilib import fit,transit
from lcfit5 import s3file,orbit
from scipy.ndimage import median_filter
tag,v=sys.argv[1:3]; m=np.load(tag+"_meta.npz"); t=m["t"]; t=t+2400000.5 if np.median(t)<0 else t; e=m["edges"]; Z=np.load(tag+".npy",mmap_mode="r"); o=orbit(v)
with h5py.File(s3file(v),"r") as f: x=f["x"][:].astype(int); w=f["wave_1d"][:].astype(float); ts=f["time"][:].astype(float)
if abs(np.median(t)-np.median(ts))>.02: print("TIME MISMATCH",np.median(t),np.median(ts))
rows=np.arange(180,330); wl=dict(zip(x,w)); W=np.array([wl.get(r,np.nan) for r in rows]); keep=(t-t[0])*86400>=(144 if v!="W39" else 100)
for a,b in o["spots"]: keep&=np.logical_not((t>=a)&(t<=b))
u=(.08,.10); T0=transit(t,o,u,o["rp"]); oot=keep&(T0==1); nW=len(e)-1; dg=np.diff(e)
R0=[r for r in range(150) if 8.4<=W[r]<11.6]; C=np.zeros((len(t),nW,len(R0),50),np.float32)
for k in range(nW):
    c=np.asarray(Z[:,k,R0][:,:,11:61]); 
    for r in range(len(R0)):
        md=median_filter(c[:,r],size=(21,1),mode="nearest"); q=c[:,r]-md; b=abs(q)>4.5*1.4826*np.median(abs(q),0); c[:,r]=np.where(b,md,c[:,r])
    C[:,k]=c
W=W[R0]; rr=rows[R0]; cols=np.arange(11,61); BG=(cols<25)|(cols>=48); IN=(cols>=28)&(cols<=44); AP=(cols>=31)&(cols<=41)
n3=max(1,round(nW*.3)); WIN={"all":range(1 if nW>5 else 0,nW),"early":range(1 if nW>5 else 0,(1 if nW>5 else 0)+n3),"late":range(nW-n3,nW)}
def series(win,model):
    a=np.tensordot(C[:,list(win)],dg[list(win)]/dg[list(win)].sum(),axes=(1,0)) if False else np.einsum("iwrc,w->irc",C[:,list(win)],(dg[list(win)]/dg[list(win)].sum()).astype(np.float32))
    M=a[oot].mean(0).astype(float); side=M[:,BG].mean(1,keepdims=True); P=M-side
    P=np.where(P>0,P,np.maximum(P,0)+1e-6*0+P); F=P[:,AP].sum(1); out=np.empty(a.shape[:2])
    for r in range(len(R0)):
        s=M[r]; p=P[r]
        if model=="box": out[:,r]=a[:,r][:,AP].sum(1)-AP.sum()*a[:,r][:,BG].mean(1); continue
        if model=="opt": A=np.column_stack([p[IN]]); y=a[:,r][:,IN]-a[:,r][:,BG].mean(1,keepdims=True)
        else:
            y=a[:,r][:,IN]; A=[p[IN],np.ones(IN.sum())]
            if model=="flat+q": g=p*s; Q=np.zeros(50); Q[1:-1]=g[2:]-2*g[1:-1]+g[:-2]; A.append(Q[IN]/abs(Q[IN]).max()*p.max())
            A=np.column_stack(A)
            if model=="wide": y=a[:,r]; A=np.column_stack([p,np.ones(50)]); 
        wt=1/(s if model=="wide" else s[IN]); H=np.linalg.solve((A*wt[:,None]).T@A,(A*wt[:,None]).T)[0]; out[:,r]=(y@H)*F[r]
    return out
BANDS={"9-10":(W>=9)&(W<10),"10-10.5":(W>=10)&(W<10.5),"10.5-11":(W>=10.5)&(W<11),"10-11":(W>=10)&(W<11),"242-261":(rr>=242)&(rr<262),"222-241":(rr>=222)&(rr<242)}
tk=t[keep]; n=len(tk); L=max(10,int(round(20*16/np.median(np.diff(tk*86400))))); rng=np.random.default_rng(5); IDX=[np.concatenate([np.arange(a,a+L) for a in rng.integers(0,n-L+1,n//L+1)])[:n] for _ in range(500)]
import os; R1=float(os.environ.get("R1",0)) or (o["r1"] or 30.); QU=os.environ.get("QUAD")=="1"; tz=tk-tk.mean(); BB=np.column_stack([np.ones(n),tz,np.exp(-R1*(tk-tk[0]))]+([tz**2] if QU else [])); print("r1 fixed",R1,"quad",QU)
def lfit(y,bad):
    g=np.logical_not(bad); d=o["rp"]**2
    for _ in range(4):
        T=transit(tk,o,u,np.sqrt(d)); dT=(transit(tk,o,u,np.sqrt(d+1e-5))-transit(tk,o,u,np.sqrt(d-1e-5)))/2e-5; A=np.column_stack([dT,BB*T[:,None]])*g[:,None]; H=np.linalg.pinv(A); c=H@(y*g); d+=c[0]/c[1]
    c=H@(y*g); return d,H[0]/c[1],(y-A@c)*g
def dep(y):
    y=y[keep]; s=pd.Series(y); r=y-s.rolling(21,center=True,min_periods=5).median().to_numpy(); bad=abs(r)>5*1.4826*np.median(abs(r)); q=lfit(y,bad); H,z=q[1],q[2]-q[2].mean(); return q[0]*1e6,np.array([(H*z[j]).sum() for j in IDX])*1e6
S={}
for wn,wi in WIN.items():
    for mod in ("box","opt","wide","flat","flat+q"): f=series(wi,mod); S[wn,mod]={b:dep(f[:,q].sum(1)) for b,q in BANDS.items()}
CON=(("10-10.5","9-10"),("10-11","9-10"),("222-241","242-261"),("10-10.5","10.5-11")); c=lambda k,a,b:(S[k][a][0]-S[k][b][0],S[k][a][1]-S[k][b][1])
print("=====",tag,"n",n,"edges",e.tolist(),"block",L,"windows",{k:[int(e[min(q)]),int(e[max(q)+1])] for k,q in WIN.items()})
print("%-15s"%"window model"+"".join("%26s"%f"{a} - {b}" for a,b in CON)+"%18s"%"9-10 depth")
for k in S: print("%-15s"%" ".join(k)+"".join("%26s"%("%+.0f +- %.0f"%(c(k,a,b)[0],c(k,a,b)[1].std())) for a,b in CON)+"%18s"%("%.0f +- %.0f"%(S[k]["9-10"][0],S[k]["9-10"][1].std())))
print("paired")
for A,B in ((("all","flat"),("all","opt")),(("all","flat+q"),("all","flat")),(("all","flat"),("all","box")),(("late","box"),("early","box")),(("late","opt"),("early","opt")),(("late","flat"),("early","flat")),(("late","flat+q"),("early","flat+q"))): print("%-32s"%(" ".join(A)+" - "+" ".join(B))+"".join("%22s"%("%+.0f +- %.0f"%(c(A,a,b)[0]-c(B,a,b)[0],(c(A,a,b)[1]-c(B,a,b)[1]).std())) for a,b in CON))
# reviewer's statistics
ci=lambda *r:np.isin(cols,np.concatenate([np.arange(a,b) for a,b in r]))
def lin(win,h): a=np.einsum("iwrc,w->irc",C[:,list(win)],(dg[list(win)]/dg[list(win)].sum()).astype(np.float32)); return a@h.astype(np.float32)
core=ci((35,38))*1.; wing=ci((31,35),(38,42))*1.; sd=BG/BG.sum(); K={"core-3/8wing":core-wing*3/8,"core":core-3*sd,"wing":wing-8*sd}; q={}
for wn,wi in WIN.items():
    for kn,h in K.items(): f=lin(wi,h); q[wn,kn]={b:dep(f[:,z].sum(1).astype(float)) for b,z in BANDS.items()}
d=lambda k,a,b:(q[k][a][0]-q[k][b][0],q[k][a][1]-q[k][b][1])
for kn in K: print("review %-13s"%kn+"".join("%24s"%("%+.0f +- %.0f"%(d(("all",kn),a,b)[0],d(("all",kn),a,b)[1].std())) for a,b in CON))
g=[d((a,b),"10-10.5","10.5-11") for a,b in (("early","wing"),("early","core"),("late","wing"),("late","core"))]; print("review wing-core, early-late, 10-10.5 minus 10.5-11: %+.0f +- %.0f"%(g[0][0]-g[1][0]-g[2][0]+g[3][0],(g[0][1]-g[1][1]-g[2][1]+g[3][1]).std()))
pickle.dump((S,q),open(f"joint_{tag}{sys.argv[3] if len(sys.argv)>3 else str()}.pkl","wb"))
