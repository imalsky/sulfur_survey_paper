"""Which fitting choice changes the 70 NRS2 bins the way the paper differs from us? Each choice is refitted on replica N. fitprint.py ROOT"""
import sys; ROOT=sys.argv[1]
sys.path.insert(0,ROOT+"/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L, numpy as np
from concurrent.futures import ProcessPoolExecutor
v=L.our_visit("LTT9779b","nrs2"); n=len(v["time"]); i=np.arange(n); T=v["time"]
m0=v["mask"]|((i<147)|(i>1665)|np.isin(i,[856,857]))[None]
def smooth_clip(ns,box):
    F=np.where(m0,np.nan,v["flux"]); m=m0.copy()
    for k in range(len(F)):
        r=F[k]/np.nanmedian(F[k]); q=np.array([np.nanmedian(r[max(0,j-box//2):j+box//2+1]) if np.isfinite(r[max(0,j-box//2):j+box//2+1]).any() else np.nan for j in range(n)]); d=r-q; s=1.4826*np.nanmedian(abs(d)); m[k]|=np.nan_to_num(abs(d))>ns*s
    return m
def win(a,b): return v["mask"]|((i<a)|(i>b)|np.isin(i,[856,857]))[None]
def orb(**k): return dict(v["orbit"],**{a:v["orbit"][a]+b for a,b in k.items()})
u=v["ld"]; o=v["orbit"]
def job(a):
    name,m,orbit,ld,kw=a; d,e,uu,c=L.fit_all(v["time"],v["flux"],v["err"],m,orbit,ld,steps=kw.pop("steps",v["steps"]),**kw); return name,d,e
g=T[np.searchsorted(i,857)] if n>857 else None
jobs=[("base",m0,o,u,{}),("free LD",m0,o,None,{}),("no LD",m0,o,u*0,{}),("u1+0.05",m0,o,u+[.05,0],{}),("u2+0.05",m0,o,u+[0,.05],{}),("quad trend",m0,o,u,dict(quad=True)),("exp ramp",m0,o,u,dict(ramp=True)),
("t0+30s",m0,orb(t0=30/86400),u,{}),("a+1%",m0,orb(a=.01*o["a"]),u,{}),("inc+0.3",m0,orb(inc=.3),u,{}),("glitch kept",v["mask"]|((i<147)|(i>1665))[None],o,u,{}),("step at glitch",m0,o,u,dict(steps=[float(g)])),
("clip 3s/20",smooth_clip(3,20),o,u,{}),("clip 3.5s/10",smooth_clip(3.5,10),o,u,{}),("start 0",win(0,1665),o,u,{}),("start 300",win(300,1665),o,u,{}),("end 1469",win(147,1469),o,u,{}),("end 1560",win(147,1560),o,u,{})]
with ProcessPoolExecutor(12) as p: R={a:(d,e) for a,d,e in p.map(job,jobs)}
b,eb=R["base"]; r=(v["d_pub"]-b)*1e6; ss=np.hypot(eb,v["e_pub"])*1e6; wv=v["wave"]; w=1/ss
def fl(y,deg=0): return y-np.polyval(np.polyfit(wv,y,deg,w=w),wv)
def slope(y): return np.polyfit(wv,y,1,w=w)[0]
print(f"paper minus N: slope {slope(r):+.1f}, rms about mean {fl(r).std():.1f}, about line {fl(r,1).std():.1f}, bins {len(r)}")
r1=fl(r,1)
for a,(d,e) in R.items():
    if a=="base": continue
    c=(d-b)*1e6; c1=fl(c,1); q=np.corrcoef(c1,r1)[0,1]; print(f"{a:15s} mean {c.mean():+7.1f} slope {slope(c):+6.1f} rms about line {c1.std():5.1f} | correlation with paper about the line {q:+.2f} ({q*len(r)**.5:+.1f} sigma) share {q*r1.std()/c1.std():+.2f} left {(r1-c1).std():.1f} | slope left {slope(r-c):+6.1f}")
np.savez(ROOT+"/fitprint.npz",wave=wv,d_pub=v["d_pub"],e_pub=v["e_pub"],**{k:np.array(x) for k,x in R.items()})
