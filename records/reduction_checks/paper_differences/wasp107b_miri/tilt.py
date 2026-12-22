"""Bootstrap error of the tilt of our WASP-107b MIRI spectra, alone and as differences between Stage 1-3 variants."""
import sys; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; sys.path[:0]=[O+"scratch/overnight",O+"records/reduction_checks/miri_pass_bar_traces/wasp107b"]
import glob, numpy as np, pandas as pd, mirilib as L, w107lib as W
Q=O+"scratch/par/w107_miri_s13/"; V=sys.argv[1:] or ["ctrl","dyrek_s1","dyrek_s13b"]; rng=np.random.default_rng(3); S={}
ref=W.reference(); x=ref.wave.values
def path(v): return glob.glob((v if "/" in v else Q+v)+"/data/inhouse_reductions/WASP-107b_MIRI_LRS/mirimage/Stage4_pub/S4_*/*/*LCData.h5")[0]
def slopeW(e): w=1/e**2; xm=(w*x).sum()/w.sum(); return w*(x-xm)/(w*(x-xm)**2).sum(), w/w.sum()
for v in V:
    D=L.load(path(v)); S[v]=L.fitset(D,W.OURS,250)
    f=O+f"records/reduction_checks/miri_pass_bar_traces/wasp107b/stage13/mcmc_{v}.csv"
    try: c=pd.read_csv(f).sort_values("ch"); print(v,"least squares minus emcee depth ppm: mean %.1f rms %.1f"%(((S[v]["d"]-c.depth)*1e6).mean(),((S[v]["d"]-c.depth)*1e6).std())); e=c.err.values
    except FileNotFoundError: e=S[V[0]]["e"]
    S[v]["e"]=e
n=S[V[0]]["H"].shape[1]
def rep(a,b=None):
    e=np.hypot(S[a]["e"],ref.err.values); ws,wm=slopeW(e); out=[]
    for l in (10,20,40,80,160):
        B=L.boot(S[a],S[b] if b else None,L.blocks(n,l,1000,np.random.default_rng(l))); out.append(((B@ws).std(),(B@wm).std()))
    d=(S[a]["d"]-(S[b]["d"] if b else ref.depth.values))*1e6
    print(f"{a:>11} - {b or 'Dyrek Eureka! (error: ours alone)':<34} offset {wm@d:+6.1f}, slope {ws@d:+6.1f} ppm/um; bootstrap sd by block 10/20/40/80/160: slope "+"/".join(f"{q[0]:.1f}" for q in out)+", offset "+"/".join(f"{q[1]:.1f}" for q in out),flush=True)
for v in V: rep(v)
for i,a in enumerate(V):
    for b in V[:i]: rep(a,b)
