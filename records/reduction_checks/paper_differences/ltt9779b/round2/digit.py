"""Digitise the paper's figures: the three NIRSpec reductions, the free-LD spectrum, the LD coefficients, the NRS2 white light curve."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
import numpy as np
from figs import paths,B
def lin(p0,v0,p1,v1): return lambda p: v0+(np.asarray(p)-p0)*(v1-v0)/(p1-p0)
def pick(f): return {m:xy for _,m,xy in paths(open(B+f"png/{f}.txt").read())}
def spectra():
    p=pick("Eureka_Tiberius_Comparison"); x=lin(722.187544,4.5,879.270346,5.0); y=lin(115.252762,.0018,353.660364,.0024); r={}
    for n,(a,b) in {"opt":(0,4),"main":(8,12),"tib":(16,20)}.items():
        for det,k in (("nrs1",a),("nrs2",b)):
            L,R,D,U=(p[f"M{k+i}"] for i in range(4)); r[n,det]=dict(lo=x(L[:,0]),hi=x(R[:,0]),d=y(L[:,1]),e=(y(U[:,1])-y(D[:,1]))/2)
    p=pick("NIRSpec_Free_vs_Exotic_Coefficients"); x=lin(265.773706,3.0,890.750372,5.0); y=lin(92.00102,.0015,451.898287,.00325)
    for n,(a,b) in {"freeld":(0,4),"exold":(8,12)}.items():
        for det,k in (("nrs1",a),("nrs2",b)):
            L,R,D,U=(p[f"M{k+i}"] for i in range(4)); r[n,det]=dict(lo=x(L[:,0]),hi=x(R[:,0]),d=y(L[:,1]),e=(y(U[:,1])-y(D[:,1]))/2)
    return r
def ld():
    p=pick("u1_u2_free_vs_exotic_highlighted"); return lin(512.984307,0,584.732622,.5)(p["M3"][:,1]),lin(188.991418,0,263.571973,.5)(p["M7"][:,1])
def white():
    p=pick("NRS2_White_Light_Curve_cleaned")["M0"]; return 60600+lin(140.014502,.74,714.571633,.86)(p[:,0]),lin(90.38502,.998,355.281778,1.001)(p[:,1])
if __name__=="__main__":
    s=spectra()
    for k,v in s.items(): print(k,len(v["d"]),v["lo"][:3].round(4),v["hi"][:3].round(4),(v["d"][:3]*1e6).round(1),(v["e"][:3]*1e6).round(1))
    u1,u2=ld(); print("u1",u1[[0,25,26,40,60]].round(4),"u2",u2[[0,25,26,40,60]].round(4))
    t,f=white(); print("white",len(t),t[0],t[-1],np.diff(t)[:5]*86400,np.unique(np.round(np.diff(t)/np.median(np.diff(t))).astype(int),return_counts=True))
