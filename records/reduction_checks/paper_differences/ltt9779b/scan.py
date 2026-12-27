import sys; ROOT,det=sys.argv[1:3]
sys.path.insert(0,ROOT+"/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L, numpy as np
from concurrent.futures import ProcessPoolExecutor
v=L.our_visit("LTT9779b",det); t=(v["time"]-v["orbit"]["t0"])*24; m0=v["mask"].copy()
if det in("nrs1","nrs2"): m0[:,856:858]=True
w=v["wave"]
def go(job):
    n,a,b,o,k=job
    m=m0|((t<a)|(t>b))[None,:]
    d,e,*_=L.fit_all(v["time"],v["flux"],v["err"],m,dict(v["orbit"],**o),v["ld"],steps=v["steps"],**k)
    r=(d-v["d_pub"])*1e6; ee=np.hypot(e,v["e_pub"])*1e6; p,C=np.polyfit(w,r,1,w=1/ee,cov=True); s=r-np.polyval(p,w)
    return n,r.mean(),r.std(),p[0],C[0,0]**.5,s.std(),np.median(e/v["e_pub"])
jobs=[("all",-9,9,{},{})]+[(f"start {a:+.2f}",a,9,{},{}) for a in(-1.6,-1.4,-1.2,-1.0,-.8,-.65)]+[(f"end {b:+.2f}",-9,b,{},{}) for b in(1.1,1.0,.9,.8,.65)]+[(f"{a:+.1f} to {b:+.1f}",a,b,{},{}) for a,b in((-1.4,1.0),(-1.2,1.0),(-1.0,1.0),(-.8,.8))]
print(ROOT.split("/")[-1],det,"times %.2f to %.2f h"%(t[0],t[-1]))
with ProcessPoolExecutor(6) as ex:
    for r in ex.map(go,jobs): print("  %-16s mean %6.1f rms %5.1f slope %6.1f +- %4.1f rms about line %5.1f err ratio %.3f"%r,flush=True)
