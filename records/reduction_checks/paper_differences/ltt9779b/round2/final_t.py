"""NRS2 slope against the paper for chosen integration windows and glitch handling. final.py ROOT"""
import sys; ROOT=sys.argv[1]
sys.path.insert(0,ROOT+"/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec"); sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
import lib as L, numpy as np
from score import score,line
from digit import spectra
v=L.our_visit("LTT9779b","nrs2"); n=len(v["time"]); i=np.argsort(np.argsort(v["time"])); sp=spectra(); print(ROOT.split("/")[-1],"integrations",n)
out={}
for name,a,b,g in (("segment 4 only",0,1470,False),("segment 4 only, glitch out",0,1470,True),("their window 147-1665, glitch out",147,1666,True),("their window, glitch kept",147,1666,False),("all, glitch out",0,n,True),("147-1469, glitch out",147,1470,True),("0-1665, glitch out",0,1666,True)):
    if b>n: continue
    m=v["mask"]|((i<a)|(i>=b)|(g&((i==856)|(i==857))))[None,:]
    d,e,*_=L.fit_all(v["time"],v["flux"],v["err"],m,v["orbit"],v["ld"],steps=v["steps"]); r=(d-v["d_pub"])*1e6; p=np.polyfit(v["wave"],r,1,w=1/np.hypot(e,v["e_pub"]))
    print(f"  {name:36s}",line(score("LTT9779b","nrs2",v["lo"],v["hi"],d,e)),f"rms {r.std():.0f}, about line {(r-np.polyval(p,v['wave'])).std():.0f}",flush=True); out[name]=np.array([d,e])
np.savez(ROOT+"/final.npz",wave=v["wave"],lo=v["lo"],hi=v["hi"],d_pub=v["d_pub"],e_pub=v["e_pub"],**out)
