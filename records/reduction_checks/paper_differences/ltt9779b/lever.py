"""Does the published spectrum hold the glitch? Regress (published - ours without it) on (ours with it - ours without it), bin by bin. lever.py ROOT DET"""
import sys; ROOT,det=sys.argv[1:3]
sys.path.insert(0,ROOT+"/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L, numpy as np
from score import score,line
v=L.our_visit("LTT9779b",det); m=v["mask"].copy(); k=m.copy(); k[:,856:858]=True; a=m.copy(); a[:,856:858]=False
f=lambda q: L.fit_all(v["time"],v["flux"],v["err"],q,v["orbit"],v["ld"],steps=v["steps"])[:2]
d0,e0=f(k); d1,_=f(a); x=(d1-d0)*1e6; y=(v["d_pub"]-d0)*1e6; w=v["wave"]; n=len(w)
print(ROOT.split("/")[-1],det,"glitch lever per bin: mean %.0f, scatter %.0f ppm; published - ours(out) scatter %.0f ppm"%(x.mean(),x.std(),y.std()))
A=np.c_[np.ones(n),x]; c,r,*_=np.linalg.lstsq(A,y,rcond=None); s=y-A@c; C=np.linalg.inv(A.T@A)*s.var()*n/(n-2)
print("  share of the glitch in the published spectrum: %.2f +- %.2f (1 = left in, 0 = taken out); correlation %.2f; scatter %.0f -> %.0f"%(c[1],C[1,1]**.5,np.corrcoef(x,y)[0,1],y.std(),s.std()))
A=np.c_[np.ones(n),w-w.mean(),x]; c,*_=np.linalg.lstsq(A,y,rcond=None); s=y-A@c; C=np.linalg.inv(A.T@A)*s.var()*n/(n-3)
print("  with a slope too: share %.2f +- %.2f, slope %.0f +- %.0f ppm/um; colour of the lever alone %.0f ppm/um"%(c[2],C[2,2]**.5,-c[1],C[1,1]**.5,np.polyfit(w,x,1)[0]))
g=np.array([np.corrcoef(np.roll(x,i),y)[0,1] for i in range(n)]); print("  rank among %d shifted versions: %d"%(n,(g>g[0]).sum()+1))
