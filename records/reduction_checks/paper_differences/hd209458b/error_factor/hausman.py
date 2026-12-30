"""If a fit is less informative its depth moves by sqrt(e_X^2-e_K^2): calibrated on our own pairs, then applied to Xue-K."""
import json,csv,numpy as np
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; W=P+"scratch/xue_errors/logs/"
T=np.array([[float(x) for x in r] for r in list(csv.reader(open(P+"records/published_spectra/raw/zenodo_10557924/spectra_final.csv")))[2:]]); T={"322":T[:37],"444":T[44:]}
rng=np.random.default_rng(1)
for flt in T:
    R={}
    for l in open(W+f"all{flt}.jsonl"): x=json.loads(l); R.setdefault(x["v"],{})[x["ch"]]=x
    c=sorted(R["K"]); g=lambda v,k:np.array([R[v][i][k] for i in c]); wl,eK,dK=g("K","wl"),g("K","e"),g("K","depth")
    det=lambda y:y-np.polyval(np.polyfit(wl,y,1),wl); z=lambda y:np.sqrt(np.sum(det(y)**2)/(len(y)-2))
    print("==",flt,"K median error",np.median(eK).round(1)); 
    for v in ("Kq2m1","U11","K_ramp","K_ramp_dec","G01_ramp_dec","K_c2"):
        s=np.sqrt(np.maximum(g(v,"e")**2-eK**2,0)); print(f"  {v:13s} expected {np.sqrt((s**2).mean()):5.1f} observed {z(g(v,'depth')-dK):5.1f} ratio {z(g(v,'depth')-dK)/np.sqrt((s**2).mean()):.2f}")
    X=T[flt]; s=np.sqrt(np.maximum((X[:,3]*1e4)**2-eK**2,0)); o=z(X[:,2]*1e4-dK); m=np.array([z(rng.normal(0,s)) for _ in range(20000)])
    print(f"  Xue-Eureka    expected {np.sqrt((s**2).mean()):5.1f} observed {o:5.1f} ratio {o/np.sqrt((s**2).mean()):.2f}; P(<=obs) at calibration 1.0, 0.8, 0.7: {[(m*k<=o).mean().round(4) for k in (1,.8,.7)]}")
    sp=X[:,7]*1e4; print(f"  Xue-Eureka minus Xue-SPARTA detrended {z(X[:,2]*1e4-sp):.1f}; Xue-SPARTA minus ours {z(sp-dK):.1f}; error ratio E/K {np.median(X[:,3]*1e4/eK):.3f} +- {np.std(X[:,3]*1e4/eK)/len(c)**.5:.3f}")
