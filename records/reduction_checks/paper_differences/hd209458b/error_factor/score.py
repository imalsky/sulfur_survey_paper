import json,csv,numpy as np
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; W=P+"scratch/xue_errors/logs/"
rows=[r for r in csv.reader(open(P+"records/published_spectra/raw/zenodo_10557924/spectra_final.csv"))][2:]
T=np.array([[float(x) for x in r] for r in rows]); T={"322":T[:37],"444":T[44:]}
import warnings; warnings.filterwarnings("ignore"); np.seterr(all="ignore")
rng=np.random.default_rng(0)
def boot(f,n,k=2000): return np.std([f(rng.integers(0,n,n)) for _ in range(k)])
for flt in ("444","322"):
    t=T[flt]; dX,eX,dS,eS=t[:,2]*1e4,t[:,3]*1e4,t[:,7]*1e4,t[:,8]*1e4; R={}
    for l in open(W+f"all{flt}.jsonl"):
        x=json.loads(l); R.setdefault(x["v"],{})[x["ch"]]=x
    print(f"== {flt}: Eureka/SPARTA published median {np.median(eX/eS):.3f}; scatter mult of ours {np.percentile([x['sm'] for x in R['K'].values()],[0,50,100]).round(3)}, /sqrt(1.82) {(np.percentile([x['sm'] for x in R['K'].values()],[0,50,100])/1.82**.5).round(3)}, n>1.6 {sum(x['sm']>1.6 for x in R['K'].values())}")
    for v,d in R.items():
        if len(set(d)&set(R["K"]))<8: continue
        c=np.array(sorted(set(d)&set(R["K"]))); 
        g=lambda D,k: np.array([D[i][k] for i in c]); e,dp=g(d,"e"),g(d,"depth"); eK,dK=g(R["K"],"e"),g(R["K"],"depth"); wl=g(d,"wl"); xe,xd=eX[c],dX[c]
        f=e/eK; q=e/xe; det=lambda y:y-np.polyval(np.polyfit(wl,y,1),wl)
        a,b=dp-dK,xd-dK; s=np.std(det(xd-dp),ddof=2); sK=np.std(det(b),ddof=2)
        tr=lambda y:np.polyfit(wl,y,1)[0]
        line=f"{v:10s} n{len(c):3d} factor/K {np.median(f):.3f} ({f.min():.2f}-{f.max():.2f}) | ours/Xue-E {np.median(q):.3f} slope {tr(q):+.3f}/um sd(ln) {np.std(np.log(q)):.3f} | ours/Xue-S {np.median(e/eS[c]):.3f} sd(ln) {np.std(np.log(e/eS[c])):.3f} | Xue-ours depth mean {np.mean(xd-dp):+.1f} sd {np.std(xd-dp,ddof=1):.1f} detrended {s:.1f} (K {sK:.1f})"
        if v!="K":
            r=lambda i:np.corrcoef(det(a)[i],det(b)[i])[0,1]; line+=f" | shift from K {a.mean():+.1f} sd {a.std():.1f}, corr with Xue-K {np.corrcoef(det(a),det(b))[0,1]:+.2f}+-{boot(r,len(c)):.2f}, slope {np.polyfit(det(a),det(b),1)[0]:+.2f}; corr ln factor with ln E/S {np.corrcoef(np.log(f),np.log(eX/eS)[c])[0,1]:+.2f}"
        print(line)
