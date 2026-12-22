import glob, json, numpy as np, pandas as pd
from pub import F, R, W
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
D=pd.read_csv(W+"pub.csv")
for p in F:
    s=pd.read_csv(R+f"{p}/{F[p]}_pinned.csv"); q=(s["rp/rs"]**2*1e6).to_numpy(); qe=(1e6*s["rp/rs"]*(s["rp/rs_err_low"]+s["rp/rs_err_hih"])).to_numpy()
    c=json.load(open(P+f"data/inhouse_reductions/{p}_MIRI_LRS/compare.json"))
    print(p, "record:", json.dumps(c)[:420])
    for a in("prod","only"):
        g=D[(D.p==p)&(D.arm==a)]; k=[int(np.argmin(abs(s.wave-w))) for w in g.wave]; e=np.hypot(g.err.to_numpy(),qe[k]); z=(g.depth.to_numpy()-q[k])/e; w=1/e**2; off=np.sum(w*z*e)/w.sum(); z=(g.depth.to_numpy()-q[k]-off)/e
        i=int(np.argmin(abs(g.wave.to_numpy()-6.9))); print(f"   {a}: median |z| {np.median(abs(z)):.2f}, beyond 2 sigma {np.sum(abs(z)>2)}/{len(z)}, bin at 6.9 {z[i]:+.2f}")
