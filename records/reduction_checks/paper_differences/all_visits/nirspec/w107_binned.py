import numpy as np, pandas as pd, subprocess, io
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
def run(det, rev=None):
    pub=pd.read_csv(P+f"records/published_spectra/pass_bar_references/WASP-107b/G395H_{det.upper()}_Sing.csv")
    path=f"data/inhouse_reductions/WASP-107b_G395H/spectrum/G395H_{det.upper()}_R100.csv"
    ours=pd.read_csv(P+path,index_col=0) if rev is None else pd.read_csv(io.StringIO(subprocess.run(["git","-C",P,"show",f"{rev}:{path}"],capture_output=True,text=True,check=True).stdout),index_col=0)
    d_o=ours["rp/rs"]**2; e_o=2*ours["rp/rs"]*0.5*(ours["rp/rs_err_low"]+ours["rp/rs_err_hih"])
    dp=pub["rp/rs"]**2; ep=2*pub["rp/rs"]*0.5*(pub["rp/rs_err_low"]+pub["rp/rs_err_hih"])
    D=[];E=[];W=[];keep=[]
    for i,r in ours.iterrows():
        m=(pub["wave_low"]>=r["wave_low"]-3e-3)&(pub["wave_hig"]<=r["wave_hig"]+3e-3)&(pub["wave"]>=r["wave_low"])&(pub["wave"]<r["wave_hig"])
        if m.sum()<2: continue
        w=1/ep[m]**2; D.append((dp[m]*w).sum()/w.sum()); E.append(1/np.sqrt(w.sum())); W.append(r["wave"]); keep.append(i)
    D=np.array(D);E=np.array(E);W=np.array(W); do=d_o.loc[keep].values; eo=e_o.loc[keep].values
    sig=np.hypot(eo,E); w=1/sig**2; off=(w*(do-D)).sum()/w.sum(); diff=do-off-D
    x=W-W.mean(); coef,cov=np.polyfit(x,diff,1,w=1/sig,cov="unscaled"); chi=np.sum(((diff-np.polyval(coef,x))/sig)**2)/(len(W)-2)
    print(f"{det} rev={rev}: n{len(W)} offset {off*1e6:+.1f}  slope {coef[0]*1e6:+.1f} +- {np.sqrt(cov[0,0]*chi)*1e6:.1f} ({abs(coef[0])/np.sqrt(cov[0,0]*chi):.1f})  median|r| {np.median(np.abs(diff/sig)):.2f}  ratio(ours/ binned pub err, which assumes independent native bins) {np.median(eo/E):.2f}  native pub median err {np.median(ep)*1e6:.0f}")
for det in ("nrs1","nrs2"):
    run(det); run(det,"d5ed2f0b^")
