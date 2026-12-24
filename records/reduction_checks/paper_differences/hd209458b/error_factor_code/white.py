"""White-light errors on t0, a/R*, i our own light curves allow, against Xue et al.'s Table 1. The extra noise the depth errors need, if shared by all channels, must show here."""
import numpy as np,batman,json
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for f,V in(("322","HD209458b_F322W2"),("444","HD209458b_F444W")):
    L=np.load(f"lc{f}.npz"); t=L["time"]; d=np.where(L["mask"],np.nan,L["data"]); med=np.nanmedian(d,1); W=np.nansum(np.where(np.isfinite(d),d,med[:,None]),0); W/=np.median(W[:500])
    o=list(json.load(open(P+V+"/compare.json"))["orbit"].values())[0]; t0=o["t0_bjd_tdb"]; t0=t0-(2400000.5 if t[0]<1e5 else 0)
    def mod(q):
        p=batman.TransitParams(); p.t0,p.a,p.inc,p.rp=q[:4]; p.per=3.52474859; p.ecc=0;p.w=90;p.limb_dark="quadratic";p.u=[q[6],q[7]]
        return batman.TransitModel(p,t).light_curve(p)*(q[4]+q[5]*(t-t.mean()))
    q=np.array([t0,o["a_rs"],o["inc"],o["rp"],1,0,.05,.1]); h=np.array([1e-5,1e-3,1e-3,1e-5,1e-6,1e-5,1e-3,1e-3])
    for _ in range(5):
        J=np.stack([(mod(q+h*(np.arange(8)==k))-mod(q-h*(np.arange(8)==k)))/2/h[k] for k in range(8)],1); r=W-mod(q); s=1.4826*np.median(abs(r-np.median(r))); g=abs(r)<5*s; q=q+np.linalg.lstsq(J[g],r[g],rcond=None)[0]
    r=W-mod(q); sd=r[g].std(); dif=np.diff(W)[g[1:]].std()/2**.5; res={}
    def red(m): n=len(r)//m; return np.nanmean(np.where(g,r,np.nan)[:n*m].reshape(n,m),1).std()*m**.5
    print(V,"white scatter ppm %.0f, from differences %.0f; binned to 50 / 200 / 500 integrations, scaled up: %.0f %.0f %.0f"%(sd*1e6,dif*1e6,red(50)*1e6,red(200)*1e6,red(500)*1e6))
    for nm,ks in(("all free, LD free",range(8)),("orbit free, LD fixed",range(6)),("t0 free, a and i fixed, LD fixed",[0,3,4,5])):
        ks=list(ks); C=np.linalg.inv(J[g][:,ks].T@J[g][:,ks])**1; e=np.sqrt(np.diag(C))*sd; print("  ",nm,"t0 %.1f microdays"%(e[ks.index(0)]*1e6),*( ["a/R* %.4f i %.4f"%(e[1],e[2])] if 1 in ks else []),"depth %.1f ppm"%(2*q[3]*e[ks.index(3)]*1e6))
