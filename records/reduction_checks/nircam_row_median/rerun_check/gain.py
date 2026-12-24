"""Is the whole row level in the starlit columns too? k = -cov(old light curve, change)/var(change), the share of the subtracted level that the old light curve
holds: 1 = subtract all of it. White light (mean of channels), per amplifier, and for blocks of 1, 10 and 40 integrations (transit and line fitted out)."""
import sys,json,numpy as np
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/nircam_row_median/rerun_check"); import lib as L, compare as C, batman
for V in ["WASP-80b_F322W2","WASP-107b_F322W2","GJ3470b_F322W2","HD209458b_F322W2","WASP-39b_F322W2","WASP-80b_F444W","WASP-107b_F444W","GJ3470b_F444W","HD209458b_F444W"]:
    s=C.load_settings(V,"nrcalong"); top=L.topdir(V); otop=L.old_topdir(V); lcn,lco=L.load(top),L.load(otop); t=lcn["t"]; k=L.driver_kept(s,top,t)&L.driver_kept(s,otop,lco["t"])
    o=L.orbit_of(json.load(open(f"{top}/orbit.json"))); q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w=o["t0"],s["period"],o["a"],o["inc"],0.,90.; w=lcn["edges"].mean(1)
    def cm(lc,c): f=np.where(lc["mask"],np.nan,lc["flux"])[c]; return np.nanmean(f/np.nanmedian(f[:,k],axis=1,keepdims=True),axis=0)
    out=[]
    parts=[("all",np.ones(w.size,bool))]+([("2.45-2.89",w<2.89),("2.89-3.39",(w>2.89)&(w<3.39)),("3.39-3.95",w>3.39)] if "322" in V else [])
    for nm,c in parts:
        a,b=cm(lcn,c),cm(lco,c); i=np.flatnonzero(k&np.isfinite(a)&np.isfinite(b)); x=t[i]-t[i].mean()
        basis=[np.ones(i.size),x]
        for rp in (.1,.1002):
            for u in ([.1,.1],[.2,.2],[.05,.3]): q.rp,q.limb_dark,q.u=rp*(1.2 if rp else 1),"quadratic",u; basis.append(batman.TransitModel(q,t[i]).light_curve(q))
        A=np.column_stack(basis); f=lambda y:y-A@np.linalg.lstsq(A,y,rcond=1e-10)[0]; ro,d=f(b[i]),f((a-b)[i]); r=[]
        for n in (1,10,40):
            m=len(d)//n; B=lambda y:y[:m*n].reshape(m,n).mean(1); D,O=B(d),B(ro); kk=-(D@O)/(D@D); e=np.std(O+kk*D)/np.sqrt(D@D); r.append(f"{kk:.2f}+-{e:.2f} (rms {O.std()*1e6:.0f} to {(O+D).std()*1e6:.0f})")
        out.append(nm+" "+", ".join(r))
    print(V,"|"," | ".join(out),flush=True)
