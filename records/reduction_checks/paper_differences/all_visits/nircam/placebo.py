"""Is the grey depth change of the row step larger than the removed noise could make? Common-mode difference of the Stage 4 pub light
curves, dW(t) = mean over channels of (new - old), each normalised by its median. Fit a + b S(t) + c x at the real transit and at fake
transit times (same shape shifted over the out-of-transit data, no overlap with the real one; the earlier 'fake dip' test of the MIRI work)."""
import sys, json, numpy as np, batman
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
VIS=["WASP-80b_F322W2","WASP-107b_F322W2","GJ3470b_F322W2","WASP-39b_F322W2","HD209458b_F322W2","WASP-80b_F444W","WASP-107b_F444W","GJ3470b_F444W","HD209458b_F444W"]
for V in VIS:
    s=C.load_settings(V,"nrcalong"); top=L.topdir(V); otop=L.old_topdir(V); per=s["period"]
    lcn,lco=L.load(top),L.load(otop); kn=L.driver_kept(s,top,lcn["t"]); ko=L.driver_kept(s,otop,lco["t"]); k=kn&ko
    def cm(lc):
        f=lc["flux"].copy(); f[lc["mask"]]=np.nan; med=np.nanmedian(f[:,k],axis=1,keepdims=True); return np.nanmean(f/med,axis=0)
    dW=cm(lcn)-cm(lco); t=lcn["t"]
    orb=L.orbit_of(json.load(open(f"{top}/orbit.json")))
    q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w=orb["t0"],per,orb["a"],orb["inc"],0.,90.; q.rp,q.limb_dark,q.u=0.12,"quadratic",[0.3,0.2]
    m=batman.TransitModel(q,t); T=m.light_curve(q); S=(1-T)/(1-T.min())
    idx=np.flatnonzero(k&np.isfinite(dW)); x=(t-t[idx].mean())
    intr=np.flatnonzero(S>0)            # integrations with any transit signal
    i0,i1=intr[0],intr[-1]; L_=i1-i0+1
    def fit(Sx):
        A=np.column_stack([np.ones(idx.size),Sx[idx],x[idx]]); c=np.linalg.lstsq(A,dW[idx],rcond=None)[0]; return c[1]*1e6
    btrue=fit(S)
    A=np.column_stack([np.ones(idx.size),S[idx],x[idx]]); c=np.linalg.lstsq(A,dW[idx],rcond=None)[0]; r=dW[idx]-A@c
    rng=np.random.default_rng(1); out={}
    for Lb in (20,60,150):   # block length in integrations (about 7, 20, 50 min at ~21 s)
        bs=[]
        nb=int(np.ceil(idx.size/Lb))
        for _ in range(2000):
            st=rng.integers(0,idx.size,nb); rr=np.concatenate([np.roll(r,-j)[:Lb] for j in st])[:idx.size]
            y=A@c+rr; bs.append(np.linalg.lstsq(A,y,rcond=None)[0][1]*1e6)
        out[Lb]=np.std(bs)
    bs=np.array(list(out.values()))
    print(f"{V:18s} b(true) {btrue:+7.1f} ppm (flux; = -depth change x ~1.15); block-bootstrap sigma_b for blocks of 20/60/150 integrations: {out[20]:.1f} {out[60]:.1f} {out[150]:.1f};  |b|/sigma {abs(btrue)/out[20]:.1f} {abs(btrue)/out[60]:.1f} {abs(btrue)/out[150]:.1f}; integration cadence {np.median(np.diff(t))*86400:.1f} s",flush=True)
