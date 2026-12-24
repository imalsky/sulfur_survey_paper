"""Does the row step take a transit-shaped signal from the trace rows that rows without a star do not have? Real Stage 1 levels (s1lev.py).
g(c,t) = the level summed over the aperture rows about row c minus the line through the background rows, as production's own background does; scaled by the
regression of the light-curve change dW on g at the trace. b = the transit-shaped part, ppm of the star's flux. Rows away from the trace give the noise."""
import os,sys,glob,json,numpy as np,batman
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/nircam_row_median/rerun_check"); import lib as L, compare as C
H=os.environ["ROW_LEVELS"]+"/"  # folder with the levels s1lev.py writes
for V in sys.argv[1:]:
    s=C.load_settings(V,"nrcalong"); top=L.topdir(V); otop=L.old_topdir(V); lcn,lco=L.load(top),L.load(otop); t=lcn["t"]
    lev=np.full((len(t),256),np.nan)
    for f in sorted(glob.glob(H+f"{V}_00?.npz")): z=np.load(f); lev[z["n0"]-1:z["n0"]-1+len(z["lev"])]=z["lev"]
    have=np.isfinite(lev[:,30]); k=L.driver_kept(s,top,t)&L.driver_kept(s,otop,lco["t"])&have; lev=np.nan_to_num(lev)
    kk=L.driver_kept(s,top,t); cm=lambda lc:(lambda f:np.nanmean(f/np.nanmedian(f[:,kk],axis=1,keepdims=True),axis=0))(np.where(lc["mask"],np.nan,lc["flux"]))
    dW=(cm(lcn)-cm(lco))*1e6; o=L.orbit_of(json.load(open(f"{top}/orbit.json"))); q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w,q.rp,q.limb_dark,q.u=o["t0"],s["period"],o["a"],o["inc"],0.,90.,.12,"quadratic",[.3,.2]
    T=batman.TransitModel(q,t).light_curve(q); S=(1-T)/(1-T.min()); i=np.flatnonzero(k&np.isfinite(dW)); x=(t-t[i].mean())/np.ptp(t[i])
    B=np.column_stack([np.ones(i.size),S[i],x[i]]); B2=np.column_stack([B,x[i]**2]); fit=lambda y,B=B:np.linalg.lstsq(B,y[i],rcond=None)[0][1]
    def g(c,hw=9,bg=14):
        r=np.arange(max(5,c-29),min(251,c+30)); u=r-c; b=abs(u)>bg; W=np.linalg.pinv(np.column_stack([np.ones(b.sum()),u[b]])); co=lev[:,r[b]]@W.T; a=abs(u)<=hw
        return (lev[:,r[a]]-(co[:,:1]+co[:,1:]*u[a])).sum(1)
    R={c:np.corrcoef(g(c)[i],dW[i])[0,1] for c in range(26,42)}; c=min(R,key=R.get); G=g(c); sc=np.polyfit(G[i],dW[i],1)[0]; print(f"{V}: {i.size} integrations, {have.sum()} of {len(t)} with levels; trace row {c}, corr of level and light-curve change {R[c]:+.3f}")
    print(f"   transit part b of the light-curve change {fit(dW):+.0f}, from the levels at the trace {fit(G*sc):+.0f}, what the levels do not carry {fit(dW-G*sc):+.0f}; with a curved trend {fit(dW,B2):+.0f}, {fit(G*sc,B2):+.0f}")
    cs=np.arange(c+48,221); F=np.array([fit(g(z)*sc) for z in cs]); F2=np.array([fit(g(z)*sc,B2) for z in cs]); sd=np.array([(g(z)*sc)[i].std() for z in cs]); d=np.array([np.diff(g(z)[i]*sc).std()/2**.5 for z in cs])
    print(f"   {len(cs)} windows on other rows: mean {F.mean():+.0f} sd {F.std():.0f} range {F.min():+.0f} to {F.max():+.0f}; share as large as the trace's {np.mean(abs(F)>=abs(fit(G*sc))):.2f}; curved trend sd {F2.std():.0f}; rms there {np.median(sd):.0f}, at the trace {(G*sc)[i].std():.0f}; point to point {np.median(d):.0f}, {np.diff(G[i]*sc).std()/2**.5:.0f}")
    br=np.array([fit(lev[:,r]*sc*19) for r in range(5,251)]); print("   b of each row's own level times 19, means of 10 rows:",np.round([br[j:j+10].mean() for j in range(0,240,10)]).astype(int))
