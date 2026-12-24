"""Row-step effect measured on the Stage 3 products themselves (same raw data, revision 1 vs 2): the change of the box-extracted flux
per integration, dF(t), summed over wavelength columns, as a fraction of the median flux; fitted as a + b S(t) where S is the transit
shape (1 inside at full depth, 0 out). Depth change ~ -b (ppm). Also per block of columns, and vs the trace's y position."""
import sys, glob, json, numpy as np, h5py, batman
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
res={}
for V in sys.argv[1:]:
    top=L.topdir(V); s=C.load_settings(V,"nrcalong")
    dirs=sorted(glob.glob(f"{top}/nrcalong/Stage3/S3_*")); do,dn=dirs[0],dirs[-1]
    ld=lambda d:(lambda h:{k:np.asarray(h[k][:]) for k in ("stdspec","time","centroid_y","wave_1d","skylev")})(h5py.File(glob.glob(d+"/*/*SpecData.h5")[0],"r"))
    o,n=ld(do),ld(dn); tt=o["time"]; assert np.allclose(tt,n["time"])
    orb=L.orbit_of(json.load(open(f"{top}/orbit.json"))); per=s["period"]
    kept=L.driver_kept(s,top,tt)
    q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w=orb["t0"],per,orb["a"],orb["inc"],0.,90.
    q.rp,q.limb_dark,q.u=0.12,"quadratic",[0.3,0.2]; m=batman.TransitModel(q,tt); T=m.light_curve(q); S=(1-T)/(1-T.min())
    lo,hi=(s["fit_band_um"] or [0,99]); w=o["wave_1d"]; cols=np.flatnonzero((w>=lo)&(w<=hi)&np.isfinite(o["stdspec"][0]))
    def fit(dF,F0):
        y=dF/F0; g=kept&np.isfinite(y); A=np.column_stack([np.ones(g.sum()),S[g]]); c,res_,_,_=np.linalg.lstsq(A,y[g],rcond=None)
        r=y[g]-A@c; cov=np.linalg.inv(A.T@A)*r.var(ddof=2); return c[0]*1e6,c[1]*1e6,np.sqrt(cov[1,1])*1e6
    Fo=np.nansum(o["stdspec"][:,cols],axis=1); Fn=np.nansum(n["stdspec"][:,cols],axis=1); F0=np.nanmedian(Fo[kept])
    a,b,eb=fit(Fn-Fo,F0)
    # depth in ppm of this white light for scale
    print(f"{V:18s} dF/F0 = a + b S(t): a {a:+8.1f} ppm  b {b:+8.1f} +- {eb:4.1f} ppm   (white depth ~ {(1-T.min())*1e6:.0f} ppm at LD 0.3,0.2 and rp 0.12 -- shape only)   median F0 {F0:.0f}  n cols {len(cols)}",flush=True)
    blocks=np.array_split(cols,4); bb=[]
    for bl in blocks:
        Fo_=np.nansum(o["stdspec"][:,bl],axis=1); Fn_=np.nansum(n["stdspec"][:,bl],axis=1); bb.append(fit(Fn_-Fo_,np.nanmedian(Fo_[kept]))[1])
    print("      b per quarter of columns (blue->red):",np.round(bb,1))
    # dF vs y position (trace drift) correlation after removing a + b S
    y=n["centroid_y"]; g=kept&np.isfinite(y)
    dy=y-np.nanmedian(y); dF=(Fn-Fo)/F0*1e6; A=np.column_stack([np.ones(g.sum()),S[g]]); r=dF[g]-A@np.linalg.lstsq(A,dF[g],rcond=None)[0]
    print("      corr(residual dF, y) %.2f; rms residual dF %.0f ppm; y rms %.3f px"%(np.corrcoef(r,dy[g])[0,1],r.std(),dy[g].std()))
    res[V]=dict(a=a,b=b,eb=eb,b_quarters=[float(x) for x in bb])
json.dump(res,open("out/s3_delta_%s.json"%sys.argv[1],"w"),indent=1)
