import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np, pandas as pd, glob
def b_of(o): return o["a"]*np.cos(np.radians(o["inc"]))
def inc_b(a,b): return float(np.degrees(np.arccos(b/a)))
which=sys.argv[1]
if which=="hd209":
    import xarray as xr
    V=M.load("HD209458b_MIRI_LRS"); h=V["held"]; ctrl=M.run(V); print("prod",M.summ(M.bar_from(V,V["fits"]["rp"].to_numpy())),"b ours %.4f"%b_of(h))
    ch=dict(t0=60139.98408,per=h["per"],a=8.78,inc=86.71); print("Chubb b %.4f"%b_of(ch), "dt0 s %.1f"%((ch["t0"]-h["t0"]+0)*86400 if False else (ch["t0"]-(h["t0"]))*86400))
    nc=xr.open_dataset(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant/*bin0.25*.nc")[0]); n=len(V["flux"])
    ldc=np.stack([nc.limb_darkening_coeff_u1.values[:n],nc.limb_darkening_coeff_u2.values[:n]],1)
    print("LD ours first",V["ld"][:2].round(4).tolist(),"Chubb",ldc[:2].round(4).tolist())
    for name,kw in (("Chubb t0",dict(orbit=dict(h,t0=ch["t0"]))),("Chubb a",dict(orbit=dict(h,a=8.78))),("Chubb inc",dict(orbit=dict(h,inc=86.71))),("Chubb orbit",dict(orbit=ch)),("Chubb LD",dict(ld=ldc)),("Chubb orbit+LD",dict(orbit=ch,ld=ldc)),("cut 10000 no ramp (their branch)",dict(cut=10000,ramp=False)),("cut 10000 no ramp+Chubb orbit+LD",dict(cut=10000,ramp=False,orbit=ch,ld=ldc)),("free LD",dict(free_ld=True))):
        v=M.run(V,**kw)
        if "cut" in kw:
            c2=M.run(V,cut=kw["cut"],ramp=kw["ramp"]); g=M.variant_bar(V,c2,v) if name.startswith("cut 10000 no ramp+") else M.variant_bar(V,ctrl,v)
            if name.startswith("cut 10000 no ramp+"): name+=" (vs cut-only control)"
        else: g=M.variant_bar(V,ctrl,v)
        print(" %-40s"%name,M.summ(g),"| lsq err ratio to control %.2f"%np.median(v["err"]/ctrl["err"]),flush=True)
    # error anatomy
    for name,kw in (("lsq new recipe",dict()),("lsq old recipe cut 10000 no ramp",dict(cut=10000,ramp=False)),("lsq cut 1415 no ramp",dict(ramp=False))):
        v=M.run(V,**kw); g=M.bar_from(V,v["rp"].to_numpy(),v["err"]/(2*v["rp"]),v["err"]/(2*v["rp"])); print(" err anatomy %-34s ratio %.2f off %+.1f"%(name,g["median_error_ratio_ours_over_published"],g["offset_ppm"]))
if which=="w107":
    V=M.load("WASP-107b_MIRI_LRS"); h=V["held"]; ctrl=M.run(V); print("prod",M.summ(M.bar_from(V,V["fits"]["rp"].to_numpy())),"b ours %.4f"%b_of(h))
    dy=dict(t0=59963.9687968,per=5.7214742,a=18.10815,inc=89.59059); print("Dyrek b %.4f"%b_of(dy))
    for name,kw in (("Dyrek orbit",dict(orbit=dy)),("free LD",dict(free_ld=True)),("c2 term",dict(quad=True)),("free LD+c2",dict(free_ld=True,quad=True)),("Dyrek orbit+freeLD+c2",dict(orbit=dy,free_ld=True,quad=True)),("1630 s trim ~ cut 277->+?",dict())):
        if name.startswith("1630"): continue
        v=M.run(V,**kw); g=M.variant_bar(V,ctrl,v); print(" %-30s"%name,M.summ(g),flush=True)
if which=="w39":
    V=M.load("WASP-39b_MIRI_LRS"); h=V["held"]; ctrl=M.run(V)
    co=dict(t0=h["t0"],per=4.0552842518,a=11.3904973685,inc=inc_b(11.3904973685,0.4497905049)); print("prod",M.summ(M.bar_from(V,V["fits"]["rp"].to_numpy())),"b ours %.4f Carter %.4f"%(b_of(h),b_of(co)))
    v=M.run(V,orbit=co); print(" Carter orbit (proxy for Powell's near-IR global fit)",M.summ(M.variant_bar(V,ctrl,v)))
    # sky add-back to published depths
    import compare
    s=V["s"]; pub=pd.read_csv(str(M.PAPER/s["pub_file"])); wave=0.5*(pub["wave_low"]+pub["wave_hig"])
    for lab,sky in (("sky pred 40,89,121,225,279",[40,89,121,225,279]),):
        fx=pub.copy(); fx["rp/rs"]=np.sqrt(pub["rp/rs"]**2+1e-6*np.interp(wave,[5.5,6.5,7.5,8.5,9.5],sky)); fx.to_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss/powell_sky_added.csv",index=False)
        for nm,f in (("as published",str(M.PAPER/s["pub_file"])),(lab,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss/powell_sky_added.csv")):
            g=M.C.group_bar(V["fits"],s["detector"],f,s["fit_band_um"]); print("  ",nm,M.summ(g))
if which=="w80":
    V=M.load("WASP-80b_MIRI_LRS"); h=V["held"]; ctrl=M.run(V); a=h["a"]; print("prod",M.summ(M.bar_from(V,V["fits"]["rp"].to_numpy())),"b ours %.4f"%b_of(h))
    for db in (-0.01,-0.005,0.005,0.01):
        ob=dict(h,inc=inc_b(a,b_of(h)+db)); v=M.run(V,orbit=ob); print(" b %+.3f"%db,M.summ(M.variant_bar(V,ctrl,v)),flush=True)
