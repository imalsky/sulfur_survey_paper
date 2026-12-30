"""HD 209458b F322W2/F444W, WASP-107b F444W, WASP-39b F322W2: current Stage 4 pub light curves refit with the paper's orbit,
limb darkening, trim (and trend/position terms for WASP-107b), one factor at a time. Same fit forms as fitgen (earlier
depth_offsets/nircam scripts, imported). e_ours held at the base fit. Usage: paper_cases2.py VISIT"""
import sys, json, numpy as np, pandas as pd, h5py
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/nircam")
import lib as L, compare as C, fitgen as G
V=sys.argv[1]; s=C.load_settings(V,"nrcalong"); PER=s["period"]
lc=G.load(V); nch=len(lc["wave_low"])
OURS=G.our_orbit(V,PER)
edges=np.column_stack([lc["wave_low"],lc["wave_hi"]])
cases={}   # name -> dict(orb,clip,u,ypos,ywidth,quad,fit_q)
if V.startswith("HD209458b"):
    DET=V.split("_")[1]
    XUE={"t0":{"F444W":59889.72649,"F322W2":59893.25125}[DET],"per":PER,"a":8.84,"inc":86.74,"ecc":0.0,"w":90.0}
    OC={"F444W":[(0,440)],"F322W2":[(0,587)]}[DET]; XC={"F444W":[(0,990)],"F322W2":[(0,1176)]}[DET]
    U=lc["ld_quad"]
    for on,orb in (("our",OURS),("xue",XUE)):
        for cn,cl in (("our",OC),("xue",XC)):
            for ln,fq in (("fixed",False),("free",True)):
                cases[f"orbit_{on}|trim_{cn}|ld_{ln}"]=dict(orb=orb,clip=cl,u=U,fit_q=fq)
elif V=="WASP-107b_F444W":
    RAW=f"{G.PAPER}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults"
    TH={"t0":59958.247242129,"per":5.72148722,"a":18.03280,"inc":89.564,"ecc":0.054,"w":-1.92}
    OC,TC=[(0,44),(475,490)],[(475,490)]
    z=pd.read_csv(f"{G.PAPER}/records/published_spectra/pass_bar_references/WASP-107b/F444W_Welbanks.csv")
    keep=np.isin(np.round(z.wave_low,4),np.round(lc["wave_low"],4))
    q=np.loadtxt(f"{RAW}/NIRCam_F444W_ECFs/LDCoeffs_ATLAS_F444W_nl77.txt"); uth=np.column_stack(G.q_to_u(q[:,0],q[:,1]))[keep]
    # their t0 is for their epoch; our time axis holds one transit: shift their t0 by whole periods
    n=np.round((OURS["t0"]-TH["t0"])/TH["per"]); TH=dict(TH,t0=TH["t0"]+n*TH["per"])
    U=lc["ld_quad"]
    cases={"base":dict(orb=OURS,clip=OC,u=U),"orbit_theirs":dict(orb=TH,clip=OC,u=U),"ld_theirs":dict(orb=OURS,clip=OC,u=uth),
      "orbit_ld_theirs":dict(orb=TH,clip=OC,u=uth),"trim_theirs":dict(orb=OURS,clip=TC,u=U),"sys_ypos_ywidth":dict(orb=OURS,clip=OC,u=U,ypos=True,ywidth=True),
      "all_linear":dict(orb=TH,clip=TC,u=uth,ypos=True,ywidth=True),"all_quad":dict(orb=TH,clip=TC,u=uth,ypos=True,ywidth=True,quad=True),
      "all_quad_our_ld":dict(orb=TH,clip=TC,u=U,ypos=True,ywidth=True,quad=True)}
elif V=="WASP-39b_F322W2":
    Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam/carter_lc"
    P_,A_,B_,T0_=4.0552842518,11.3904973685,0.4497905049,2459791.6120684328-2400000.5
    n=np.round((OURS["t0"]-T0_)/P_); inc=float(np.degrees(np.arccos(B_/A_)))
    CO={"t0":T0_+n*P_,"per":P_,"a":A_,"inc":inc,"ecc":0.0,"w":90.0}
    with h5py.File(f"{Z}/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rlo=h["wave_low"][()].astype(float); rld=h["exotic-ld_quad"][()].astype(float)
    idx=[int(np.argmin(np.abs(rlo-a))) for a in lc["wave_low"]]; assert max(abs(rlo[idx]-lc["wave_low"]))<2e-4
    uc=rld[idx]; U=lc["ld_quad"]; OC=[(0,23)]
    print("our orbit",OURS,"Carter",CO,"LD ours-Carter median du1 %+.4f du2 %+.4f"%(np.median(U[:,0]-uc[:,0]),np.median(U[:,1]-uc[:,1])))
    cases={"base":dict(orb=OURS,clip=OC,u=U),"orbit_carter":dict(orb=CO,clip=OC,u=U),"ld_carter":dict(orb=OURS,clip=OC,u=uc),"orbit_ld_carter":dict(orb=CO,clip=OC,u=uc)}
fits={}
for name,c in cases.items():
    d,e=[],[]
    for ch in range(nch):
        f=G.Fitter(lc,ch,c["u"][ch],c["orb"],c["clip"],ypos=c.get("ypos",False),ywidth=c.get("ywidth",False),quad=c.get("quad",False))
        v=f.fit(0.12,fit_q=c.get("fit_q",False)); d.append(v["rp"])
    fits[name]=np.array(d); print("done",name,flush=True)
# base errors from the lib's own fit (e_ours held for weights)
lcL=L.load(L.topdir(V)); kept=L.driver_kept(s,L.topdir(V),lcL["t"])
fb=L.fit_all(s,lcL,L.orbit_of(json.load(open(f"{L.topdir(V)}/orbit.json"))),PER,kept=kept.copy())
rows=[]
for name,rp in fits.items():
    f=fb.copy(); f["rp"]=rp; g=L.bar(f,s)
    rows.append(dict(case=name,offset=g["offset_ppm"],slope=g["slope_ppm_per_um"],slope_sig=g["slope_over_scaled_err"],med=g["median_abs_resid_sigma"]))
    print({k:(round(v,2) if not isinstance(v,str) else v) for k,v in rows[-1].items()},flush=True)
f=fb.copy(); g=L.bar(f,s); print("production-like base (lib.fit_all):",round(g["offset_ppm"],2))
pd.DataFrame(rows).to_csv(f"out/paper_cases_{V}.csv",index=False)
