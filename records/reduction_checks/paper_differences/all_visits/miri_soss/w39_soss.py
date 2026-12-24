import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, h5py, numpy as np
ZEN="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/depth_offsets/carter/ZENODO"
P,A,B,T0=4.0552842518,11.3904973685,0.4497905049,2459791.6120684328-2400000.5
for det,mode in (("order1","NIRISS_SOSS_Order1"),("order2","NIRISS_SOSS_Order2")):
    V=L.setup("WASP-39b_SOSS",det)
    with h5py.File("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss/carter_r100/ZENODO/3_SPECTROSCOPIC_LIGHT_CURVES/"+mode+"/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
        rlo=h["wave_low"][()].astype(float); rld=h["exotic-ld_quad"][()].astype(float)
    # our pub bins vs record bins
    lo=V["edges"][:,0]; idx=[int(np.argmin(abs(rlo-a))) for a in lo]
    print(det,"bin match max",max(abs(rlo[idx]-lo)), "n",len(lo))
    ok=np.abs(rlo[idx]-lo)<2e-4
    n=round((V["held"]["t0"]-T0)/P); co=dict(t0=T0+n*P,per=P,a=A,inc=float(np.degrees(np.arccos(B/A))))
    print(" our orbit",V["held"],"\n Carter",co)
    # note V['held']['per'] = s['period']
    ldC=rld[idx]
    for name,orb,ld in (("ours",None,None),("Carter orbit",co,None),("Carter LD",None,ldC),("Carter orbit+LD",co,ldC)):
        g=L.bar(V,L.fit(V,orbit=orb,ld=ld)); print(" %-18s"%name,L.summ(g))
