import sys, glob; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np, h5py
for t,sup in (("WASP-39b_MIRI_LRS","superseded_20261223_164135"),("WASP-107b_MIRI_LRS","superseded_20261224_032928")):
    V=M.load(t); O=dict(V)
    f=glob.glob(str(M.PAPER/("data/inhouse_reductions/%s/%s/mirimage/Stage4_pub/*/*/*LCData.h5"%(t,sup))))[0]
    with h5py.File(f,"r") as h:
        O["t"],O["flux"],O["err"],O["ld"]=(np.asarray(h[k][:],float) for k in ("time","data","err","exotic-ld_quad")); O["mask"]=np.asarray(h["mask"][:])!=0
    cut=9 if t.startswith("WASP-39") else None
    for n,X in (("old LC",O),("new LC",V)):
        r=M.run(X,cut=cut) if cut else M.run(X)
        g=M.bar_from(V,r["rp"].to_numpy(),r["err"]/(2*r["rp"]),r["err"]/(2*r["rp"]))
        print(t,n,"cut",cut,"lsq ratio %.2f off %+.1f"%(g["median_error_ratio_ours_over_published"],g["offset_ppm"]),flush=True)
