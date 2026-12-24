import sys, glob; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np, h5py
V=M.load("HD209458b_MIRI_LRS"); O=dict(V)
f=glob.glob(str(M.PAPER/"data/inhouse_reductions/HD209458b_MIRI_LRS/superseded_20261223_215616/mirimage/Stage4_pub/*/*/*LCData.h5"))[0]
with h5py.File(f,"r") as h:
    O["t"],O["flux"],O["err"],O["ld"]=(np.asarray(h[k][:],float) for k in ("time","data","err","exotic-ld_quad")); O["mask"]=np.asarray(h["mask"][:])!=0
print("old LC",f.split("data/")[-1][:90], O["flux"].shape, V["flux"].shape)
for name,kw in (("old recipe (cut 10000, no ramp)",dict(cut=10000,ramp=False)),("new recipe (cut 1415, ramp)",dict())):
    a=M.run(O,**kw); b=M.run(V,**kw)
    print("%-34s lsq err new LC / old LC: median %.3f ; depth new-old mean %+.1f ppm rms %.1f"%(name,np.median(b["err"]/a["err"]),1e6*np.mean(b["depth"]-a["depth"]),1e6*np.std(b["depth"]-a["depth"])))
