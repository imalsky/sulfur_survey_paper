"""White depths of ours (Stage 4 sum), MAST default, paper's box flux, with pre-ingress integrations masked and with other baselines."""
import sys, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M, glob, h5py
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper"
d=np.loadtxt(P+"/scratch/wasp96b_depth/out/white_series_nrs1.txt"); t=d[:,0].astype('<f8')
lo,hi=2.8,5.2
lc=M.ours_lc(glob.glob(P+"/data/inhouse_reductions/WASP-96b/nrs1/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo,hi=lc["lo"].min(),lc["hi"].max()
u=M.stagger_quad([lo],[hi])[0]
base=np.zeros(152,bool); base[0]=True
for lab,idx in (("none",[]),("41-50",range(41,51)),("38-52",range(38,53)),("0-10 and 41-50",list(range(0,11))+list(range(41,51))),("first 30",range(0,30))):
    m=base.copy(); m[list(idx)]=True
    out=[M.fit(t,d[:,k],m|~np.isfinite(d[:,k]),u) for k in (1,2,3)]
    print(f"mask {lab:16s} ours {out[0]:.1f} mast {out[1]:.1f} theirs {out[2]:.1f}  ours-theirs {out[0]-out[2]:+.1f} mast-theirs {out[1]-out[2]:+.1f}")
