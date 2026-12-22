import glob, numpy as np, pandas as pd
W="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"; P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for p in ("HD209458b","WASP-107b","HAT-P-12b","WASP-39b","WASP-80b"):
    s=pd.read_csv(P+f"{p}_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100.csv"); d=s["rp/rs"]**2*1e6; e=1e6*s["rp/rs"]*(s["rp/rs_err_low"]+s["rp/rs_err_hih"]); nb=(d[6]+d[8])/2
    print(p,f"survey {d[7]:.0f}+-{e[7]:.0f} (vs neighbours {d[7]-nb:+.0f})",end="")
    for a in("prod","only"):
        f=glob.glob(W+f"{a}/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage5_sci/chunk07/S5_*/*/S5_emcee_fitparams_ch*.csv")
        if not f: print(f"; {a}: none",end=""); continue
        q=pd.read_csv(f[0]).set_index("Parameter").loc["rp"]; v=q["50th"]**2*1e6; er=1e6*q["50th"]*(q["84th"]-q["16th"]) if "84th" in q else np.nan
        print(f"; {a} {v:.0f}+-{er:.0f} ({v-nb:+.0f})",end="")
    print()
