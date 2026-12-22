import glob
import os

import pandas as pd

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a/results/"
os.makedirs(H + "perbin_visit", exist_ok=True)
extras = {"ld_kurucz_nearest", "ld_mps1_nearest", "orb_catalogue", "orb_own_lsq_white", "orb_a_plus1sig",
          "orb_a_minus1sig", "base_flat", "base_linear_ramp", "trim_end_1800s", "s3_oldS3"}
for p in ["WASP-39b", "HAT-P-26b", "TOI-1130b", "WASP-96b", "HAT-P-12b", "WASP-166b"]:
    fr = []
    for f in sorted(glob.glob(H + f"perbin/{p}_*_perbin.csv")):
        d = pd.read_csv(f)
        d["det"] = f.split(p + "_")[1].split("_")[0]
        fr.append(d)
    x = pd.concat(fr)
    x["in_verdict"] = x["alternative"].isin(extras).eq(False)
    x[["wavelength_um", "delta_ppm", "err_ppm", "alternative", "det", "err_alt_ppm", "in_verdict"]].to_csv(
        H + f"perbin_visit/{p}_perbin.csv", index=False)
    print(p, len(x), x["alternative"].nunique())
