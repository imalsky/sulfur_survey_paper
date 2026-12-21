import xarray as xr, glob, numpy as np
for t in ["HD209458b","HAT-P-12b"]:
    f=glob.glob(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/{t}_MIRI_LRS/mirimage/Stage4_pub/*/*/*LCData.h5")
    print(f); d=xr.open_dataset(f[0]); print(d)
