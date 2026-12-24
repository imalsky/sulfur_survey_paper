import xarray as xr,glob,numpy as np
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
F={"444":P+"data/inhouse_reductions/HD209458b_F444W/superseded_20261223_225033/nrcalong/Stage4_pub/S4_*/ap5_bg15/*LCData.h5","322":P+"data/inhouse_reductions/HD209458b_F322W2/superseded_20261223_200511/nrcalong/Stage4_pub/S4_*/ap9_bg14/*LCData.h5"}
for k,g in F.items():
    d=xr.open_dataset(glob.glob(g)[0]); np.savez(f"lc{k}.npz",**{n:d[n].values for n in("time","data","err","mask","wave_low","wave_hi")}); print(k,d.data.shape)
