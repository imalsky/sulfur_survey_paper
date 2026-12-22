import glob, pandas as pd
pd.set_option("display.width",250); pd.set_option("display.max_rows",500)
df=pd.concat([pd.read_csv(f).assign(run=("r1fix" if "r1fix" in f else "free")) for f in sorted(glob.glob("out/*_metrics.csv"))])
df.to_csv("out/ALL_metrics.csv",index=False)
c=["alternative","offset_ppm","slope_band_sig","rms_shape_sig","curv_band_sig","contrast_sig","contrast_center_um","err_change_pct","n_at_bound","frac_pref_bic","white_dchi2_over_chi2red"]
for (v,r),g in df.groupby(["visit","run"]):
    if v.startswith("HD189733b") or v.startswith("WASP-39") or v.startswith("WASP-107b_F444"):
        print(v,r, "sig_med", round(g.sig_med_ppm.iloc[0],1)); print(g[c].round(2).to_string(index=False))
