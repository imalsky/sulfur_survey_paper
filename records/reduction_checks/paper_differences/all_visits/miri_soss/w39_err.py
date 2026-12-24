import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np
V=M.load("WASP-39b_MIRI_LRS"); pe=2*V["fits"]["rp"]*0.5*(V["fits"]["err_lo"]+V["fits"]["err_hi"])
new=M.run(V); old=M.run(V,cut=9)
print("lsq err: old recipe (cut 9, ramp, line) / new recipe (cut 113): median %.3f"%np.median(old["err"]/new["err"]))
for n,c in (("old-recipe lsq",old),("new-recipe lsq",new)):
    g=M.bar_from(V,c["rp"].to_numpy(),c["err"]/(2*c["rp"]),c["err"]/(2*c["rp"])); print(" %-16s ratio %.2f off %+.1f slope %+.1f (%.1f) med %.2f"%(n,g["median_error_ratio_ours_over_published"],g["offset_ppm"],g["slope_ppm_per_um"],g["slope_over_scaled_err"],g["median_abs_resid_sigma"]))
print(" production new / lsq new err median %.2f"%np.median(pe/new["err"]))
