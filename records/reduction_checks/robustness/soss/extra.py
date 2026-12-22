import pandas as pd

pd.set_option("display.width", 250)
M = pd.read_csv("metrics.csv")
x = M[M.alt.str.startswith(("mask", "no_s4"))]
print(x[["target", "order", "alt", "max_bin_sig", "max_bin_um", "max_bin_err_ratio", "win_max_bin_sig", "win_max_bin_um",
         "win_max_bin_err_ratio", "win_S", "S"]].round(2).to_string(index=False))
print(M[M.alt == "base_quad"][["target", "order", "dchi2", "nbin"]].round(2).to_string(index=False))
J = pd.read_csv("junction.csv")
J["absj"] = J.junction_in_sigma.abs()
use = J[J.alt.isin(["orbit_bm", "orbit_bp", "trim_p60m", "event_step_best", "event_step_best_clip3", "event_step200"]) == False]
for t, g in use.groupby("target"):
    r = g.loc[g.absj.idxmax()]
    print(t, r.alt, round(r.junction_shift_ppm, 1), "+-", round(r.junction_sigma_ppm, 1), "sig", round(r.junction_in_sigma, 2),
          "order offset diff", round(r.order_offset_diff_ppm, 1), round(r.order_offset_diff_in_ebar, 2), "ebar")
print(J[J.alt.isin(["orbit_joint", "ld_stagger", "ld_prior0.2", "base_quad", "mask_none", "no_s4_clip"])].round(2).to_string())
