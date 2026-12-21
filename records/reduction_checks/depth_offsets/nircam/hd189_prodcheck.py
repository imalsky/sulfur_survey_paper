"""HD 189733b: the trace's saved emcee depths (s1_baseline d_emcee) against the current production depths."""
import numpy as np, pandas as pd
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks"
for det, sub in [("F322W2", "f322w2_slope"), ("F444W", "f444w_slope")]:
    s1 = pd.read_csv(f"{R}/{sub}/logs/s1_baseline.csv"); b = pd.read_csv(f"HD_bins".replace("HD_bins", f"bins_HD189733b_{det}.csv"))
    d = s1.d_emcee.to_numpy() - b.d_ours.to_numpy()
    print(det, f"trace emcee - current production: rms {np.sqrt(np.mean(d**2)):.2f}, mean {d.mean():+.2f}, max {np.abs(d).max():.2f} ppm; "
          f"trace pub - current pub max {np.abs(s1.d_pub - b.d_pub).max():.2f}")
