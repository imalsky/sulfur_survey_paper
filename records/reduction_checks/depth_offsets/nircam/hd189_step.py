"""HD 189733b F322W2: bar-weighted offset below and above 3.05 um, production and Zhang-all refit (s6 of the trace)."""
import numpy as np, pandas as pd
H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/nircam"
b = pd.read_csv(f"{H}/bins_HD189733b_F322W2.csv")
s6 = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope/logs/s6_x_wave_all.csv")
s3 = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope/logs/s3_sys.csv")
s1 = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope/logs/s1_baseline.csv")
w = 1 / (b.e_ours**2 + b.e_pub**2)
for name, d in [("production", b.d_ours), ("Zhang all (s6) + production - rerun base", b.d_ours + s6["Zhang all"] - s6["rerun base (drift on)"]),
                ("Zhang orbit (s3) + production - lsq base", b.d_ours + s3["orbit Zhang adopted (8.884, 0.66655)"] - s1.d_lsq)]:
    for lab, m in [("< 3.05", b.wave < 3.05), (">= 3.05", b.wave >= 3.05)]:
        x = (d - b.d_pub)[m]; ww = w[m]
        o = np.sum(ww * x) / np.sum(ww); e = np.sqrt(np.sum(ww * (x - o) ** 2) / (m.sum() - 1) / np.sum(ww))
        print(f"{name:45s} {lab:8s} n={m.sum():2d} offset {o:+7.1f} +- {e:4.1f}")
