import numpy as np
a = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/spectra/c1535/seg001.npz")
b = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/spectra/seg001.npz")
for k1, k2 in (("ctrl_box", "A_box"), ("ctrl_opt", "A_opt"), ("PGb_box", "P_box"), ("PG0_opt", "P_opt")):
    r = a[k1] / b[k2] - 1
    print(k1, k2, "median rel diff", np.nanmedian(r), "rms", np.nanstd(r), "time match", np.allclose(a["time"], b["time"]))
for k in ("ctrl_box", "PGb_opt", "PG0_opt", "PGb_flat_opt", "E5_opt"):
    print(k, "median flux col 800", np.nanmedian(a[k][:, 785]))
