"""Units of the Stage 4 bin flux (sum or mean of Stage 3 columns) and the additive flux per column a dilution needs
for the -51 ppm step (two bands split at 4.65 um) and for the -114 ppm white offset."""
import h5py
import numpy as np
T = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/nrs2"
with h5py.File(f"{T}/Stage4_pub/S4_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S4_hatp1b_nrs2_ap4_bg8_LCData.h5") as h:
    D = np.array(h["data"]); M = np.array(h["mask"]).astype(bool); lo = np.array(h["wave_low"]); hi = np.array(h["wave_hi"])
    print("data units", h["data"].attrs.get("units"))
with h5py.File(f"{T}/Stage3/S3_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5") as h:
    O = np.array(h["optspec"]); w = np.array(h["wave_1d"])
F = np.nanmedian(np.where(M, np.nan, D)[:, :400], axis=1)
r_mean, r_sum = [], []
for i in range(len(lo)):
    s = (w >= lo[i]) & (w < hi[i])
    col = np.nanmedian(O[:400][:, s], axis=0)
    r_mean.append(F[i] / col.mean()); r_sum.append(F[i] / col.sum())
print(f"bin flux / mean of its columns: median {np.median(r_mean):.4f}; / sum: median {np.median(r_sum):.4f}")
wm = 0.5 * (lo + hi)
d = 13870e-6
up = wm > 4.65
k = np.mean(1 / F[up]) - np.mean(1 / F[np.logical_not(up)])
print(f"per-column flux blue {F[np.logical_not(up)].mean():.0f}, red {F[up].mean():.0f} e")
print(f"b for a -51 ppm step: {51e-6 / (d * k):.0f} e per column")
print(f"b for a -114 ppm white offset: {114e-6 / d * np.mean(F):.0f} e per column (white = mean over columns)")
print(f"b for the -105.6 ppm mean spectral offset: {105.6e-6 / (d * np.mean(1 / F)):.0f} e per column")
