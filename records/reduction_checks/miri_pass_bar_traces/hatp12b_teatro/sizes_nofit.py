"""Sizes without new fits: the ramp in the production channel chains, and the background level.

usage: python -I sizes_nofit.py

Per channel of the production pub fits: medians of r0 and r1, the share of r1 samples within 5 % of either prior
edge, and the correlation of the depth with r0 and r1 over the kept samples. Slope over 5.2-10 um (ppm/um) of:
the ramp's depth effect (control minus the trace's noramp, results_hatp12b_bins.csv); the background fraction
skylev/flux per channel (a background error of 1 % of itself dilutes or deepens the depth by depth x fraction x 1 %).
"""

import glob

import h5py
import numpy as np
import pandas as pd

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
PROD = W + "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/"
rows = []
bins = np.loadtxt(PROD + "bins_pub.txt")
wave = bins.mean(1)
for ch in range(25):
    d = glob.glob(PROD + f"Stage5_pub/chunk{ch:02d}/S5_*/ap5_bg11/")[0]
    with h5py.File(d + f"S5_emcee_samples_ch{ch:02d}.h5", "r") as f:
        rp, r0, r1 = (np.asarray(f[k][()]) for k in ("rp", "r0", "r1"))
    dep = rp**2
    rows.append(
        {
            "ch": ch,
            "wave": wave[ch],
            "depth_ppm": np.median(dep) * 1e6,
            "r0_med": np.median(r0),
            "r1_med": np.median(r1),
            "r1_at_edge": np.mean((r1 < 5 + 4.75) | (r1 > 100 - 4.75)),
            "corr_depth_r0": np.corrcoef(dep, r0)[0, 1],
            "corr_depth_r1": np.corrcoef(dep, r1)[0, 1],
        }
    )
t = pd.DataFrame(rows)

lc = glob.glob(PROD + "Stage4_pub/*/ap5_bg11/*LCData.h5")[0]
with h5py.File(lc, "r") as f:
    flux = np.asarray(f["data"][()])
    sky = np.asarray(f["skylev"][()])
    mask = np.asarray(f["mask"][()]).astype(bool)
fl = np.where(mask, np.nan, flux)
sk = np.where(mask, np.nan, sky)
t["bg_over_flux"] = np.nanmedian(sk, axis=1) / np.nanmedian(fl, axis=1)
b = pd.read_csv(W + "records/reduction_checks/miri_pass_bar_traces/results_hatp12b_bins.csv")
ctrl = b[b.variant == "HAT-P-12b_MIRI_LRS"].d_ours_raw_ppm.to_numpy()
nor = b[b.variant == "noramp"].d_ours_raw_ppm.to_numpy()
t["ramp_effect_ppm"] = ctrl - nor
pd.set_option("display.width", 200)
print(t.round(4).to_string(index=False))
m = (t.wave >= 5.2) & (t.wave <= 10.0)


def slope(y):
    return np.polyfit(t.wave[m], y[m], 1)[0]


print(f"slope of the ramp's depth effect (control - noramp): {slope(t.ramp_effect_ppm.to_numpy()):+.1f} ppm/um")
bgdep = t.depth_ppm.to_numpy() * t.bg_over_flux.to_numpy() * 0.01
print(
    f"background fraction {t.bg_over_flux.min():.4f}-{t.bg_over_flux.max():.4f}; a 1 % error in the background "
    f"changes depths by {bgdep.min():.1f}-{bgdep.max():.1f} ppm, slope {slope(bgdep):+.2f} ppm/um per 1 %"
)
t.to_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_miri_why/sizes_nofit.csv", index=False)
