"""splice.py NAME DET: seg001 variant (out/NAME_DET.npz) + round-2 ints 76-151, exoTEDRF Stage 3 clip -> out/NAME_DET_full.npz"""
import sys
import numpy as np
from scipy.ndimage import median_filter
name, det = sys.argv[1:3]
head = np.load(f"out/{name}_{det}.npz")["flux"]
tail = np.load(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/round2/out/nom_{det}_det.npz")["flux"]
flux = np.concatenate([head, tail[head.shape[0]:]])
out = flux.copy()
filt = median_filter(flux, (11, 1))
filt[:5] = np.median(filt[5:16], axis=0)
filt[-5:] = np.median(filt[-17:-6], axis=0)
sd = np.median(np.abs(0.5 * (flux[0:-2] + flux[2:]) - flux[1:-1]), axis=0)
sd = np.where(sd == 0, np.inf, sd)
k = np.where(np.abs(flux - filt) / sd > 3)
out[k] = filt[k]
np.savez(f"out/{name}_{det}_full.npz", flux=out)
