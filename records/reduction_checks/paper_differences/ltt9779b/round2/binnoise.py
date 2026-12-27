"""Which variant makes the bins noisy that are noisy in the paper? Scatter of each bin's light curve over the base's, against the paper's error-bar jumps."""
import glob, os, sys
import h5py, numpy as np
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
N = np.load(W + "N/final.npz"); w = N["wave"]; r = N["e_pub"] / N["their window 147-1665, glitch out"][1]
base = np.polyfit(w, r, 3, w=1 / (0.03 + abs(r - np.median(r)))); rp = r / np.polyval(base, w)
def noise(arm):
    p = sorted(glob.glob(W + arm + "/data/inhouse_reductions/LTT9779b/nrs2/Stage4_pub/**/*LCData.h5", recursive=True))[-1]
    with h5py.File(p, "r") as h: F, m = h["data"][()].astype(float), h["mask"][()].astype(bool)
    if F.shape[1] > 300: F, m = F[:, 1470:1666], m[:, 1470:1666]
    F = np.where(np.logical_or(m, np.isnan(F)), np.nan, F); F = F / np.nanmedian(F, 1)[:, None]
    return np.nanstd(F, 1)
b = noise("fast/base"); rows = []
for a in [os.path.basename(p) for p in glob.glob(W + "fast/*")]:
    try: q = noise("fast/" + a) / b
    except IndexError: continue
    s = q.std(); rows.append((np.corrcoef(q, rp)[0, 1] if s > 1e-6 else 0, a, s, np.flatnonzero(q > 1.08)))
print("paper jumps in bins", np.flatnonzero(rp > 1.09))
for c, a, s, j in sorted(rows, key=lambda z: -z[0]): print(f"{a:10s} corr {c:+.2f}, bin-to-bin change {s:.3f}, noisier bins {j}")
