import sys, numpy as np, h5py
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L
from lib import R
v = L.our_visit("HAT-P-12b", "nrs1"); top = R.topdir_of("HAT-P-12b")
with h5py.File(R.lc_file(top, "nrs1", "pub"), "r") as h:
    t = h["time"][()]; f = h["flux_white"][()]; e = h["err_white"][()]; m = h["mask_white"][()].astype(bool)
o = v["orbit"]; ph = (t - o["t0"] + 0.5 * o["per"]) % o["per"] - 0.5 * o["per"]
dur = o["per"] / np.pi / o["a"] * 1.0
oot = (np.abs(ph) > 0.7 * dur) & np.logical_not(m) & np.isfinite(f)
x = t[oot] - t[oot].mean(); c = np.polyfit(x, f[oot], 1); r = f[oot] - np.polyval(c, x)
print("N integrations", len(t), "cadence s", np.median(np.diff(t)) * 86400, "oot points", oot.sum())
print("white-light out-of-transit rms (line removed) ppm:", np.std(r) / np.median(f[oot]) * 1e6, " median stated err ppm:", np.median(e[oot]) / np.median(f[oot]) * 1e6)
print("per-integration rms scaled to 28 s cadence (x sqrt(cad/28)):", np.std(r) / np.median(f[oot]) * 1e6 * np.sqrt(np.median(np.diff(t)) * 86400 / 28.0))
