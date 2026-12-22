"""What the Stage 3 background subtraction removes, WASP-107b NRS2: per published bin, the sky level summed over the
aperture rows B(t) = skylev x (2 spec_hw + 1) and the box flux F(t) (stdspec, sky already removed). Reported per bin:
B/F out of transit, and the transit depth of B and of F from in-transit-core / out-of-transit medians. If B dims with
the star (depth_B = depth_F) the subtraction removes starlight in proportion and does not change the depth; the
non-dimming part of B is what changes the depth: d(depth) = (depth_F - depth_B) x B/(F + B) when B is left in.
usage: skydepth.py LABEL SPECDATA SPEC_HW
"""
import glob
import os
import re
import sys

import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

LABEL, PATH, HW = sys.argv[1], sys.argv[2], int(sys.argv[3])
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/logs/glbs"
DET = "nrs2"
edges = np.loadtxt(f"{fl.TOP}/{DET}/bins_pub.txt")
ecf = open(glob.glob(f"{fl.TOP}/ecf/{DET}/s4_pub/*.ecf")[0]).read()
masked = {int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ecf, re.M).group(1))}
h = h5py.File(PATH, "r")
wave, xcol, t = h["wave_1d"][:], h["x"][:].astype(int), h["time"][:]
F, S = h["stdspec"][:], h["skylev"][:] * (2 * HW + 1)
h.close()
colok = np.array([c not in masked for c in xcol])
base = fl.load(DET)
print("SpecData time minus Stage 4 time (s): median", np.median(t - base["t"]) * 86400)
t = base["t"]
# in-transit core and out-of-transit integrations from the white light curve shape (our orbit)
import batman  # noqa: E402

p = batman.TransitParams()
o = fl.OURS[DET]
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], fl.PER, o["a"], o["inc"], 0.0, 90.0, 0.144, "quadratic", [0.1, 0.1]
m = batman.TransitModel(p, t).light_curve(p)
keep = fl.keep_mask(len(t))
intr = (m < 1 - 0.9 * (1 - m.min())) & keep
oot = (m == 1.0) & keep
rows = []
for lo, hi in edges:
    sel = (wave >= lo) & (wave < hi) & colok
    f, s = np.nansum(F[:, sel], 1), np.nansum(S[:, sel], 1)
    dF = 1 - np.median(f[intr]) / np.median(f[oot])
    dB = 1 - np.median(s[intr]) / np.median(s[oot])
    r = np.median(s[oot]) / np.median(f[oot])
    shift = (dF * np.median(f[oot]) + dB * np.median(s[oot])) / (np.median(f[oot]) + np.median(s[oot])) - dF
    rows.append((0.5 * (lo + hi), r, dF * 1e6, dB * 1e6, shift * 1e6))
a = np.array(rows)
W = a[:, 0]
sl = np.polyfit(W - W.mean(), a[:, 4], 1)[0]
blue, red = W < 4.2, W > 4.7
line = (f"{LABEL}: B/F out of transit median {np.median(a[:, 1]):+.2e} (blue {np.median(a[blue, 1]):+.2e}, red "
        f"{np.median(a[red, 1]):+.2e}); depth of B median {np.median(a[:, 3]):.0f} ppm vs F {np.median(a[:, 2]):.0f}; "
        f"depth change if B were left in: mean {a[:, 4].mean():+.1f} ppm, slope {sl:+.1f} ppm/um; "
        f"in-transit core {intr.sum()} ints, out {oot.sum()}")
np.savetxt(f"{OUT}/sky_{LABEL}.csv.tmp", a, delimiter=",", header="wave,B_over_F,depth_F_ppm,depth_B_ppm,shift_if_left_in_ppm")
os.replace(f"{OUT}/sky_{LABEL}.csv.tmp", f"{OUT}/sky_{LABEL}.csv")
with open(f"{OUT}/sky_{LABEL}.log.tmp", "w") as fh:
    fh.write(line + "\n")
os.replace(f"{OUT}/sky_{LABEL}.log.tmp", f"{OUT}/sky_{LABEL}.log")
print(line)
