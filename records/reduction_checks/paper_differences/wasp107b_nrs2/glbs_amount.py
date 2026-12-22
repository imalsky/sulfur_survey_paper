"""What the group-level background (GLBS) removes from the aperture, WASP-107b NRS2.

G(t) = [box flux + aperture sky, GLBS off] - [box flux + aperture sky, production (GLBS on)], per published bin: the
total signal GLBS took out of the 9 aperture rows (the Stage 3 sky is added back in both, so its choice cancels).
Decomposed by a least-squares fit G = a + b F_prod over all kept integrations (b: the part that follows the star,
which does not change a depth; a: the constant part, which dilutes or deepens the transit). Reported per bin: a/F,
b, the transit depth of G, and the depth change GLBS makes, (depth of F+G) - (depth of F), from in-transit-core and
out-of-transit medians. Compared with the measured GLBS-off minus production shift (-108 ppm/um, -90 ppm mean).
usage: glbs_amount.py SPECDATA_GLBSOFF SPECDATA_PROD SPEC_HW
"""
import glob
import os
import re
import sys

import batman
import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

OFF, PROD, HW = sys.argv[1], sys.argv[2], int(sys.argv[3])
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/logs/glbs"
DET = "nrs2"
edges = np.loadtxt(f"{fl.TOP}/{DET}/bins_pub.txt")
ecf = open(glob.glob(f"{fl.TOP}/ecf/{DET}/s4_pub/*.ecf")[0]).read()
masked = {int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ecf, re.M).group(1))}


def read(path):
    h = h5py.File(path, "r")
    out = (h["wave_1d"][:].astype(float), h["x"][:].astype(int), h["stdspec"][:].astype(float),
           h["skylev"][:].astype(float) * (2 * HW + 1))
    h.close()
    return out


w1, x1, F1, S1 = read(OFF)
w0, x0, F0, S0 = read(PROD)
assert np.array_equal(x1, x0) and np.allclose(w1, w0, rtol=0, atol=1e-4)  # reruns differ by up to 6.6e-5 um (0.1 column)
colok = np.array([c not in masked for c in x0])
t = fl.load(DET)["t"]
p = batman.TransitParams()
o = fl.OURS[DET]
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], fl.PER, o["a"], o["inc"], 0.0, 90.0, 0.144, "quadratic", [0.1, 0.1]
m = batman.TransitModel(p, t).light_curve(p)
keep = fl.keep_mask(len(t))
intr = (m < 1 - 0.9 * (1 - m.min())) & keep
oot = (m == 1.0) & keep


def depth(f):
    return 1 - np.median(f[intr]) / np.median(f[oot])


rows = []
for lo, hi in edges:
    sel = (w0 >= lo) & (w0 < hi) & colok
    f0 = np.nansum(F0[:, sel], 1)
    tot1 = np.nansum(F1[:, sel] + S1[:, sel], 1)
    tot0 = np.nansum(F0[:, sel] + S0[:, sel], 1)
    g = tot1 - tot0
    ok = keep & np.isfinite(g) & np.isfinite(f0)
    b, a = np.polyfit(f0[ok], g[ok], 1)
    fo = np.median(f0[oot])
    rows.append((0.5 * (lo + hi), a / fo, b, depth(g + 1e-30) * 1e6 if np.median(g[oot]) != 0 else np.nan,
                 (depth(tot1) - depth(tot0)) * 1e6, np.median(g[oot]) / fo))
r = np.array(rows)
W = r[:, 0]
sl = np.polyfit(W - W.mean(), r[:, 4], 1)[0]
line = (f"GLBS removed from the aperture, out of transit, median {np.median(r[:, 5]):+.2e} of F (blue third "
        f"{np.median(r[W < 4.25, 5]):+.2e}, red third {np.median(r[W > 4.75, 5]):+.2e}); fit G = a + b F: a/F median "
        f"{np.median(r[:, 1]):+.2e}, b median {np.median(r[:, 2]):+.2e}; depth(total, GLBS off) - depth(total, "
        f"production): mean {r[:, 4].mean():+.1f} ppm, slope {sl:+.1f} ppm/um")
np.savetxt(f"{OUT}/glbs_amount.csv.tmp", r, delimiter=",",
           header="wave,a_over_F,b,depth_G_ppm,depth_shift_off_minus_prod_ppm,G_over_F_oot")
os.replace(f"{OUT}/glbs_amount.csv.tmp", f"{OUT}/glbs_amount.csv")
with open(f"{OUT}/glbs_amount.log.tmp", "w") as fh:
    fh.write(line + "\n")
os.replace(f"{OUT}/glbs_amount.log.tmp", f"{OUT}/glbs_amount.log")
print(line)
