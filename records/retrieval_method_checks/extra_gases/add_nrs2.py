"""Copy the WASP-107b fit input and append the NRS2 bins (never fitted by the survey)."""

import shutil, glob, csv, numpy as np

A = "/scratch/imalsky/unknowns/ck/wasp107b/"
B = "/scratch/imalsky/unknowns/ck2/wasp107b/"
for f in glob.glob(A + "*"):
    if not f.endswith("observations.npz"):
        shutil.copy(f, B)
o = dict(np.load(A + "observations.npz"))
print({k: (v.shape, v.dtype) for k, v in o.items()})
print(o["wl_lo"][:3], o["wl_hi"][:3], o["wl"][:3])
f = glob.glob(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_G395H/spectrum/*NRS2*R100.csv"
)[0]
R = list(csv.reader(open(f)))
T = {k: np.array([float(r[i]) for r in R[1:]]) for i, k in enumerate(R[0])}
lo, hi = T["wave_low"], T["wave_hig"]
print("columns", list(T), lo[:3], hi[:3])
w = T["wave"]
hw = np.where(hi < lo, hi, (hi - lo) / 2) if not (hi > lo).all() else (hi - lo) / 2
hw = np.where(hw < 0.1, hw, hi)
d = T["rp/rs"] ** 2
s = 2 * T["rp/rs"] * (T["rp/rs_err_low"] + T["rp/rs_err_hih"]) / 2
k = np.isfinite(d) & (w + hw < 5.2)
n = k.sum()
print(n, "NRS2 bins", (w - hw)[k][:2], (w + hw)[k][:2])
new = dict(o)
m = len(o["wl"])
for q, v in (
    ("wl", w[k]),
    ("wl_lo", (w - hw)[k]),
    ("wl_hi", (w + hw)[k]),
    ("depth", d[k]),
    ("sigma", s[k]),
    ("group", np.array(["NRS2"] * n)),
    ("synthetic", np.zeros(n, o["synthetic"].dtype) if o["synthetic"].shape else None),
):
    if q in o and o[q].ndim:
        new[q] = np.concatenate([o[q].astype(str) if q == "group" else o[q], v])
C = np.eye(m + n)
C[:m, :m] = o["correlation"]
new["correlation"] = C
np.savez(B + "observations.npz", **new)
