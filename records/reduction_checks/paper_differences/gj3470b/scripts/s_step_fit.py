"""Remainder (our arms with their LD minus Table 3) fitted with a step fixed at the amplifier 1/2 boundary
(2.893 um; no scan) and with line+step; the same fit to the paired PU-ctrl change. Bar weights (production and Table 3
errors in quadrature), errors scaled by chi2/dof."""
import sys
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F
I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
_, dp, ep = F.reference()
e = F.production()["e"].to_numpy()
sig = np.hypot(e, ep)
wm = np.loadtxt(f"{F.TOP}/nrcalong/bins_pub.txt").mean(1)
x = wm - wm.mean()
H = (wm > 2.893).astype(float)
def fit(y, cols, names):
    A = np.column_stack(cols) / sig[:, None]
    co, *_ = np.linalg.lstsq(A, y / sig, rcond=None)
    r = y / sig - A @ co
    chi = np.sum(r**2) / (len(y) - len(co))
    cov = np.linalg.inv(A.T @ A) * max(chi, 1e-9)
    return ", ".join(f"{n} {c:+.1f} +- {np.sqrt(cov[i, i]):.1f}" for i, (n, c) in enumerate(zip(names, co))) + f"; chi2 {np.sum(r**2):.1f}"
D = np.load(f"{I}/logs/fit3_c1535_depths.npy", allow_pickle=True).item()
Db = np.load(f"{I}/logs/fit3_c1535_b_depths.npy", allow_pickle=True).item()
one = np.ones(100)
for tag, d in (("ctrl_opt whole", D["ctrl_opt|whole|theirLD"][0]), ("production refit (their LD, record)", None), ("E5_opt", D["E5_opt|whole|theirLD"][0])):
    if d is None:
        continue
    y = d - dp
    print(f"{tag:12s} minus Table 3: step-only [{fit(y, [one, H], ['off', 'step'])}] | line [{fit(y, [one, x], ['off', 'slope'])}] | line+step [{fit(y, [one, x, H], ['off', 'slope', 'step'])}]")
for src, a in (("b", "PU0_opt|frac"), ("b", "PU0_hw5_opt|frac"), ("b", "PS_norow_opt|frac"), ("b", "PUb_opt|frac"), ("b", "Arow_nf_opt|whole"), ("a", "PG0_opt|frac"), ("a", "PGb_opt|frac"), ("a", "PGb_hw5_opt|frac"), ("a", "E5_opt|whole")):
    DD = Db if src == "b" else D
    y = DD[a + "|theirLD"][0] - DD["ctrl_opt|" + a.split("|")[1] + "|theirLD"][0]
    print(f"{a:18s} minus ctrl: step-only [{fit(y, [one, H], ['off', 'step'])}] | line+step [{fit(y, [one, x, H], ['off', 'slope', 'step'])}]")
