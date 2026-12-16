"""Chi-square of the saved best-fit row (153028, cold) by group, with MIRI cut at 10 um and its offset refitted.

Usage (from the vulcan-retrieval root): python -I scratch/pre_final_review/miri_cut.py
The saved file holds mu with the per-group offsets already added (analysis/residuals.py); the offset is refitted here
on the bins kept, so only the model shape is used.
"""

import numpy as np
from scipy.stats import chi2 as chi2d

PPM = 1e-6
r = np.load("scratch/w39_run_check/work/r153028_resid0.npz", allow_pickle=True)
wl, dep, mu, sig, grp = r["wl"], r["dep"], r["mu"], r["sig"], r["grp"]


def fit(m, label, free_offset=True):
    """Print chi-square and outlier counts of the bins in mask m, optionally refitting the offset; return residuals."""
    w = 1 / sig[m] ** 2
    off = np.sum(w * (dep[m] - mu[m])) / np.sum(w) if free_offset else 0.0
    y = (dep[m] - mu[m] - off) / sig[m]
    c = np.sum(y**2)
    dof = m.sum() - (1 if free_offset else 0)
    print(
        f"{label:34s} n {m.sum():3d} offset change {off / PPM:+7.1f} ppm chi2 {c:6.1f} "
        f"p(n) {chi2d.sf(c, m.sum()):.4f} p(n-1) {chi2d.sf(c, dof):.4f} "
        f"|r|>2: {np.sum(np.abs(y) > 2)} |r|>3: {np.sum(np.abs(y) > 3)} median sigma {np.median(sig[m]) / PPM:.0f} ppm"
    )
    return y


for g in ("NIRISS", "NRS1", "NRS2", "MIRI"):
    fit(grp == g, g + " all bins", free_offset=(g != "NIRISS"))
mi = grp == "MIRI"
print(
    "MIRI bins: below 5.0 um",
    np.sum(mi & (wl < 5.0)),
    "| 5-10 um",
    np.sum(mi & (wl >= 5) & (wl <= 10)),
    "| above 10 um",
    np.sum(mi & (wl > 10)),
    "| range",
    wl[mi].min(),
    wl[mi].max(),
)
y = fit(mi & (wl >= 5.0) & (wl <= 10.0), "MIRI 5.0-10.0 um, offset refit")
m = mi & (wl >= 5.0) & (wl <= 10.0)
for a, b in ((5, 6.1), (6.1, 8), (8, 10)):
    s = (wl[m] >= a) & (wl[m] < b)
    print(f"   {a}-{b} um: n {s.sum()} chi2 {np.sum(y[s] ** 2):.1f} mean r {y[s].mean():+.2f}")
fit(mi & (wl > 10.0), "MIRI above 10 um, own offset")
ni = grp == "NIRISS"
y = fit(ni, "NIRISS", free_offset=False)
worst = np.argsort(-np.abs(y))[:5]
print(
    "NIRISS worst bins:",
    [(round(float(wl[ni][i]), 3), round(float(y[i]), 2)) for i in worst],
    "| chi2 without the 2 worst",
    np.sum(np.sort(y**2)[:-2]),
    "p",
    chi2d.sf(np.sum(np.sort(y**2)[:-2]), ni.sum() - 2),
)
# what a single error multiplier per group would be (sqrt(chi2/n)): the inflation the run does not fit
for g in ("NIRISS", "NRS1", "NRS2", "MIRI"):
    mm = grp == g
    yy = (dep[mm] - mu[mm]) / sig[mm]
    print(f"   {g}: sqrt(chi2/n) = {np.sqrt(np.sum(yy**2) / mm.sum()):.2f}")
# the builder's outlier rule on this data: bins more than 5 sigma from the median of the six neighbours
for g in ("NIRISS", "NRS1", "NRS2", "MIRI"):
    mm = np.where(grp == g)[0]
    o = mm[np.argsort(wl[mm])]
    drop = []
    for k, i in enumerate(o):
        nb = [o[j] for j in range(max(0, k - 3), min(len(o), k + 4)) if j != k]
        if abs(dep[i] - np.median(dep[nb])) > 5 * sig[i]:
            drop.append(round(float(wl[i]), 3))
    print(f"   builder outlier rule on {g}: would drop {len(drop)} bins {drop[:12]}")
