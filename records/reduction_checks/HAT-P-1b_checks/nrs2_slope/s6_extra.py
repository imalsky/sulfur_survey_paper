"""Step 6: sampled arms on common weights, start trims, and a step-versus-slope test of the differences.

usage: s6_extra.py   (writes logs/s6_extra.log)
"""

import sys

import numpy as np
import pandas as pd

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

log = open(fl.HERE / "logs" / "s6_extra.log", "w")


def say(*a):
    print(*a)
    print(*a, file=log)


prod = fl.production()
w = prod.wave.to_numpy()
_, dE, eE = fl.reference("NRS2", "EurTD")
_, dF, eF = fl.reference("NRS2", "FireTD")
_, dT, eT = fl.reference("NRS2", "TswTD")

# 1. sampled arms with the production errors held
for arm in ("fixed_mps2", "u01", "n005", "n010", "n020"):
    df = pd.read_csv(fl.HERE / "logs" / f"sampled_{arm}.csv")
    s = fl.bar_slope(w, df.d50.to_numpy(), prod.e.to_numpy(), dE, eE)
    say(
        f"sampled {arm:10s} production errors held: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} "
        f"({s['n_sigma']:.2f})"
    )

# 2. start trims (no trim is stated for the Eureka! reduction)
lc = fl.load()
t = lc["t"]
for trim_s in (0, 1800, 3600):
    keep = (t - t[0]) * 86400 >= trim_s
    d = [fl.Fitter(lc, ch, lc["ld_quad"][ch], clip=keep).fit()["rp"] ** 2 * 1e6 for ch in range(len(prod))]
    s = fl.bar_slope(w, np.array(d), prod.e.to_numpy(), dE, eE)
    say(
        f"start trim {trim_s} s ({int(np.sum(np.logical_not(keep)))} integrations): slope {s['slope']:+.1f} +- "
        f"{s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})"
    )


# 3. step versus slope: weighted fits of offset + slope, and offset + step at each bin boundary
def step_test(label, a, ea, b, eb):
    sig = np.hypot(ea, eb)
    y = a - b
    wt = 1 / sig**2
    x = w - w.mean()
    A = np.column_stack([np.ones_like(x), x])
    c = np.linalg.lstsq(A * np.sqrt(wt)[:, None], y * np.sqrt(wt), rcond=None)[0]
    chi_line = np.sum(wt * (y - A @ c) ** 2)
    best = None
    for k in range(3, len(w) - 3):
        B = np.column_stack([np.ones_like(x), (np.arange(len(w)) >= k).astype(float)])
        cb = np.linalg.lstsq(B * np.sqrt(wt)[:, None], y * np.sqrt(wt), rcond=None)[0]
        chi = np.sum(wt * (y - B @ cb) ** 2)
        if best is None or chi < best[0]:
            best = (chi, k, cb[1])
    chi0 = np.sum(wt * (y - np.sum(wt * y) / np.sum(wt)) ** 2)
    say(
        f"{label}: chi2 constant {chi0:.2f}, line {chi_line:.2f}, best step {best[0]:.2f} at "
        f"{0.5 * (w[best[1] - 1] + w[best[1]]):.3f} um (step {best[2]:+.1f} ppm)"
    )


step_test("ours minus Eureka!", prod.d.to_numpy(), prod.e.to_numpy(), dE, eE)
step_test("ours minus FIREFLy", prod.d.to_numpy(), prod.e.to_numpy(), dF, eF)
step_test("ours minus Tswift", prod.d.to_numpy(), prod.e.to_numpy(), dT, eT)
step_test("Tswift minus Eureka!", dT, eT, dE, eE)
step_test("FIREFLy minus Eureka!", dF, eF, dE, eE)
rows = []
for line in open(fl.HERE / "aj_unpacked" / "dbf2.txt"):
    p = line.split()
    if len(p) == 9 and p[0][0].isdigit() and "." in p[0]:
        rows.append([float(x) for x in p])
a = np.array(rows)
wide = a[np.abs(a[:, 1] - 0.015) < 1e-6, 0]
say(f"channels with half-width 0.015 um: {wide.tolist()}")
log.close()
