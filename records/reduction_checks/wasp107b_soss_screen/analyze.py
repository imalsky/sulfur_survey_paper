"""Read-only look at the WASP-107b SOSS white-light residual step (scratch)."""

import glob
import sys

import numpy as np
from astropy.table import Table

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/c02a19f/code/reduction_pipeline")
from white_fit import step_sigma, SCREEN_WINDOW  # noqa: E402

TOP = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_SOSS"
OFF = 60106.0
P = 5.7214875


def table(det):
    f = glob.glob(f"{TOP}/{det}/Stage5_white/S5_*/ap0_bg0/S5_*_Table_Save_white.txt")[0]
    return Table.read(f, format="ascii.ecsv")


def contacts(t0, a, inc, rp):
    b = a * np.cos(np.radians(inc))
    out = []
    for k in (1 + rp, 1 - rp):
        out.append(P / np.pi * np.arcsin(np.sqrt(k**2 - b**2) / (a * np.sin(np.radians(inc)))))
    t14, t23 = out
    return t0 - t14 / 2, t0 - t23 / 2, t0 + t23 / 2, t0 + t14 / 2


fits = {"order1": (1.0058706, 89.5889, 18.00586, 0.1437796), "order2": (1.0058338, 89.5894, 17.99753, 0.1439448)}
res = {}
for det in ("order1", "order2"):
    t = table(det)
    print(det, "columns", t.colnames)
    time = np.asarray(t["time"], float)
    r = np.ma.filled(np.ma.asarray(t["lcdata"] - t["model"], dtype=float), np.nan)
    kept = np.flatnonzero(np.isfinite(r))
    s = step_sigma(r[kept])
    order = np.argsort(np.nan_to_num(s, nan=-1))[::-1]
    print(
        f"{det}: n={r.size} masked={r.size - kept.size} cadence={np.median(np.diff(time)) * 86400:.2f} s "
        f"rms={np.nanstd(r) * 1e6:.0f} ppm pt2pt={1.4826 * np.median(np.abs(np.diff(r[kept]))) / np.sqrt(2) * 1e6:.0f} ppm"
    )
    c = contacts(*fits[det])
    print("  contacts T1..T4 BMJD-60106:", " ".join(f"{x:.5f}" for x in c))
    # local maxima of the statistic, separated by a window
    shown = []
    for i in order:
        if len(shown) == 6:
            break
        if all(abs(i - j) > SCREEN_WINDOW for j in shown):
            shown.append(i)
            print(
                f"  peak sigma {s[i]:.2f} at kept index {kept[i]} t={time[kept[i]]:.5f} "
                f"({(time[kept[i]] - fits[det][0]) * 24:+.3f} h from fitted mid-transit)"
            )
    res[det] = (time, r, s, kept)

# order 2 statistic at the order-1 peak time
t1, r1, s1, k1 = res["order1"]
t2, r2, s2, k2 = res["order2"]
i1 = int(np.nanargmax(s1))
j = int(np.argmin(np.abs(t2[k2] - t1[k1[i1]])))
print(
    f"order2 statistic at the order-1 peak time: {s2[j]:.2f}; max within +-15 integrations "
    f"{np.nanmax(s2[max(j - 15, 0) : j + 16]):.2f}"
)
print(
    f"order-1 vs order-2 residual correlation (all, kept both): "
    f"{np.corrcoef(r1[np.isfinite(r1) & np.isfinite(r2)], r2[np.isfinite(r1) & np.isfinite(r2)])[0, 1]:.3f}"
)

# 15-integration block means of residuals (ppm), both orders
w = SCREEN_WINDOW
print("\nblock start t-60106 | order1 mean ppm | order2 mean ppm | phase")
c = contacts(*fits["order1"])
for k in range(0, t1.size - w + 1, w):
    sl = slice(k, k + w)
    tm = np.mean(t1[sl])
    ph = "out" if tm < c[0] or tm > c[3] else ("ingress" if tm < c[1] else ("egress" if tm > c[2] else "full"))
    print(f"{t1[k]:.5f} ({k:3d}) | {np.nanmean(r1[sl]) * 1e6:7.0f} | {np.nanmean(r2[sl]) * 1e6:7.0f} | {ph}")
np.savez(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step/resid.npz",
    t1=t1,
    r1=r1,
    t2=t2,
    r2=r2,
    s1=s1,
    s2=s2,
)
