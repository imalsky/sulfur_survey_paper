"""Which limb darkening our F322W2 light curves prefer, and the shape of their poly-shifted q1 against our MPS-ATLAS.

Chi-square comparisons at the same clip, orbit and parameter count; free-q1 trends against each table (weighted by
the LSQ q1 errors). Writes logs/ld_shape.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib322 as F  # noqa: E402

LOG = Path(__file__).resolve().parent / "logs"
lc = F.load()
w = 0.5 * (lc["wave_low"] + lc["wave_hi"])
x = w - w.mean()
q_th, _ = F.their_ld()
q_ou = F.u_to_q(lc["ld_quad"])


def case(n):
    return pd.read_csv(LOG / f"case_{n}.csv")


print("Their q1, q2 against our MPS-ATLAS set 1 (Kipping):")
for name, d in (("q1 theirs - ours", q_th[:, 0] - q_ou[:, 0]), ("q2 theirs - ours", q_th[:, 1] - q_ou[:, 1])):
    c1 = np.polyfit(x, d, 1)
    c3 = np.polyfit(x, d, 3)
    print(f"  {name}: mean {d.mean():+.4f}, ends {d[0]:+.4f} / {d[-1]:+.4f}; line slope {c1[0]:+.4f} per um; "
          f"rms about a cubic {np.std(d - np.polyval(c3, x)):.5f}")
r = (q_th[:, 0] - q_ou[:, 0]) / q_ou[:, 0]
print("  relative q1 shift: mean %.3f, first %.3f, last %.3f" % (r.mean(), r[0], r[-1]))
u_th = F.q_to_u(q_th)
print("  u1 theirs %.3f..%.3f ours %.3f..%.3f; u2 theirs %.3f..%.3f ours %.3f..%.3f" % (
    u_th[0, 0], u_th[-1, 0], lc["ld_quad"][0, 0], lc["ld_quad"][-1, 0], u_th[0, 1], u_th[-1, 1],
    lc["ld_quad"][0, 1], lc["ld_quad"][-1, 1]))

print("\nChi-square, their LD minus ours, same clip / orbit / parameters (summed over 100 channels; channels "
      "preferring theirs):")
for mine, theirs, label in (("base", "ld_theirs", "our orbit, our trim"),
                            ("orbit_epf", "ld_theirs_orbit_epf", "their epf orbit, our trim"),
                            ("orbit_table1", "ld_theirs_orbit_table1", "their Table 1 orbit, our trim"),
                            ("all_theirs_but_ld", "all_theirs", "their whole recipe")):
    a, b = case(mine), case(theirs)
    assert np.all(a.n == b.n) and np.all(a.k == b.k)
    d = b.chi2 - a.chi2
    print(f"  {label:32s}: dchi2 {d.sum():+8.1f}; {np.sum(d < 0):3d} of 100 prefer theirs; median per channel "
          f"{np.median(d):+.1f}")
for fixed, free, label in (("base", "q1_free_our_q2", "q1 free, our orbit"), ("base", "ld_free", "q1,q2 free, our orbit"),
                           ("orbit_epf", "q1_free_orbit_epf", "q1 free, epf orbit"),
                           ("all_theirs_but_ld", "all_theirs_q1_free_our_q2", "q1 free, their recipe")):
    a, b = case(fixed), case(free)
    d = b.chi2 - a.chi2
    kk = int((b.k - a.k).iloc[0])
    print(f"  {label:32s}: freeing lowers chi2 by {-d.sum():.1f} for {kk * 100} parameters "
          f"(BIC change {d.sum() + kk * 100 * np.log(a.n.median()):+.0f})")

print("\nFree q1 (our q2) against each table: weighted mean and line slope per um")
rows = {}
for free in ("q1_free_our_q2", "q1_free_orbit_epf", "all_theirs_q1_free_our_q2"):
    c = case(free)
    rows[free] = c.q1.to_numpy()
    for name, ref in (("our MPS q1", q_ou[:, 0]), ("their shifted q1", q_th[:, 0])):
        d = c.q1.to_numpy() - ref
        wt = 1 / c.q1_err.to_numpy() ** 2
        coef, cov = np.polyfit(x, d, 1, w=np.sqrt(wt), cov="unscaled")
        chi = np.sum(wt * (d - np.polyval(coef, x)) ** 2) / (len(x) - 2)
        print(f"  {free:28s} - {name:17s}: mean {np.average(d, weights=wt):+.4f}, slope {coef[0]:+.4f} +- "
              f"{np.sqrt(cov[0, 0] * max(chi, 1)):.4f} per um (chi2/dof about line {chi:.2f})")
pd.DataFrame({"wave": w, "q1_ours": q_ou[:, 0], "q2_ours": q_ou[:, 1], "q1_theirs": q_th[:, 0],
              "q2_theirs": q_th[:, 1], **{f"q1_{k}": v for k, v in rows.items()}}).to_csv(LOG / "ld_shape.csv",
                                                                                         index=False)
