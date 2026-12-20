"""Step 0: the production slope, the slope against the paper's other two reductions, and the least-squares base refit.

usage: s0_base.py   (writes logs/s0_base.log, logs/case_base.csv)
"""

import sys

import numpy as np
import pandas as pd

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

out = open(fl.HERE / "logs" / "s0_base.log", "w")


def say(*a):
    print(*a)
    print(*a, file=out)


prod = fl.production()
w, dE, eE = fl.reference("NRS2", "EurTD")
assert np.allclose(w, prod.wave, atol=1e-4), "bins differ"
s = fl.bar_slope(prod.wave.to_numpy(), prod.d.to_numpy(), prod.e.to_numpy(), dE, eE)
say(
    f"production vs Eureka! (pass-bar file): slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} "
    f"({s['n_sigma']:.2f}), offset {s['offset']:+.1f}, med {s['med_abs']:.3f}, ratio {s['ratio']:.3f}"
)
for col in ("EurTD_raw", "FireTD", "TswTD"):
    w2, d2, e2 = fl.reference("NRS2", col)
    assert np.allclose(w2, prod.wave, atol=1e-3)
    s = fl.bar_slope(prod.wave.to_numpy(), prod.d.to_numpy(), prod.e.to_numpy(), d2, e2)
    say(
        f"production vs {col}: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), "
        f"offset {s['offset']:+.1f}, med {s['med_abs']:.3f}, ratio {s['ratio']:.3f}, frac2 {s['frac2']:.3f}"
    )
# The published reductions against each other (Eureka! as the reference)
for col in ("FireTD", "TswTD"):
    w2, d2, e2 = fl.reference("NRS2", col)
    s = fl.bar_slope(prod.wave.to_numpy(), d2, e2, dE, eE)
    say(
        f"{col} minus Eureka!: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), "
        f"offset {s['offset']:+.1f}"
    )
w2, dF, eF = fl.reference("NRS2", "FireTD")
w2, dT, eT = fl.reference("NRS2", "TswTD")
s = fl.bar_slope(prod.wave.to_numpy(), dT, eT, dF, eF)
say(f"Tswift minus FIREFLy: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")
# NRS1 too, for the same reference columns
p1 = fl.production("nrs1")
for col in ("EurTD", "FireTD", "TswTD"):
    w1, d1, e1 = fl.reference("NRS1", col)
    s = fl.bar_slope(p1.wave.to_numpy(), p1.d.to_numpy(), p1.e.to_numpy(), d1, e1)
    say(f"NRS1 production vs {col}: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")

# Least-squares base refit: our orbit, our Stage 4 coefficients, c0 + c1, no clip
lc = fl.load()
rows = []
for ch in range(len(prod)):
    v = fl.Fitter(lc, ch, lc["ld_quad"][ch]).fit()
    rows.append(
        {"ch": ch, "wave": prod.wave[ch], "rp": v["rp"], "d": v["rp"] ** 2 * 1e6, "chi2": v["chi2"], "n": v["n"]}
    )
base = pd.DataFrame(rows)
base.to_csv(fl.HERE / "logs" / "case_base.csv", index=False)
dd = base.d - prod.d
say(
    f"base lsq minus production emcee: mean {dd.mean():+.2f} ppm, rms {np.sqrt(np.mean(dd**2)):.2f}, "
    f"max {np.abs(dd).max():.2f}, max/err {np.max(np.abs(dd) / prod.e):.3f}"
)
s = fl.bar_slope(prod.wave.to_numpy(), base.d.to_numpy(), prod.e.to_numpy(), dE, eE)
say(
    f"base lsq (production errors held) vs Eureka!: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} "
    f"({s['n_sigma']:.2f})"
)
say(
    "Stage 4 LD (MPS-ATLAS set 1 interpolated), u1 u2 first/mid/last:",
    np.round(lc["ld_quad"][[0, 32, 64]], 4).tolist(),
    " white:",
    np.round(lc["ld_quad_white"][0], 4).tolist(),
)
out.close()
