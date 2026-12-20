"""One table over the saved refits: each toggle's change from the least-squares baseline (d_toggle - d_lsq) added to
the production emcee depths, with the production errors held, so every row is on the pass bar's own footing. Also
the step at 3.05 um (ours - Zhang is two flat levels there, s11_step.log) for each row."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, bar, fixed_slope  # noqa: E402

b = pd.read_csv(f"{LOGS}/s1_baseline.csv")
w, dl, de, ee = b.wave.to_numpy(), b.d_lsq.to_numpy(), b.d_emcee.to_numpy(), b.e_emcee.to_numpy()
dp, ep = b.d_pub.to_numpy(), b.e_pub.to_numpy()
sig = np.hypot(ee, ep)
LD = [
    "stagger u1 fixed, u2 free (theirs)",
    "stagger both fixed",
    "stagger mu_min 0, u1 fixed, u2 free",
    "MPS u1 fixed, u2 free",
    "MPS both free",
]
tables = [
    ("s2_ld.csv", {f"d{i}": n for i, n in enumerate(LD)}),
    ("s3_sys.csv", None),
    ("s10_pairs.csv", None),
    ("s6_x_wave_all.csv", None),
]
brk = w >= 3.05


def step(d):
    """Weighted step (above minus below 3.05 um) of ours - Zhang after nothing else."""
    y = d - dp
    wt = 1 / sig**2
    return np.sum(wt[brk] * y[brk]) / np.sum(wt[brk]) - np.sum(wt[~brk] * y[~brk]) / np.sum(wt[~brk])


print(f"{'case':52s} {'dslope':>7s} {'slope':>7s} {'err':>5s} {'n':>5s} {'median':>6s} {'m-line':>6s} {'step':>6s}")
rows = [("production (emcee)", de)]
rows.append(("least-squares baseline (unanchored)", dl))
for f, names in tables:
    t = pd.read_csv(f"{LOGS}/{f}")
    for c in t.columns:
        if c == "wave" or (names is not None and c not in names):
            continue
        rows.append(((names or {}).get(c, c), de + t[c].to_numpy() - dl))
out = []
for name, d in rows:
    s = bar(w, d, ee, dp, ep)
    ds = fixed_slope(w, d - de, sig)
    print(
        f"{name[:52]:52s} {ds:+7.1f} {s['slope']:+7.1f} {s['slope_err_scaled']:5.1f} {s['n_sigma']:5.2f} "
        f"{s['med_abs']:6.3f} {s['med_abs_after_line']:6.3f} {step(d):+6.1f}"
    )
    out.append(
        {
            "case": name,
            "dslope": ds,
            "slope": s["slope"],
            "slope_err_scaled": s["slope_err_scaled"],
            "n_sigma": s["n_sigma"],
            "median": s["med_abs"],
            "median_after_line": s["med_abs_after_line"],
            "step_3p05": step(d),
        }
    )
pd.DataFrame(out).to_csv(f"{LOGS}/summary.csv", index=False)
