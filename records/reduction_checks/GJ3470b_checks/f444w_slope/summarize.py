"""F444W (copy of the F322W2 trace's summarize.py). Bar statistics of each logs/case_<name>.csv, with our production emcee errors held (as the WASP-80b and HD 189733b
traces did); delta: the fixed-weight slope of (case - base). Also each case with its own LSQ errors.

usage: summarize.py [CASE ...]   (default: every case file present)
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
prod = F.production()
_, d_pub, e_pub = F.reference()
wave = prod.wave.to_numpy()
e_prod = prod.e.to_numpy()
sig = np.hypot(e_prod, e_pub)
base = pd.read_csv(OUT / "case_base.csv")
d0 = base.d.to_numpy()
print(
    f"base against production: depth rms {np.sqrt(np.mean((d0 - prod.d) ** 2)):.2f} ppm, mean "
    f"{np.mean(d0 - prod.d):+.2f}, largest {np.max(np.abs(d0 - prod.d)):.2f}; LSQ error / emcee error median "
    f"{np.median(base.e / e_prod):.3f}"
)
s = F.bar_slope(wave, prod.d.to_numpy(), e_prod, d_pub, e_pub)
print(
    f"production: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} = {s['n_sigma']:.2f}, median |r| "
    f"{s['med_abs']:.3f}\n"
)
names = sys.argv[1:] or sorted(p.stem[5:] for p in OUT.glob("case_*.csv"))
print(
    f"{'case':26s} {'slope':>7s} {'+-':>5s} {'n_err':>6s} {'delta':>7s} {'off':>6s} {'med|r|':>6s} {'fr>2':>5s} "
    f"| own errors: {'slope':>7s} {'n_err':>5s} {'med|r|':>6s} {'ratio':>5s} | dmean"
)
rows = []
for n in names:
    c = pd.read_csv(OUT / f"case_{n}.csv")
    d = c.d.to_numpy()
    a = F.bar_slope(wave, d, e_prod, d_pub, e_pub)
    b = F.bar_slope(wave, d, c.e.to_numpy(), d_pub, e_pub)
    delta = F.fixed_slope(wave, d - d0, sig)
    ratio = np.median(c.e / e_pub)
    print(
        f"{n:26s} {a['slope']:+7.1f} {a['slope_err_scaled']:5.1f} {a['n_sigma']:6.2f} {delta:+7.1f} "
        f"{a['offset']:+6.0f} {a['med_abs']:6.3f} {a['frac2']:5.2f} | {b['slope']:+7.1f} {b['n_sigma']:5.2f} "
        f"{b['med_abs']:6.3f} {ratio:5.2f} | {np.mean(d - d0):+6.1f}"
    )
    rows.append(
        {
            "case": n,
            "slope": a["slope"],
            "slope_err_scaled": a["slope_err_scaled"],
            "n_sigma": a["n_sigma"],
            "delta": delta,
            "offset": a["offset"],
            "med_abs": a["med_abs"],
            "frac2": a["frac2"],
            "own_slope": b["slope"],
            "own_n_sigma": b["n_sigma"],
            "own_med_abs": b["med_abs"],
            "own_err_ratio": ratio,
            "mean_depth_change": np.mean(d - d0),
        }
    )
pd.DataFrame(rows).to_csv(OUT / "summary.csv", index=False)
