"""From the posteriors alone: what sampling the mass does, and how much weight sits at extreme sulfur.

    python mass_corner.py NAME [NAME ...]

Mass: correlation of each parameter with lnM, and the shift and width change when lnM is cut to a normal of a tenth of
its prior width about zero (a fixed mass). Sulfur: S/H in solar units is exp(lnZ + s_o) relative to the case's own
baseline; the baseline's O/H and S/O are read from the run's vulcan3 config through lnZ = 0, s_o = 0.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz"}
wq = lambda x, w, q: np.interp(q, np.cumsum(w[np.argsort(x)]) / w.sum(), np.sort(x))  # noqa: E731
for name in sys.argv[1:]:
    p = np.load(HERE / "runs" / name / "nautilus_posterior.npz")
    n = [str(k) for k in p["param_names"]]
    w = np.exp(p["log_w"] - p["log_w"].max())
    w /= w.sum()
    col = lambda k: p["theta"][:, n.index(k)]  # noqa: E731, B023
    cfg = json.loads((HERE / "runs" / name / "config.nas.json").read_text())
    print(f"\n{name}  n_eff {1 / (w**2).sum():.0f}")
    if "lnM" in n:
        m, s = col("lnM"), cfg["prior_lnM_sigma"]
        m0 = w @ m
        sd = np.sqrt(w @ (m - m0) ** 2)
        print(f"  mass: prior sigma {s:.3f}, posterior {m0:+.3f} +- {sd:.3f}")
        v = w * np.exp(-0.5 * (m / (0.1 * s)) ** 2 + 0.5 * (m / s) ** 2)
        v /= v.sum()
        for lab, k in PAR.items():
            x = col(k)
            a, b = w @ x, v @ x
            sx = np.sqrt(w @ (x - a) ** 2)
            print(f"    {lab:4s} corr with lnM {w @ ((x - a) * (m - m0)) / sx / sd:+.2f}; fixed mass: shift {(b - a) / sx:+.2f} sigma, "
                  f"width x{np.sqrt(v @ (x - b) ** 2) / sx:.2f}  (n_eff {1 / (v**2).sum():.0f})")
    z, so = col("lnZ"), col("s_o")
    sh = (z + so) / np.log(10)
    print("  log10 S/H against the baseline: 2.5/16/50/84/97.5 %", wq(sh, w, [0.025, 0.16, 0.5, 0.84, 0.975]).round(2), "max", sh.max().round(2),
          f"; prior top {(cfg['prior_lnZ'][1] + cfg['prior_s_o'][1]) / np.log(10):.2f}")
    for lab, k in PAR.items():
        lo, hi = cfg[f"prior_{k}"]
        x = col(k)
        q = wq(x, w, [0.025, 0.16, 0.5, 0.84, 0.975])
        print(f"    {lab:4s} {q.round(2)} prior [{lo:.2f}, {hi:.2f}]; weight in the last 5 % of the prior: low {w[x < lo + 0.05 * (hi - lo)].sum():.3f} high {w[x > hi - 0.05 * (hi - lo)].sum():.3f}")
