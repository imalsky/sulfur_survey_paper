"""End-to-end check (NAS job 140339): where the certificate mismatches sit, and how far the spectra move."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
sys.path.insert(0, "/home/imalsky/.claude/skills/scientific-plotting")
import numpy as np
from sciplot import CYC, INK, MS, RED, legend, panels, pastel

HERE = Path(__file__).resolve().parent
REJECT = -1e29

p = np.load(HERE / "nas" / "e2e_production.npz")
sides = {b: np.load(HERE / "nas" / f"e2e_{b}.npz") for b in ("shuffled", "fast")}
ok_p = p["certified"] & (p["logL"] > REJECT)
best = p["logL"][ok_p].max()
for q in sides.values():
    assert np.array_equal(p["rows"], q["rows"])
    best = max(best, q["logL"][q["certified"] & (q["logL"] > REJECT)].max())

fig, (ax1, ax2) = panels(1, 2)

# left: accepted steps against distance from the best fit, production rung
below = best - p["logL"]
both_all = ok_p.copy()
for q in sides.values():
    both_all &= q["certified"] & (q["logL"] > REJECT)
m = both_all & (below > 1.0)
ax1.plot(below[m], p["acc"][m], "o", ms=MS * 0.6, color=pastel(INK, 0.35), lw=0, label="certified on all three")
for (b, q), c, mk in zip(sides.items(), (RED, CYC[0]), ("s", "^")):
    ok_q = q["certified"] & (q["logL"] > REJECT)
    flip = np.flatnonzero(ok_p != ok_q)
    L = np.where(ok_p, p["logL"], q["logL"])[flip]
    acc = np.where(ok_p, p["acc"], q["acc"])[flip]
    ax1.plot(
        best - L,
        acc,
        mk,
        ms=MS * 1.6,
        color=c,
        mfc="none",
        mew=1.2,
        lw=0,
        clip_on=False,
        label=f"certified on one side only, vs {b}",
    )
ax1.set_xscale("log")
ax1.set_xlabel("log-likelihood below the best draw (nats)")
ax1.set_ylabel("accepted steps on the certifying side")
x = below[m]
ax1.set_xlim(x.min(), x.max())
ax1.set_ylim(0, 5001)
ax1.legend(loc="lower left")

# right: worst spectral-bin shift per draw certified on both sides
for (b, q), c, mk in zip(sides.items(), (RED, CYC[0]), ("s", "^")):
    ok_q = q["certified"] & (q["logL"] > REJECT)
    both = ok_p & ok_q & (below > 1.0)
    shift = np.max(np.abs(p["mu"][both] - q["mu"][both]) / p["sigma"][None, :], axis=1)
    ax2.plot(below[both], shift, mk, ms=MS * 0.8, color=c, lw=0, alpha=0.7, label=f"production vs {b}")
ax2.set_xscale("log")
ax2.set_xlabel("log-likelihood below the best draw (nats)")
ax2.set_ylabel(r"worst bin shift ($\sigma$)")
ax2.set_xlim(x.min(), x.max())
ax2.set_ylim(0, None)
legend(ax2)

fig.savefig(HERE / "e2e_140339.png", dpi=300)
print("best logL", best, "draws within 50 nats", int(np.sum(both_all & (below <= 50))))
