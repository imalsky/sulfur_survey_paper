"""Recover orbit and white-light quadratic LD from an Eureka! Table_Save_white (batman_tr column, noiseless)."""
import sys, batman, numpy as np
from scipy.optimize import least_squares
f, per, a0, i0, t00 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
rows = [l.split() for l in open(f) if l.strip() and not l.startswith(("#", "time"))]
d = np.array([[float(x) if x != "\"\"" else np.nan for x in r] for r in rows])
d = d[np.isfinite(d[:, 5]) & np.isfinite(d[:, 0])]
t, m = d[:, 0], d[:, 5]
q = batman.TransitParams(); q.per, q.ecc, q.w, q.limb_dark, q.u, q.rp, q.a, q.inc, q.t0 = per, 0, 90, "quadratic", [0.1, 0.2], 0.1, a0, i0, t00
bm = batman.TransitModel(q, t)
def r(p):
    q.rp, q.u, q.a, q.inc, q.t0 = p[0], [p[1], p[2]], p[3], p[4], p[5]
    return bm.light_curve(q) - m
best = None
for a in (a0 * 0.97, a0, a0 * 1.03):
    s = least_squares(r, [np.sqrt(1 - m.min()), 0.1, 0.2, a, i0, t00], x_scale=[1e-3, 1e-2, 1e-2, 1e-2, 1e-2, 1e-5], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    if best is None or s.cost < best.cost: best = s
print(f.rsplit("/", 1)[1], "rp u1 u2 a inc t0 =", repr(best.x.tolist()), "resid", np.abs(best.fun).max())
