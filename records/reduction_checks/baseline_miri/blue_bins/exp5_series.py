"""Do the decorrelation series carry a transit-shaped part? Fit series = poly + ramp + A * (transit shape) to
(a) our Stage 4 centroid_y and centroid_sy and (b) the two reconstructions of the record's series (rp free and
rp fixed at the published depth); and correlate their high-passed parts.
"""

import numpy as np
from scipy.ndimage import median_filter
import lcfit as L

tr, dr, er, kr, mod = L.record(nchan=1)
t, d, e, k, ld_o, ex = L.ours()
idx = np.abs(tr[:, None] - t[None, :]).argmin(axis=1)
REC_ORB = dict(t0=59791.1120684 + 49 * 4.0552842, a=11.39, inc=87.7369)
F = L.Fitter(tr, orb=REC_ORB, per=4.0552842)
shape = 1 - F.transit(0.145, [0.07, 0.07])
shape /= shape.max()  # 1 at mid-transit
intr = shape > 0
print("in-transit points", intr.sum(), "of", tr.size, "; first in-transit index", np.argmax(intr))
dt = tr - tr.mean()
ramp = np.exp(-30 * (tr - tr[0]))
X = np.column_stack([np.ones_like(tr), dt, dt**2, ramp, shape])


def amp(s):
    """Fit a polynomial, ramp and transit shape to series s; return amplitude, its error and std."""
    g = np.isfinite(s)
    c, *_ = np.linalg.lstsq(X[g], s[g], rcond=None)
    r = s[g] - X[g] @ c
    cov = np.linalg.inv(X[g].T @ X[g]) * np.var(r)
    return c[-1], np.sqrt(cov[-1, -1]), np.std(s[g])


free = np.load("recovered_regs.npy")
fix = np.load("recovered_regs_fixpub.npy")
series = {
    "our centroid_y": ex["centroid_y"][idx],
    "our centroid_sy": ex["centroid_sy"][idx],
    "rec series 1 (rp free)": free[0],
    "rec series 2 (rp free)": free[1],
    "rec series 1 (rp=pub)": fix[0],
    "rec series 2 (rp=pub)": fix[1],
}
for n, s in series.items():
    a, ea, sd = amp(s)
    print(
        f"{n:26s} transit-shaped amplitude {a:+.3e} +- {ea:.1e} ({a / ea:+.1f} sigma), "
        f"series std {sd:.2e}, amp/std {a / sd:+.2f}"
    )
hp = {n: s - median_filter(s, 31) for n, s in series.items()}
names = list(hp)
print("correlation of high-passed parts:")
for i in range(len(names)):
    print(
        f"{names[i]:26s}",
        " ".join(f"{np.corrcoef(hp[names[i]][5:-5], hp[names[j]][5:-5])[0, 1]:+.2f}" for j in range(len(names))),
    )
