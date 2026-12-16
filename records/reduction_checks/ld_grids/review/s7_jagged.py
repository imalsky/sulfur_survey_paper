"""Which grid carries the bin-to-bin structure for WASP-80b F322W2 (2.45-2.9 um)? Coefficients and depth sensitivity."""

import numpy as np
import pandas as pd
import rv

st = rv.star("WASP-80 b")
fit = rv.Fit(st, rv.window_visits("WASP-80 b", 1185, 2))
c = pd.read_csv(rv.PAPER / "scratch/ld_grids/coeffs_WASP-80b.csv")
q = c[(c["mode"] == "F322W2") & (c["bin"] >= 0)]
u = {
    v: q[q.variant == v].sort_values("bin")[["u1", "u2"]].to_numpy()
    for v in ("stagger", "mps1", "mps1_tri", "mps2", "kurucz", "mps1_at_stagger_node")
}
lo = q[q.variant == "stagger"].sort_values("bin").lo_um.to_numpy()
hi = q[q.variant == "stagger"].sort_values("bin").hi_um.to_numpy()
# depth of each grid's coefficients relative to one smooth fixed reference (u = 0.10, 0.21):
# shows each grid's own bin-to-bin structure
ref = (0.10, 0.21)
d = {v: np.array([fit.bias(ref, tuple(x)) for x in a]) for v, a in u.items()}
print("bin lo-hi um | depth offset (ppm) each grid's coefficients produce relative to a fixed smooth profile")
print("             " + "  ".join(f"{v[:12]:>12s}" for v in d))
for k in range(len(lo)):
    print(f"{lo[k]:.3f}-{hi[k]:.3f}  " + "  ".join(f"{d[v][k]:+12.1f}" for v in d))
for v in d:
    y = d[v]
    x = 0.5 * (lo + hi)
    res = y - np.polyval(np.polyfit(x, y, 3), x)
    print(
        f"{v}: bin-to-bin rms {np.diff(y).std() / np.sqrt(2):.1f} ppm; "
        f"rms about a cubic {res.std():.1f}; max {np.abs(res).max():.1f}"
    )
# the same at single-row resolution for MPS1: is the structure in the model rows themselves?
wm, mus, im = rv.read_node("mps1", -0.15, 4100, 4.7)
k = (wm > 24500) & (wm < 29000)
keep = mus >= 0.1
print("\nMPS1 4100 K rows 2.45-2.90 um: wavelength (um), I(mu=0.3)/I(1), I(mu=0.1)/I(1)")
i3, i1 = np.argmin(abs(mus - 0.3)), np.argmin(abs(mus - 0.1))
print(np.column_stack([wm[k] / 1e4, im[k, i3] / im[k, 0], im[k, i1] / im[k, 0]]).round(4)[::2])
