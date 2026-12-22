"""Full nonlinear refit of an injected transit (noise-free part and one shifted-noise draw) against the linear estimate."""
import numpy as np
from core import Fit, delta_u, grids, load, slope_row

for key in (("WASP-80b_F322W2", "nrcalong"), ("WASP-107b_SOSS", "order1")):
    v = load(key)
    f = Fit(v)
    dU = delta_u(grids()[key], "stagger")
    L = slope_row(v.w, f.err)
    lin, ex = [], []
    r = np.roll(f.filled(np.random.default_rng(1)), 200, axis=1)
    for i in range(len(v.w)):
        y = (1 - v.shape(f.t, np.sqrt(f.dep[i] * 1e-6), v.ld[i] + dU[i])) * (1 + 1e-3 * (f.t - f.t.mean())) + r[i]
        ex.append(v.fit1(f.t, y, v.ld[i], False)["dep"] - f.dep[i])
        sig = v.shape(f.t, np.sqrt(f.dep[i] * 1e-6), v.ld[i]) - v.shape(f.t, np.sqrt(f.dep[i] * 1e-6), v.ld[i] + dU[i])
        lin.append(f.pd[i] @ (sig + r[i]))
    print(key, f"slope bias exact {L @ np.array(ex):+.1f} linear {L @ np.array(lin):+.1f}; bins rms difference {np.std(np.array(ex) - lin):.1f} ppm")
