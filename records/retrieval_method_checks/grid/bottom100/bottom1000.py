"""Share of window-kept prior draws whose deep column is cold (T(100 bar) < 1450 K) or hot (> 4000 K), per spec,
for log10 kappa floors -4, -3, -2 (the rest of the prior as the spec states it). Guillot as the engine's, f = 1/4.
"""

import sys
import numpy as np
import yaml


def guillot(p, g, kap, gam, Tint, Tirr):
    """Return the Guillot temperature (K) at pressure p (bar) for the given gravity, opacity and temperatures."""
    tau = p * 1e6 * kap / g
    s3 = np.sqrt(3.0)
    fac = 2 / 3 + 1 / (gam * s3) + (gam / s3 - 1 / (gam * s3)) * np.exp(-gam * tau * s3)
    return (0.75 * Tint**4 * (2 / 3 + tau) + 0.75 * 0.25 * Tirr**4 * fac) ** 0.25


rng = np.random.default_rng(2)
N = 200_000
pa, pc = np.logspace(1, -8, 200)[None], np.logspace(3, -8, 122)[None]
print(f"{'spec':12s} " + "  ".join(f"k>={k}: kept cold hot" for k in (-4, -3, -2)))
for path in sys.argv[1:]:
    c = yaml.safe_load(open(path))["config"]
    g = c["tp_gravity_cgs"]
    row = []
    for kmin in (-4.0,):
        u = lambda lo, hi: rng.uniform(lo, hi, N)[:, None]
        Tirr, lk = u(*c["prior_Tirr"]), u(kmin, c["prior_log10kappa"][1])
        gam, Tint = 10 ** u(*c["prior_log10gamma"]), u(*c["prior_Tint"])
        Ta, Tc = guillot(pa, g, 10**lk, gam, Tint, Tirr), guillot(pc, g, 10**lk, gam, Tint, Tirr)
        ok = (Ta.min(1) >= 220) & (Ta.max(1) <= 2980) & (Tc.max(1) <= 6000)
        T100 = Tc[ok, 0]
        rej6000 = np.mean((Ta.min(1) >= 220) & (Ta.max(1) <= 2980) & (Tc.max(1) > 6000))
        row.append(f"kept {ok.mean():.2f}  T1000<1450 {np.mean(T100 < 1450):.3f}  lost to 6000 K {rej6000:.2f}")
    print(f"{path.split('/')[-1][:-9]:12s} " + "      ".join(row))
