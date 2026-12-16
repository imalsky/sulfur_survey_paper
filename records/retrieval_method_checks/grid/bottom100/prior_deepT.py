"""Prior draws of the Guillot profile per rebuilt survey spec: T at 100 bar, and the fraction the window rejects.

No chemistry. The Guillot formula is the engine's (exojax atmprof_Guillot, f = 1/4); the ART grid is approximated
by a log grid from art_pbtm_bar to 1e-8 bar, the chemistry grid by 111 layers from 100 to 1e-8 bar.
"""

import sys
import numpy as np
import yaml

F = 0.25


def guillot(p_bar, g, kappa, gamma, Tint, Tirr):
    """Return the Guillot temperature (K) at pressure p_bar (bar) for the given gravity, opacity and temperatures."""
    tau = p_bar * 1e6 * kappa / g
    s3 = np.sqrt(3.0)
    fac = 2.0 / 3.0 + 1.0 / (gamma * s3) + (gamma / s3 - 1.0 / (gamma * s3)) * np.exp(-gamma * tau * s3)
    return (0.75 * Tint**4 * (2.0 / 3.0 + tau) + 0.75 * F * Tirr**4 * fac) ** 0.25


rng = np.random.default_rng(1)
N = 200_000
p_art = np.logspace(1, -8, 200)[None, :]
p_chem = np.logspace(2, -8, 111)[None, :]
for path in sys.argv[1:]:
    c = yaml.safe_load(open(path))["config"]
    g = c["tp_gravity_cgs"]
    u = lambda k: rng.uniform(*c[k], N)[:, None]
    Tirr, lk, lg, Tint = u("prior_Tirr"), u("prior_log10kappa"), u("prior_log10gamma"), u("prior_Tint")
    kap, gam = 10**lk, 10**lg
    Ta, Tc = guillot(p_art, g, kap, gam, Tint, Tirr), guillot(p_chem, g, kap, gam, Tint, Tirr)
    art_ok = (Ta.min(1) >= 220) & (Ta.max(1) <= 2980)
    new_ok = art_ok & (Tc.min(1) >= 220) & (Tc.max(1) <= 6000)
    old_ok = art_ok & (Tc.min(1) >= 220) & (Tc.max(1) <= 2980)
    T100 = Tc[:, 0]
    k = new_ok
    q = np.percentile(T100[k], [1, 5, 50, 95, 99])
    print(
        f"{path.split('/')[-1]:18s} g {g:6.0f} kept new {k.mean():.2f} (old-rule-at-100bar {old_ok.mean():.2f}); "
        f"T100 of kept p1/5/50/95/99 {q.round(0)}; kept with T100<1450 K {np.mean(T100[k] < 1450):.2f}, "
        f">4000 K {np.mean(T100[k] > 4000):.2f}; rejected for chem>6000 {np.mean(art_ok & (Tc.max(1) > 6000)):.2f}"
    )
    # the cold corner: Tint 300, lowest kappa, lowest Tirr, gamma 2
    corner = guillot(np.array([100.0]), g, 10 ** c["prior_log10kappa"][0], 2.0, 300.0, c["prior_Tirr"][0])
    tested = guillot(np.array([100.0]), g, 1e-2, 10**-0.5, 300.0, 0.7 * c["prior_Tirr"][1] / 1.4)
    print(f"{'':18s} T(100 bar): cold corner {corner[0]:.0f} K, round-2's Tint-300 setting {tested[0]:.0f} K")
