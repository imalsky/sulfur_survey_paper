"""Fraction of the Guillot prior whose profile stays in the opacity window (120-3380 K, 1e-8 to 10 bar), per planet."""

import re
import sys
from pathlib import Path

import numpy as np

SPECS = Path(__file__).resolve().parents[2] / "runs/survey"
P = np.logspace(-8, 1, 120)
TMIN, TMAX = 120.0, 3380.0


def guillot(p, g, kappa, gamma, tint, tirr):
    """Return the Guillot temperature profile, K, [n, len(p)] for pressures p (bar) and n parameter draws.

    g is the gravity (cgs), kappa the infrared opacity (cm^2 g^-1), gamma the opacity ratio, and tint and tirr the
    internal and irradiation temperatures (K).
    """
    tau = p[None, :] * 1e6 * kappa[:, None] / g
    s = 1 / np.sqrt(3)
    fac = 2 / 3 + s * (1 / gamma[:, None] + (gamma[:, None] - 1 / gamma[:, None]) * np.exp(-gamma[:, None] * tau / s))
    return (0.75 * tint[:, None] ** 4 * (2 / 3 + tau) + 0.75 * tirr[:, None] ** 4 * 0.25 * fac) ** 0.25


rng = np.random.default_rng(1)
n = 200000
tint_hi, k_lo, k_hi = (float(x) for x in sys.argv[1:4])
print(
    f"Tint 100-{tint_hi:.0f} K, log10 kappa {k_lo}-{k_hi}: valid fraction; "
    "induced Tint median and 84%; T(1 bar) 16-84% of valid draws"
)
for f in sorted(SPECS.glob("*_all.yaml")):
    t = f.read_text()
    g = float(re.search(r"^  tp_gravity_cgs: (\S+)", t, re.M).group(1))
    lo, hi = map(float, re.search(r"^  prior_Tirr: \[(\S+), (\S+)\]", t, re.M).groups())
    lk = rng.uniform(k_lo, k_hi, n)
    tint = rng.uniform(100, tint_hi, n)
    T = guillot(P, g, 10**lk, 10 ** rng.uniform(-3, np.log10(2), n), tint, rng.uniform(lo, hi, n))
    ok = np.all((T >= TMIN) & (T <= TMAX), axis=1)
    t1 = T[ok][:, np.argmin(abs(P - 1.0))]
    print(
        f"{f.stem:16s} valid {ok.mean():.2f}  Tint {np.median(tint[ok]):4.0f} {np.percentile(tint[ok], 84):4.0f}  "
        f"T1bar {np.percentile(t1, 16):5.0f}-{np.percentile(t1, 84):5.0f}  "
        f"kappa>0 valid {ok[lk > 0].mean() if (lk > 0).any() else 0:.2f}"
    )
