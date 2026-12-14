"""Nominal atmosphere file and 1 bar radius of a survey case (the recipe in notes "Design records", sulfur survey case)."""
import numpy as np

G = 6.6743e-8
KB = 1.380649e-16
AMU = 1.66053907e-24
SIGMA = 5.670374e-5
KAPPA, GAMMA, TINT, MU, KZZ = 0.01, 0.4, 300.0, 2.4, 1.0e9
P_BAR = np.logspace(2.0, -9.0, 121)  # 100 bar to 1e-9 bar, past both ends of the chemistry grid


def guillot(p_bar, g, teq):
    """Guillot (2010) Eq. 29 with f = 1/4, so Tirr^4 f = Teq^4."""
    tau = KAPPA * p_bar * 1e6 / g
    s3 = np.sqrt(3.0)
    irr = 2.0 / 3.0 + 1.0 / (GAMMA * s3) + (GAMMA / s3 - 1.0 / (GAMMA * s3)) * np.exp(-GAMMA * tau * s3)
    return (0.75 * TINT**4 * (2.0 / 3.0 + tau) + 0.75 * teq**4 * irr) ** 0.25


def radius_1bar(r_mbar, mp_g, teq, n=20001):
    """Integrate hydrostatic balance from the 1 mbar transit radius down to 1 bar on the nominal column."""
    lnp = np.linspace(np.log(1e-3), np.log(1.0), n)
    r = r_mbar
    for i in range(n - 1):
        p_mid = np.exp(0.5 * (lnp[i] + lnp[i + 1]))
        g = G * mp_g / r**2
        t = guillot(p_mid, g, teq)
        r -= KB * t / (MU * AMU * g) * (lnp[i + 1] - lnp[i])
    return r


def atm_text(g, teq):
    rows = ["#(dyne/cm2) (K)\t (cm2/s)", "Pressure\tTemp  \t Kzz"]
    for p, t in zip(P_BAR, guillot(P_BAR, g, teq)):
        rows.append(f"{p * 1e6:.4E}\t{t:.1f}\t {KZZ:.3E}")
    return "\n".join(rows) + "\n"
