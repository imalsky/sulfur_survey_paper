"""Nominal atmosphere file and 1 bar radius of a survey case (recipe: notes "Design records", sulfur survey case)."""

import numpy as np

# CGS constants (CODATA 2018; the Boltzmann constant is exact).
G = 6.6743e-8  # cm^3 g^-1 s^-2
KB = 1.380649e-16  # erg/K
AMU = 1.66053907e-24  # g
SIGMA = 5.670374e-5  # erg cm^-2 s^-1 K^-4, Stefan-Boltzmann

# Nominal profile of every survey case.
KAPPA = 0.01  # cm^2/g, infrared opacity
GAMMA = 0.4  # visible to infrared opacity ratio
TINT = 300.0  # K, internal temperature
MU = 2.4  # mean molecular weight
KZZ = 1.0e9  # cm^2/s, constant eddy diffusion

BAR = 1.0e6  # dyne/cm^2 in one bar
P_BAR = np.logspace(2.0, -9.0, 121)  # bar, 100 bar to 1e-9 bar: past both ends of the chemistry grid
P_TOP_BAR = 1e-3  # the 1 mbar level, where the transit radius is measured
N_RADIUS_POINTS = 20001  # points in ln P of the hydrostatic integral from 1 mbar to 1 bar


def guillot(p_bar: np.ndarray, g: float, teq: float) -> np.ndarray:
    """Temperature profile of Guillot (2010) Eq. 29 with f = 1/4, so Tirr^4 f = Teq^4.

    Parameters
    ----------
    p_bar : ndarray
        Pressure, bar.
    g : float
        Surface gravity, cm/s^2.
    teq : float
        Equilibrium temperature, K.

    Returns
    -------
    ndarray
        Temperature at `p_bar`, K.
    """
    tau = KAPPA * p_bar * BAR / g
    s3 = np.sqrt(3.0)
    irr = 2.0 / 3.0 + 1.0 / (GAMMA * s3) + (GAMMA / s3 - 1.0 / (GAMMA * s3)) * np.exp(-GAMMA * tau * s3)
    return (0.75 * TINT**4 * (2.0 / 3.0 + tau) + 0.75 * teq**4 * irr) ** 0.25


def radius_1bar(r_mbar: float, mp_g: float, teq: float, n: int = N_RADIUS_POINTS) -> float:
    """Integrate hydrostatic balance from the 1 mbar transit radius down to 1 bar on the nominal column.

    Parameters
    ----------
    r_mbar : float
        Radius at 1 mbar, cm.
    mp_g : float
        Planet mass, g.
    teq : float
        Equilibrium temperature, K.
    n : int
        Points in ln P between 1 mbar and 1 bar.

    Returns
    -------
    float
        Radius at 1 bar, cm.
    """
    lnp = np.linspace(np.log(P_TOP_BAR), np.log(1.0), n)
    r = r_mbar
    for i in range(n - 1):
        p_mid = np.exp(0.5 * (lnp[i] + lnp[i + 1]))
        g = G * mp_g / r**2
        t = guillot(p_mid, g, teq)
        r -= KB * t / (MU * AMU * g) * (lnp[i + 1] - lnp[i])
    return r


def atm_text(g: float, teq: float) -> str:
    """Return the text of the atmosphere file: pressure (dyne/cm^2), temperature (K) and Kzz (cm^2/s) on `P_BAR`.

    Parameters
    ----------
    g : float
        Surface gravity, cm/s^2.
    teq : float
        Equilibrium temperature, K.
    """
    rows = ["#(dyne/cm2) (K)\t (cm2/s)", "Pressure\tTemp  \t Kzz"]
    rows += [f"{p * BAR:.4E}\t{t:.1f}\t {KZZ:.3E}" for p, t in zip(P_BAR, guillot(P_BAR, g, teq), strict=True)]
    return "\n".join(rows) + "\n"
