"""Equilibrium H- number fraction from Saha balances: H2 = 2H, Na and K thermal ionization, H + e = H-.

Upper bound for cool planets: no alkali condensation (Na2S, KCl) and no photoionization. Solar Na/H, K/H from
Asplund et al. 2009 (log eps 6.24, 5.03), scaled by the metallicity.
"""

import numpy as np

k, h, me, amu, eV = 1.380649e-16, 6.62607015e-27, 9.1093837e-28, 1.66053907e-24, 1.602176634e-12
D0, TH_ROT, TH_VIB = 4.478 * eV, 87.6, 6332.0
CHI_HM, CHI = 0.754 * eV, {"Na": 5.139 * eV, "K": 4.341 * eV}
SOLAR = {"Na": 10 ** (6.24 - 12), "K": 10 ** (5.03 - 12)}
HE_H = 0.0851 * 2  # He per H2 for a fully molecular gas (He/H 0.0851)


def nq(m, T):
    """Return the quantum concentration (cm^-3) of particles of mass m (g) at temperature T (K)."""
    return (2 * np.pi * m * k * T / h**2) ** 1.5


def x_hminus(T, p_bar, Z):
    """Return the equilibrium H- number fraction at T (K), pressure p_bar (bar) and metallicity Z (x solar)."""
    n = p_bar * 1e6 / (k * T)
    mH = 1.00784 * amu
    kd = (2 * nq(mH, T)) ** 2 / (nq(2 * mH, T) * (T / (2 * TH_ROT)) / (1 - np.exp(-TH_VIB / T))) * np.exp(-D0 / (k * T))

    # n_H2 + n_H + n_He = n, n_He = 0.0851 (2 n_H2 + n_H), n_H^2 = kd n_H2
    def resid(nH):
        nH2 = nH**2 / kd
        return nH2 + nH + 0.0851 * (2 * nH2 + nH) - n

    lo, hi = 0.0, n
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if resid(mid) < 0 else (lo, mid)
    nH = 0.5 * (lo + hi)
    ntot_H = nH + 2 * nH**2 / kd
    S = {X: nq(me, T) * np.exp(-CHI[X] / (k * T)) for X in CHI}  # n_e n+/n0, g factor 1 for Na and K
    tot = {X: SOLAR[X] * Z * ntot_H for X in CHI}
    lo, hi = 0.0, sum(tot.values())
    for _ in range(200):
        ne = 0.5 * (lo + hi)
        f = sum(tot[X] * S[X] / (ne + S[X]) for X in CHI) - ne
        lo, hi = (ne, hi) if f > 0 else (lo, ne)
    nHm = nH * ne * 0.25 / nq(me, T) * np.exp(CHI_HM / (k * T))
    return nHm / n


print("log10 X_H- (number fraction), equilibrium upper bound")
for Z in (1, 10, 100):
    for p in (1e-3, 1e-2, 1e-1):
        row = " ".join(f"{np.log10(x_hminus(T, p, Z)):7.2f}" for T in (1000, 1200, 1400, 1500, 1600, 1800, 2000, 2200))
        print(f"Z={Z:>3}x p={p:.0e} bar   T=1000..2200: {row}")
print("T columns: 1000 1200 1400 1500 1600 1800 2000 2200 K")
