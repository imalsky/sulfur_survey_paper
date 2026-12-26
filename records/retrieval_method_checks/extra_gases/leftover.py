"""Is what a fit of band_shapes.py leaves in WASP-107b's MIRI bins more than the detector's noise makes?

usage: python leftover.py NOISE < band_shapes.log   (any Python with numpy)
NOISE holds 400 simulated MIRI spectra of this visit with no planet signal, one a row, ppm: light curves with the light
traded between neighbouring rows, sized on the visit, put through the survey's own light-curve fit. For each fit it
prints the chi-square of MIRI's residuals with their covariance and a free offset, the share of the noise spectra with
at least as much, the gain of the best single Gaussian hump (centre 5.5 to 11.5 um, sigma 0.15 to 0.4 um), the share
of the noise spectra whose best hump gains at least as much, the joint chi-square of the two bins at 7.62 and 7.88 um,
and the share of the noise spectra with any two neighbouring high bins at least as strong.
"""

import itertools
import sys

import numpy as np

noise = np.loadtxt(sys.argv[1], delimiter=",")
n, k = noise.shape
wl, one = 5.125 + 0.25 * np.arange(k), np.ones(k)
inv = np.linalg.inv(np.cov(noise.T)) * (n - k - 2) / (n - 1)  # Hartlap et al. 2007
inv -= np.outer(inv @ one, one @ inv) / (one @ inv @ one)  # a free offset
humps = {
    (c, s): np.exp(-0.5 * ((wl - c) / s) ** 2)
    for c, s in itertools.product(np.arange(5.5, 11.6, 0.125), (0.15, 0.25, 0.4))
}


def best_hump(e):
    """Return the largest gain in chi-square of one hump, its centre, sigma and height."""
    return max(((g @ inv @ e) ** 2 / (g @ inv @ g), c, s, (g @ inv @ e) / (g @ inv @ g)) for (c, s), g in humps.items())


centred = np.eye(k) - np.outer(one, one @ np.linalg.inv(np.cov(noise.T))) / (one @ np.linalg.inv(np.cov(noise.T)) @ one)
spread = centred @ np.cov(noise.T) @ centred.T * (n - 1) / (n - k - 2)


def pairs(e):
    """Return the joint chi-square of every two neighbouring bins, 0 where they are not both high."""
    e = centred @ e
    chi = [e[i : i + 2] @ np.linalg.solve(spread[i : i + 2, i : i + 2], e[i : i + 2]) for i in range(k - 1)]
    return np.where((e[1:] > 0) & (e[:-1] > 0), chi, 0)


chi2 = np.einsum("ij,jk,ik->i", noise, inv, noise)
gains, high = np.array([best_hump(e)[0] for e in noise]), np.array([pairs(e).max() for e in noise])
PAIR = 10  # the bins at 7.62 and 7.88 um
print("best hump in the noise, 90, 95 and 99 % level:", *np.percentile(gains, (90, 95, 99)).round(1))
for line in sys.stdin:
    if "MIRI ppm" in line:
        e = np.array([float(x) for x in line.split("MIRI ppm")[1].split()])
        c, (gain, at, sigma, height) = e @ inv @ e, best_hump(e)
        print(
            f"{line.split(': chi2')[0]}: chi2 {c:.1f}, share {(chi2 >= c).mean():.4f}; hump {gain:.1f} at {at:.2f} um"
            f" (sigma {sigma}, {height:.0f} ppm), share {(gains >= gain).mean():.4f};"
            f" pair {pairs(e)[PAIR]:.1f}, share {(high >= pairs(e)[PAIR]).mean():.4f}"
        )
