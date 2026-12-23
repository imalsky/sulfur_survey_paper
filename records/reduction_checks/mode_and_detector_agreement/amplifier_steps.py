"""WASP-107b: F322W2 minus NRS1 against the edges of NIRCam's amplifiers (columns 512 and 1024: 2.893 and 3.391 um).

Fits a constant with two steps, first at the amplifier edges and then at every other pair of bin edges.
Run from the top of the repository.
"""

from itertools import combinations

import numpy as np
from w107_light_curves import binned, depths, fit_terms, load

AMPLIFIER_EDGES_UM = (2.893, 3.391)
BAND_UM = (2.80, 3.715)
BIN_UM = 0.03
SMALLEST_GAP_UM = 0.05  # between two steps

ends = (BAND_UM[0], *AMPLIFIER_EDGES_UM, BAND_UM[1])
parts = [
    np.linspace(low, high, max(2, round((high - low) / BIN_UM) + 1))[:-1]
    for low, high in zip(ends[:-1], ends[1:], strict=True)
]
edges = np.append(np.concatenate(parts), BAND_UM[1])
nrs1 = load("WASP-107b_G395H", "nrs1", [(0, 1), (803, 840)])
nircam = load("WASP-107b_F322W2", "nrcalong", [(0, 1)])
a, a_cov = depths(nircam, binned(nircam, nircam.flux, edges), edges)
b, b_cov = depths(nrs1, binned(nrs1, nrs1.flux, edges), edges)
centre = (edges[1:] + edges[:-1]) / 2


def two_steps(pair: tuple[float, float]) -> tuple[float, np.ndarray, np.ndarray]:
    """Fit a constant plus a step at each wavelength of the pair."""
    design = np.c_[np.ones_like(centre), centre > pair[0], centre > pair[1]].astype(float)
    return fit_terms(a - b, a_cov + b_cov, design)


chi2_flat = fit_terms(a - b, a_cov + b_cov, np.ones((centre.size, 1)))[0]
chi2, step, error = two_steps(AMPLIFIER_EDGES_UM)
print(f"one offset: chi2 {chi2_flat:.1f} for {centre.size - 1}")
print(f"steps at {AMPLIFIER_EDGES_UM} um: chi2 {chi2:.1f} for {centre.size - 3}")
print(f"  {step[1]:+.0f} +- {error[1]:.0f} and {step[2]:+.0f} +- {error[2]:.0f} ppm")
pairs = [pair for pair in combinations(edges[2:-2], 2) if pair[1] - pair[0] > SMALLEST_GAP_UM]
better = sum(two_steps(pair)[0] < chi2 - 1e-6 for pair in pairs)
print(f"  pairs of bin edges that fit better: {better} of {len(pairs)}")
