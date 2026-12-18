"""Candidate repair of ExoTiC-LD 3.2.1's band integration, and an exact reference integrator.

ExoTiC-LD `_integrate_I_mu` (ld_computation.py:620-684) keeps only the throughput samples and the model rows strictly
inside the band and interpolates each with fill_value=0, so the integrand is zero outside
[max(first sample, first row), min(last sample, last row)]. The repair interpolates both on their full arrays and
integrates over the requested band exactly (Simpson on the union of all knots: the product of two piecewise-linear
functions is piecewise quadratic, so the rule is exact).
"""

import numpy as np
from exotic_ld import StellarLimbDarkening


def band_integral(a, b, xw, yw, xs, ys):
    """Integral over [a, b] of interp(xw, yw) times interp(xs, ys), both piecewise linear and zero off their span.

    yw may be 2D [n, nmu]; returns [nmu] (or a scalar for 1D).
    """
    knots = np.unique(np.concatenate([[a, b], xw[(xw > a) & (xw < b)], xs[(xs > a) & (xs < b)]]))
    x0, x1 = knots[:-1], knots[1:]
    xm = 0.5 * (x0 + x1)

    def f(x):
        s = np.interp(x, xs, ys, left=0.0, right=0.0)
        if yw.ndim == 1:
            return s * np.interp(x, xw, yw, left=0.0, right=0.0)
        w = np.column_stack([np.interp(x, xw, yw[:, k], left=0.0, right=0.0) for k in range(yw.shape[1])])
        return s[:, None] * w

    h = (x1 - x0)[:, None] if yw.ndim > 1 else x1 - x0
    return np.sum(h / 6.0 * (f(x0) + 4.0 * f(xm) + f(x1)), axis=0)


def _integrate_I_mu_full(self, wavelength_range, mode, custom_wavelengths, custom_throughput):
    """ExoTiC-LD's `_integrate_I_mu` with both interpolants on their full arrays and an exact rule over the band."""
    if mode == "custom":
        s_wavelengths, s_throughputs = np.asarray(custom_wavelengths, float), np.asarray(custom_throughput, float)
    else:
        s_wavelengths, s_throughputs = self._read_sensitivity_data(mode)
    a, b = np.sort(np.asarray(wavelength_range, float))
    if b < s_wavelengths[0] or s_wavelengths[-1] < a:
        raise ValueError(f"Wavelength range {a}-{b} A has no overlap with instrument mode {mode}.")
    if b < self.stellar_wavelengths[0] or self.stellar_wavelengths[-1] < a:
        raise ValueError(f"Wavelength range {a}-{b} A has no overlap with the stellar model.")
    self.I_mu = band_integral(a, b, self.stellar_wavelengths, self.stellar_intensities, s_wavelengths, s_throughputs)
    if self.I_mu[0] == 0.0:
        raise ValueError("Zero intensity in this passband, check your wavelength range is correct and in angstroms.")
    self.I_mu = self.I_mu / self.I_mu[0]


SHIPPED = StellarLimbDarkening._integrate_I_mu


def apply():
    """Install the repair in ExoTiC-LD."""
    StellarLimbDarkening._integrate_I_mu = _integrate_I_mu_full


def revert():
    """Put ExoTiC-LD's shipped integration back."""
    StellarLimbDarkening._integrate_I_mu = SHIPPED


def interval_edges(rows, anchor):
    """Edges of the intervals whose centres are `rows` (Kurucz's 1221 ODF intervals), from one known edge `anchor`."""
    k = int(np.searchsorted(rows, anchor))  # anchor lies between rows[k-1] and rows[k]
    e = np.empty(rows.size + 1)
    e[k] = anchor
    for i in range(k, rows.size):
        e[i + 1] = 2 * rows[i] - e[i]
    for i in range(k - 1, -1, -1):
        e[i] = 2 * rows[i] - e[i + 1]
    return e


def step_sampled(rows, inten, edges, lo, hi, eps=1e-6):
    """The model held constant over each interval (rows inside [lo, hi] A), as points at each edge +- eps."""
    keep = np.where((edges[1:] > lo) & (edges[:-1] < hi))[0]
    x = np.column_stack([edges[keep] + eps, edges[keep + 1] - eps]).ravel()
    y = np.repeat(inten[keep], 2, axis=0)
    return x, y
