"""How MIRI slitless counts depend on brightness, measured on starlight alone.

1. The counts left after a reset: one curve per reading step, from the ramps of four planet hosts outside transit.
2. The loss at a high count rate: nine CALSPEC stars, their measured rate over the photons of their CALSPEC spectrum.

usage: python measure.py > measure.log   (from this folder; reads mean_ramps.npz, made by star_pix.py)
The constants of code/reduction_pipeline/extra_errors.py are the curves printed here and the linear loss rounded with a
second, independent fit of the same stars (6.2e-7).
"""

from datetime import date
from pathlib import Path

import numpy as np

HOSTS = ("WASP-107b", "WASP-80b", "WASP-39b", "HAT-P-12b")
N_STEPS = 10  # reading steps with leftover counts
CHARGE = 5e4  # DN
SKIP_READINGS = 12  # of a long ramp, before its rate is steady
BAND_ERROR = 0.004  # of one star's response in one 0.25 um band
STAR_PRIOR = 0.01  # error of a CALSPEC star's absolute level
SETTLING_YEARS = 0.8  # time scale of the drift of MIRI's sensitivity, from 2022 June
RATE = 2e4  # DN per reading per row
BRIGHTEST = 4.4e4  # bands above this rate are left out
F = np.load(Path(__file__).with_name("mean_ramps.npz"))
EDGES = F["band_edges_um"]
np.set_printoptions(precision=3, suppress=True, linewidth=200)


def banded(rows, wavelength):
    """Return the mean over the rows of each band."""
    inside = [(wavelength >= a) & (wavelength < b) for a, b in zip(EDGES[:-1], EDGES[1:], strict=True)]
    return np.array([np.nanmean(rows[..., k], axis=-1) for k in inside]).T


def steady_rate(ramp):
    """Return the rate of a long ramp by band, from the slope of its later readings."""
    n = len(ramp)
    first = max(SKIP_READINGS, n // 2)
    return np.polyfit(np.arange(first, n - 1), ramp[first : n - 1], 1)[0]


def after_reset():
    """Return the quadratics of ln E_j in ln(D / CHARGE), by reading step from the first."""
    charge, extra = [], []
    for v in HOSTS:
        ramp = banded(F[f"ramp/{v}"], F[f"wl/{v}"])
        charge.append(ramp[-2] - ramp[0])
        extra.append(np.diff(ramp, axis=0)[:N_STEPS] - steady_rate(ramp))
    x, extra = np.log(np.concatenate(charge) / CHARGE), np.concatenate(extra, axis=1)
    return [np.polyfit(x[e > 0], np.log(e[e > 0]), 2) for e in extra]


def star_rate(ramp, curves):
    """Return a star's DN per reading per row by band, the leftover counts taken off."""
    ramp, n = banded(ramp, F["wavelength_um"]), len(ramp)
    if n > 2 * SKIP_READINGS:
        return steady_rate(ramp)
    x = np.log((ramp[-2] - ramp[0]) / CHARGE)
    steps = range(1, min(n - 2, 9))
    return np.mean([ramp[j + 1] - ramp[j] - np.exp(np.polyval(curves[j], x)) for j in steps], axis=0)


def loss(rates, stars, power):
    """Fit ln(rate / photons) = band + band drift with date + star - loss (rate / RATE)^power; return loss and chi2."""
    names = sorted({str(F[f"calspec/{v}"]) for v in stars})
    n_band = len(EDGES) - 1
    rows, values, weights = [], [], []
    for v in stars:
        years = (date.fromisoformat(str(F[f"date/{v}"])) - date(2022, 6, 1)).days / 365.25
        y = np.log(rates[v] / F[f"photons/{v}"])
        for b in np.flatnonzero(rates[v] <= BRIGHTEST):
            row = np.zeros(1 + 2 * n_band + len(names))
            row[0], row[1 + b] = -((rates[v][b] / RATE) ** power), 1
            row[1 + n_band + b] = 1 - np.exp(-years / SETTLING_YEARS)
            row[1 + 2 * n_band + names.index(str(F[f"calspec/{v}"]))] = 1
            rows.append(row), values.append(y[b]), weights.append(1 / BAND_ERROR)
    for k in range(len(names)):
        rows.append(np.eye(1, 1 + 2 * n_band + len(names), 1 + 2 * n_band + k)[0])
        values.append(0.0), weights.append(1 / STAR_PRIOR)
    a, y, w = np.array(rows), np.array(values), np.array(weights)
    fit = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)[0]
    return fit[0], np.sum(((y - a @ fit) * w) ** 2), len(y) - len(names)


curves = after_reset()
print("counts left after a reset, ln E_j = a2 x^2 + a1 x + a0, x = ln(D / 50000 DN), E in DN per row")
for j, c in enumerate(curves):
    print(f"  step {j + 1:2d}  {c}")
stars = [k.split("/")[1] for k in F.files if k.startswith("star/") and k != "star/muCol"]
rates = {v: star_rate(F[f"star/{v}"], curves) for v in stars}
print("\nloss of counts, % at 20,000 DN per reading per row")
for tag, use in (
    ("all", stars),
    ("without HR 6538, near saturation", [v for v in stars if v != "HR6538"]),
    ("A stars", [v for v in stars if str(F[f"calspec/{v}"])[:4] in {"bd60", "hd18", "hd28", "hd12"}]),
):
    for power in (0.75, 1.0, 1.5, 2.0, 3.0):
        size, chi2, n = loss(rates, use, power)
        print(f"  {tag:33s} power {power:.2f}: {100 * size:.2f}, chi2 {chi2:.1f} for {n} bands")
