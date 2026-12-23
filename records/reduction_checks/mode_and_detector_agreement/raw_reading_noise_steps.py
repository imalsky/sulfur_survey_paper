"""WASP-107b F322W2: does removing the electronic noise on the raw readings change the steps at the amplifier edges?

Compares test extractions of the same exposure, each with a different noise step, with the production one, with one
another and with NRS1. Fits a constant with steps at the edges, then the same with a slope added.
Usage, from the top of the repository: python <this file> <folder with none/row/amplifier/rawrow_spec.npz>
"""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from w107_light_curves import MAD_TO_SIGMA, binned, depths, fit_terms, load

AMPLIFIER_EDGES_UM = (2.893, 3.391)
BIN_UM = 0.03
NRS1_BAND_UM = (2.80, 3.715)
NIRCAM_BAND_UM = (2.45, 3.85)  # inside the third amplifier, whose edge is at 3.892 um


def bins(band: tuple[float, float]) -> np.ndarray:
    """Return bin edges about BIN_UM wide that fall on the amplifier edges."""
    ends = (band[0], *AMPLIFIER_EDGES_UM, band[1])
    parts = [
        np.linspace(low, high, max(2, round((high - low) / BIN_UM) + 1))[:-1]
        for low, high in zip(ends[:-1], ends[1:], strict=True)
    ]
    return np.append(np.concatenate(parts), band[1])


def report(label: str, edges: np.ndarray, y: np.ndarray, covariance: np.ndarray) -> None:
    """Print the steps of y without and with a slope in the fit."""
    centre = (edges[1:] + edges[:-1]) / 2
    steps = [centre > edge for edge in AMPLIFIER_EDGES_UM]
    design = np.c_[np.ones_like(centre), *steps, centre - centre.mean()].astype(float)
    flat = fit_terms(y, covariance, design[:, :1])[0]
    chi2, value, error = fit_terms(y, covariance, design[:, :3])
    print(
        f"{label:28s} {value[1]:+6.1f} +- {error[1]:4.1f}, {value[2]:+6.1f} +- {error[2]:4.1f} ppm; "
        f"chi2 {flat:6.1f} -> {chi2:5.1f}, {y.size} bins"
    )
    chi2, value, error = fit_terms(y, covariance, design)
    print(
        f"{'  with a slope':28s} {value[1]:+6.1f} +- {error[1]:4.1f}, {value[2]:+6.1f} +- {error[2]:4.1f} ppm; "
        f"slope {value[3]:+.0f} +- {error[3]:.0f} ppm/um, chi2 {chi2:.1f}"
    )


production = load("WASP-107b_F322W2", "nrcalong", [(0, 1)])
versions = {"production": production}
for path in sorted(Path(sys.argv[1]).glob("*_spec.npz")):
    with np.load(path) as file:
        if not np.allclose(file["wave_1d"], production.wave_um, equal_nan=True):
            raise ValueError(f"{path}: wavelengths differ from production")
        versions[path.stem.removesuffix("_spec")] = replace(production, flux=file["optspec"].astype(float))
control = versions["none"].flux / production.flux - 1
print(f"none / production - 1: largest {np.nanmax(abs(control)):.1e}, median {np.nanmedian(abs(control)):.1e}")

edges = bins(NRS1_BAND_UM)
nrs1 = load("WASP-107b_G395H", "nrs1", [(0, 1), (803, 840)])
b, b_cov = depths(nrs1, binned(nrs1, nrs1.flux, edges), edges)
print("\nVersion minus NRS1")
for name, visit in versions.items():
    curves = binned(visit, visit.flux, edges)
    a, a_cov = depths(visit, curves, edges)
    report(name, edges, a - b, a_cov + b_cov)
    scatter = MAD_TO_SIGMA * np.median(abs(np.diff(curves, axis=1))) / np.sqrt(2)
    error = np.sqrt(np.median(np.diag(a_cov)))
    print(f"  point-to-point scatter {1e6 * scatter:.0f} ppm, median depth error {error:.0f} ppm")

edges = bins(NIRCAM_BAND_UM)
curves = {name: binned(visit, visit.flux, edges) for name, visit in versions.items()}
print("\nSame exposure, from the difference of the light curves")
for first, second in (
    ("row", "none"),
    ("rawrow", "none"),
    ("amplifier", "none"),
    ("amplifier", "row"),
    ("amplifier", "rawrow"),
):
    y, covariance = depths(production, curves[first] - curves[second], edges, difference=True)
    report(f"{first} minus {second}", edges, y, covariance)
