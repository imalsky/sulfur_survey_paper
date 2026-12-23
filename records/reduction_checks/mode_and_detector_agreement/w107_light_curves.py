"""Shared light-curve steps of the WASP-107b F322W2 against NRS1 checks: binning, transit fit, comparison.

Depths come from a linear least-squares fit at the production orbit and limb darkening: a transit times a line in
time, plus the depth derivative. Errors use the scatter of the residuals and their correlation between bins.
Run the scripts that import this from the top of the repository.
"""

import json
from dataclasses import dataclass
from pathlib import Path

import batman
import h5py
import numpy as np

OURS = Path("data/inhouse_reductions")
PERIOD_DAY = 5.7214742
DEPTH_STEP = 1.01  # factor on Rp/R* for the derivative of the transit
CLIP_SIGMA = 4.5
MAD_TO_SIGMA = 1.4826


@dataclass
class Visit:
    """One detector's extracted spectra with the production orbit and limb darkening."""

    time_day: np.ndarray  # from mid-transit
    flux: np.ndarray  # [integration, column]
    wave_um: np.ndarray
    orbit: dict[str, float]
    ld_wave_um: np.ndarray
    ld: np.ndarray  # quadratic coefficients [bin, 2]
    kept: np.ndarray  # integrations used


def load(visit: str, detector: str, clips: list[tuple[int, int]]) -> Visit:
    """Read the Stage 3 spectra of a visit; clips are the integrations left out."""
    base = OURS / visit / detector
    orbit = json.loads((OURS / visit / "orbit.json").read_text())["detectors"][detector]
    with h5py.File(next(base.glob("Stage3/*/*/S3_*_SpecData.h5"))) as file:
        time, flux = file["time"][:].astype(float), file["optspec"][:].astype(float)
        wave = file["wave_1d"][:].astype(float)
    with h5py.File(sorted(base.glob("Stage4_sci/*/*/S4_*_LCData.h5"))[-1]) as file:
        order = np.argsort(file["wave_mid"][:])
        ld_wave, ld = file["wave_mid"][:][order], file["exotic-ld_quad"][:][order]
    kept = np.ones(time.size, bool)
    for first, last in clips:
        kept[first:last] = False
    return Visit(time - orbit["t0_bmjd"], flux, wave, orbit, ld_wave, ld, kept)


def binned(visit: Visit, flux: np.ndarray, edges_um: np.ndarray) -> np.ndarray:
    """Return light curves [bin, integration]: weighted means of the quiet columns over their medians."""
    with np.errstate(all="ignore"):
        scaled = flux / np.nanmedian(flux, axis=0)
        noise = MAD_TO_SIGMA * np.nanmedian(abs(np.diff(scaled, axis=0)), axis=0)
    good = np.isfinite(noise) & (np.isfinite(scaled).mean(axis=0) > 0.9)
    good &= noise < 3 * np.nanmedian(noise)
    curves = []
    for low, high in zip(edges_um[:-1], edges_um[1:], strict=True):
        use = good & (visit.wave_um >= low) & (visit.wave_um < high)
        part = scaled[:, use]
        middle = np.nanmedian(part, axis=1, keepdims=True)
        part = np.where(abs(part - middle) < 6 * noise[use], part, middle)
        curves.append(np.average(part, axis=1, weights=noise[use] ** -2))
    return np.array(curves)


def depths(
    visit: Visit, curves: np.ndarray, edges_um: np.ndarray, *, difference: bool = False
) -> tuple[np.ndarray, np.ndarray]:
    """Return depths (ppm) and their covariance; `difference` means the curves are a difference of two."""
    params = batman.TransitParams()
    params.t0, params.per, params.ecc, params.w = 0.0, PERIOD_DAY, 0.0, 90.0
    params.a, params.inc, params.limb_dark = visit.orbit["a_rs"], visit.orbit["inc"], "quadratic"
    ratio, time = visit.orbit["rp"], visit.time_day

    def transit(rp: float, coefficients: list[float]) -> np.ndarray:
        params.rp, params.u = rp, coefficients
        return batman.TransitModel(params, time).light_curve(params)

    depth, error, residuals = [], [], []
    for centre, curve in zip((edges_um[1:] + edges_um[:-1]) / 2, curves, strict=True):
        ld = [float(np.interp(centre, visit.ld_wave_um, visit.ld[:, i])) for i in (0, 1)]
        model = transit(ratio, ld)
        slope = (transit(ratio * DEPTH_STEP, ld) - model) / (ratio**2 * (DEPTH_STEP**2 - 1))
        flat = np.ones_like(time) if difference else model
        design, use = np.c_[flat, flat * time, slope], visit.kept.copy()
        for _ in range(3):
            coefficient = np.linalg.lstsq(design[use], curve[use], rcond=None)[0]
            residual = curve - design @ coefficient
            sigma = MAD_TO_SIGMA * np.median(abs(residual[use]))
            use &= abs(residual) < CLIP_SIGMA * sigma
        depth.append(coefficient[2] if difference else ratio**2 + coefficient[2] / coefficient[0])
        error.append(sigma * np.sqrt(np.linalg.inv(design[use].T @ design[use])[2, 2]))
        residuals.append(residual)
    correlation = np.corrcoef(np.array(residuals)[:, visit.kept])
    return 1e6 * np.array(depth), 1e12 * correlation * np.outer(error, error)


def fit_terms(y: np.ndarray, covariance: np.ndarray, design: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """Return chi-square, coefficients and errors of a generalised least-squares fit."""
    inverse = np.linalg.inv(covariance)
    spread = np.linalg.inv(design.T @ inverse @ design)
    coefficient = spread @ design.T @ inverse @ y
    residual = y - design @ coefficient
    return float(residual @ inverse @ residual), coefficient, np.sqrt(np.diag(spread))
