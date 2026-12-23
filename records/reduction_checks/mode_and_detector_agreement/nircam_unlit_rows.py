"""WASP-107b F322W2: can the electronic noise of one amplifier make a false depth step at an amplifier edge?

Takes last minus first group of each raw integration, sums unlit rows as if they were a spectrum, scales the sum by the
star's flux and fits a transit to the difference between neighbouring amplifiers. The answer should be zero.
Usage, from the top of the repository: python <this file> <NIRCam superbias file for SUBGRISM256>
"""

import sys

import batman
import numpy as np
from astropy.io import fits
from w107_light_curves import CLIP_SIGMA, MAD_TO_SIGMA, OURS, PERIOD_DAY, load

UNLIT_ROWS = slice(80, 250)
APERTURE_ROWS = 19  # half-width 9, as production
AMPLIFIERS = (slice(4, 512), slice(512, 1024), slice(1024, 1536))
LIT_COLUMNS = (slice(480, 512), slice(512, 1024), slice(1024, 1536))  # for the star's flux
TRACE_ROW = 35

visit = load("WASP-107b_F322W2", "nrcalong", [(0, 1)])
bias = fits.getdata(sys.argv[1], "SCI")
levels, star = [], []
for path in sorted((OURS / "WASP-107b_F322W2/uncal").glob("*nrcalong_uncal.fits")):
    with fits.open(path, memmap=False) as file:
        ramps = file["SCI"].data
    if ramps.shape[2:] != bias.shape:
        raise ValueError(f"superbias {bias.shape} does not match the frames {ramps.shape[2:]}")
    for ramp in ramps:
        frame = ramp[-1].astype(np.float32) - ramp[0]
        frame -= np.median(frame[UNLIT_ROWS], axis=0)
        levels.append([np.median(frame[UNLIT_ROWS, columns], axis=1) for columns in AMPLIFIERS])
        box = frame[TRACE_ROW - APERTURE_ROWS // 2 : TRACE_ROW + APERTURE_ROWS // 2 + 1].sum(axis=0)
        star.append([np.median(box[columns]) for columns in LIT_COLUMNS])
rows = np.array(levels)  # [integration, amplifier, row]
flux = np.median(star, axis=0)

params = batman.TransitParams()
params.t0, params.per, params.ecc, params.w = 0.0, PERIOD_DAY, 0.0, 90.0
params.rp, params.a, params.inc = visit.orbit["rp"], visit.orbit["a_rs"], visit.orbit["inc"]
params.limb_dark, params.u = "quadratic", list(visit.ld[len(visit.ld) // 2])
dip = 1 - batman.TransitModel(params, visit.time_day).light_curve(params)
design = np.c_[np.ones_like(dip), visit.time_day, -dip / visit.orbit["rp"] ** 2]
starts = range(0, rows.shape[2] - APERTURE_ROWS + 1, APERTURE_ROWS)
for edge, (left, right) in {"2.89 um": (0, 1), "3.39 um": (1, 2)}.items():
    steps, errors = [], []
    for start in starts:
        spectrum = 1e6 * rows[:, :, start : start + APERTURE_ROWS].sum(axis=2) / flux
        curve, use = spectrum[:, right] - spectrum[:, left], visit.kept.copy()
        for _ in range(3):
            fit = np.linalg.lstsq(design[use], curve[use], rcond=None)[0]
            residual = curve - design @ fit
            sigma = MAD_TO_SIGMA * np.median(abs(residual[use]))
            use &= abs(residual) < CLIP_SIGMA * sigma
        steps.append(fit[2])
        errors.append(sigma * np.sqrt(np.linalg.inv(design[use].T @ design[use])[2, 2]))
    rms = np.sqrt(np.mean(np.square(steps)))
    print(
        f"{edge}: false steps {np.round(steps).astype(int)} ppm, rms {rms:.0f}, "
        f"white-noise error {np.median(errors):.0f}"
    )
