"""How much of the WASP-166b offset against Mayo et al. 2025 is the orbit held fixed in the channel fits?

usage: orbit_step.py STAGE4_RUN_DIR      (a replica's Stage 4 folder, holding one S4_*/ap*/*LCData.h5)
Every channel is fitted twice by least squares with a batman transit (quadratic limb darkening, both coefficients
free in 0-1) times a line in time: once with the orbit of the published fit-parameter file, once with the orbit of
the survey's white-light fit of the same visit (data/inhouse_reductions/WASP-166b/orbit.json). The light curves are
the same, so the change of depth is the orbit's alone.
"""

import json
import pathlib
import sys

import batman
import numpy as np
import xarray as xr
from scipy.optimize import least_squares

PAPER = pathlib.Path(__file__).resolve().parents[3]
PERIOD = 5.44354215  # days, the published file
PUBLISHED = (11.57, 88.40, 60325.721300)  # a/R*, inclination (deg), mid-transit (BMJD_TDB), the published file
PPM = 1e6

ours = json.loads((PAPER / "data" / "inhouse_reductions" / "WASP-166b" / "orbit.json").read_text())
SURVEY = (ours["a_rs"], ours["inc"], ours["t0_bmjd"])
(lc_file,) = pathlib.Path(sys.argv[1]).glob("S4_*/ap*/*LCData.h5")
with xr.open_dataset(lc_file, engine="h5netcdf") as ds:
    time = ds["time"].to_numpy()
    flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
flux = flux / np.nanmedian(flux, axis=1, keepdims=True)


def depth(lc: np.ndarray, orbit: tuple[float, float, float]) -> float:
    """Return the depth of a least-squares batman fit of light curve lc for a fixed orbit (a/R*, inclination, t0)."""
    a, inc, t0 = orbit
    good = np.isfinite(lc)
    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a, params.inc, params.ecc, params.w = t0, PERIOD, 0.054, a, inc, 0.0, 90.0
    params.limb_dark, params.u = "quadratic", [0.1, 0.1]
    model = batman.TransitModel(params, time[good])

    def resid(p):
        params.rp, params.u = p[0], [p[1], p[2]]
        return model.light_curve(params) * (p[3] + p[4] * (time[good] - t0)) - lc[good]

    fit = least_squares(resid, [0.054, 0.1, 0.1, 1.0, 0.0], bounds=([0, 0, 0, 0.9, -1], [0.5, 1, 1, 1.1, 1]))
    return fit.x[0] ** 2


published, survey = (np.array([depth(lc, orbit) for lc in flux]) for orbit in (PUBLISHED, SURVEY))
change = (survey - published) * PPM
print(
    f"published orbit a/R* {PUBLISHED[0]}, inc {PUBLISHED[1]} deg "
    f"(b = {PUBLISHED[0] * np.cos(np.radians(PUBLISHED[1])):.3f}); "
    f"survey orbit a/R* {SURVEY[0]:.3f}, inc {SURVEY[1]:.3f} deg (b = {SURVEY[0] * np.cos(np.radians(SURVEY[1])):.3f})"
)
print(
    f"{flux.shape[0]} channels: depth with the survey orbit minus depth with the published orbit: "
    f"mean {change.mean():+.1f} ppm, "
    f"scatter {change.std():.1f} ppm, range {change.min():+.1f} to {change.max():+.1f} ppm"
)
