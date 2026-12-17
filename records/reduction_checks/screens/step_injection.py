"""What the white-light residual screen sees: steps injected into one detector's white light curve.

usage: step_injection.py PLANET DET   (the planet folder in data/inhouse_reductions; nrs1 or nrs2)
A step of a given size is added to the production white light curve at each of N_POSITIONS integrations, the
depth and the linear baseline are fitted again by linear least squares about the production model, and the
driver's own statistic (white_fit.step_sigma) is read on the new residuals. Prints, per step size: the share
of positions where the screen stops the visit (statistic above RESIDUAL_SIGMA, the driver's limit of 10 when
the logs were made), and the change of the white depth that the steps it lets through cause; also the share a
limit of TRIAL_SIGMA would stop.
The first and last two windows are outside the statistic's reach and are not injected. The refit is linear:
the orbit stays at its production values.
"""

import glob
import pathlib
import sys

import numpy as np
from astropy.table import Table

PAPER = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))
from white_fit import SCREEN_WINDOW, step_sigma  # noqa: E402

STEPS_PPM = (100.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1200.0)
N_POSITIONS = 60
RESIDUAL_SIGMA = 10.0  # the driver's limit when the logs were made
TRIAL_SIGMA = 7.0  # the driver's limit since the decision; the nine reduced visits read 3.2 to 5.3 with no step
PPM = 1e6

planet, det = sys.argv[1], sys.argv[2]
(path,) = glob.glob(str(PAPER / "data/inhouse_reductions" / planet / det / "Stage5_white/*/*/*_Table_Save_white.txt"))
table = Table.read(path, format="ascii.ecsv")
names = ("time", "lcdata", "astrophysical model", "model")
cols = [np.ma.filled(np.ma.asarray(table[name], dtype=np.float64), np.nan) for name in names]
keep = np.all(np.isfinite(cols), axis=0)
time, flux, transit, model = (c[keep] for c in cols)
baseline = model / transit
depth = 1.0 - transit.min()
design = np.column_stack([baseline * (transit - 1.0) / depth, np.ones_like(time), time - time.mean()])
solver = np.linalg.pinv(design)


def refit(y: np.ndarray) -> tuple[float, float]:
    """Return the depth change of the linear refit of y - model, and the screen's largest statistic after it."""
    coef = solver @ y
    return float(coef[0]), float(np.nanmax(step_sigma(y - design @ coef)))


shift0, sigma0 = refit(flux - model)
inside = np.flatnonzero(transit < 1.0)
print(
    f"{planet} {det}: {time.size} points, depth {PPM * depth:.0f} ppm, transit {inside[0]}-{inside[-1]}; "
    f"statistic with no injection {sigma0:.2f} (limit {RESIDUAL_SIGMA})"
)
positions = np.linspace(2 * SCREEN_WINDOW, time.size - 2 * SCREEN_WINDOW, N_POSITIONS).astype(int)
for size in STEPS_PPM:
    results = [refit(flux - model + size / PPM * baseline * (np.arange(time.size) >= i)) for i in positions]
    shift = PPM * (np.array([r[0] for r in results]) - shift0)
    sigma = np.array([r[1] for r in results])
    passed = sigma <= RESIDUAL_SIGMA
    line = (
        f"  step {size:5.0f} ppm: stopped at {100 * np.mean(np.logical_not(passed)):3.0f} % of positions "
        f"({100 * np.mean(sigma > TRIAL_SIGMA):3.0f} % at a limit of {TRIAL_SIGMA:.0f})"
    )
    if passed.any():
        worst = int(np.argmax(np.abs(shift[passed])))
        line += (
            f"; depth change where it passes: median |{np.median(np.abs(shift[passed])):.0f}| ppm, "
            f"largest {shift[passed][worst]:+.0f} ppm (step at point {positions[passed][worst]})"
        )
    print(line)
