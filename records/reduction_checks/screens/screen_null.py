"""How often the white-light residual screen would stop a visit that has no step.

usage: screen_null.py PLANET DET   (the planet folder in data/inhouse_reductions; nrs1 or nrs2)
Surrogates of the production white-light residuals are made by giving each Fourier component a random phase:
they keep the residuals' power spectrum, so their correlated noise, and hold no step. Prints the share of
N_SURROGATES whose largest statistic (white_fit.step_sigma) is above the driver's limit and above TRIAL_SIGMA,
and the 50th, 95th and 99th percentiles of that largest statistic. A surrogate is Gaussian, so outliers and
anything not stationary in the real residuals are not in it. Seed fixed.
"""

import glob
import pathlib
import sys

import numpy as np
from astropy.table import Table

PAPER = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))
from white_fit import step_sigma  # noqa: E402

N_SURROGATES = 200
RESIDUAL_SIGMA = 10.0  # the driver's limit when the logs were made
TRIAL_SIGMA = 7.0  # the driver's limit since the decision

planet, det = sys.argv[1], sys.argv[2]
(path,) = glob.glob(str(PAPER / "data/inhouse_reductions" / planet / det / "Stage5_white/*/*/*_Table_Save_white.txt"))
table = Table.read(path, format="ascii.ecsv")
resid = np.ma.filled(np.ma.asarray(table["lcdata"] - table["model"], dtype=np.float64), np.nan)
resid = resid[np.isfinite(resid)]
rng = np.random.default_rng(0)
amplitude = np.abs(np.fft.rfft(resid - resid.mean()))
largest = np.empty(N_SURROGATES)
for k in range(N_SURROGATES):
    phase = rng.uniform(0.0, 2.0 * np.pi, amplitude.size)
    largest[k] = np.nanmax(step_sigma(np.fft.irfft(amplitude * np.exp(1j * phase), n=resid.size)))
p50, p95, p99 = np.percentile(largest, (50, 95, 99))
print(
    f"{planet} {det}: {resid.size} points, real residuals {np.nanmax(step_sigma(resid)):.2f}; surrogates above "
    f"{RESIDUAL_SIGMA:.0f}: {100 * np.mean(largest > RESIDUAL_SIGMA):.1f} %, above {TRIAL_SIGMA:.0f}: "
    f"{100 * np.mean(largest > TRIAL_SIGMA):.1f} %; largest statistic 50/95/99 %: {p50:.2f} {p95:.2f} {p99:.2f}"
)
