"""Size of Eureka! 1.4's read-noise scaling on one detector's extracted spectra, from the Stage 4 spectra.

usage: read_noise_scaling.py PLANET DET   (the planet folder in data/inhouse_reductions; nrs1 or nrs2)
Eureka! 1.4 multiplies the read-noise variance by the integration time once, where a variance needs its square
(S3_data_reduction/bright2flux.py, rate2count), so the term it carries is 1/t of the true one, t in seconds.
Per column, in electrons: F the median flux, P the median pipeline error, M the point-to-point scatter
(1.4826 MAD of first differences over sqrt 2). The term the pipeline carries beside the photon noise is taken
as P^2 - F, and the corrected error as sqrt(P^2 + (t - 1)(P^2 - F)). The cadence stands for t; the true
integration time is about one frame shorter, so the correction printed is an upper limit. Estimates only: the
spectra do not hold the variance itself, and P^2 - F also holds the background's noise.
"""

import glob
import pathlib
import sys

import numpy as np
import xarray as xr

REDUCTIONS = pathlib.Path(__file__).resolve().parents[3] / "data/inhouse_reductions"
BANDS_UM = ((2.9, 3.2), (3.4, 3.7), (3.9, 4.2), (4.4, 4.7), (4.9, 5.15))
MIN_COLUMNS = 5

planet, det = sys.argv[1], sys.argv[2]
(path,) = glob.glob(str(REDUCTIONS / planet / det / "Stage4_sci" / "*" / "*" / "*_SpecData.h5"))
spec = xr.open_dataset(path, engine="h5netcdf")
masked = spec.optmask.values.astype(bool)
flux = np.where(masked, np.nan, spec.optspec.values.astype(np.float64))
error = np.where(masked, np.nan, spec.opterr.values.astype(np.float64))
wave = spec.wave_1d.values.astype(np.float64)
cadence = float(np.median(np.diff(spec.time.values))) * 86400.0
used = np.all(masked, axis=0) == 0
flux, error, wave = flux[:, used], error[:, used], wave[used]
f = np.nanmedian(flux, axis=0)
p = np.nanmedian(error, axis=0)
diff = np.diff(flux, axis=0)
m = 1.4826 * np.nanmedian(np.abs(diff - np.nanmedian(diff, axis=0)), axis=0) / np.sqrt(2.0)
print(f"{planet} {det}: cadence {cadence:.2f} s, flux units {spec.optspec.attrs.get('flux_units')}")
for lo, hi in BANDS_UM:
    k = (wave >= lo) & (wave < hi) & (f > 0)
    if k.sum() < MIN_COLUMNS:
        continue
    carried = np.median(p[k] ** 2 - f[k])
    missing = np.median(m[k] ** 2 - p[k] ** 2)
    corrected = np.sqrt(np.median(p[k] ** 2) + (cadence - 1.0) * carried)
    print(
        f"  {lo}-{hi} um, {k.sum()} columns: flux {np.median(f[k]):.0f} e, pipeline error {np.median(p[k]):.0f} e, "
        f"scatter {np.median(m[k]):.0f} e (ratio {np.median(m[k] / p[k]):.2f}); carried term {carried:.0f} e^2, "
        f"corrected error {corrected:.0f} e (+{100 * (corrected / np.median(p[k]) - 1):.1f} %), "
        f"{100 * (cadence - 1.0) * carried / missing:.0f} % of the missing variance"
    )
