"""Which detector columns Eureka!'s Stage 4 column test masks at several thresholds, on one Stage 3 file.

usage: column_test_thresholds.py SPECDATA WAVE_MIN WAVE_MAX BOX WATCH_COLUMN...
Runs eureka's own get_outliers (the test behind mad_sigma and mad_box_width).
"""

import sys
import types

import numpy as np
import xarray as xr
from eureka.S4_generate_lightcurves.outliers import get_outliers

spec_file, wave_min, wave_max, box = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
watch = [int(c) for c in sys.argv[5:]]
spec = xr.open_dataset(spec_file, engine="h5netcdf")
for sigma in (15, 10, 7, 5, 4, 3):
    meta = types.SimpleNamespace(
        wave_min=wave_min,
        wave_max=wave_max,
        mad_sigma=sigma,
        mad_box_width=box,
        maxiters=5,
        inst="nirspec",
        sum_reads=False,
    )
    outliers, _ = get_outliers(meta, spec)
    outliers = np.asarray(outliers, int)
    hit = [c for c in watch if c in outliers]
    print(
        f"mad_sigma {sigma:2d} box {box}: {outliers.size:3d} columns masked of {spec.sizes['x']}; "
        f"watched columns masked: {hit}"
    )
