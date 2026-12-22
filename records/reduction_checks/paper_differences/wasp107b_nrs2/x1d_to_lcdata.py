"""Write the MAST x1dints binned light curves (x1d_lc.py npz) as an LCData-like file that boot.py reads: the
production Stage 4 file of the detector with data/err/mask replaced, 5-sigma outliers masked (time, LD, centroids kept from production).
usage: x1d_to_lcdata.py PLANET DET NPZ PROD_LCDATA OUT"""
import os
import sys

import numpy as np
import xarray as xr

planet, det, npz, prod, out = sys.argv[1:6]
z = np.load(npz)
d = xr.open_dataset(prod).load()
assert d.data.shape == z["flux"].shape, (d.data.shape, z["flux"].shape)
assert np.allclose(d.time.values, z["t"], rtol=0, atol=1e-7)
assert np.allclose(d.wave_low.values, z["edges"][:, 0], atol=1e-5)
bad = np.logical_not(np.isfinite(z["flux"]) & np.isfinite(z["err"]))
# 5-sigma outliers against an 11-integration running median, per channel (as Eureka! Stage 4 clips ours)
from scipy.ndimage import median_filter

f = np.where(bad, np.nanmedian(z["flux"], axis=1, keepdims=True), z["flux"])
r = f - median_filter(f, size=(1, 11), mode="nearest")
mad = 1.4826 * np.median(np.abs(r - np.median(r, axis=1, keepdims=True)), axis=1, keepdims=True)
bad = bad | (np.abs(r) > 5 * mad)
d["data"].values[:] = np.where(bad, 1.0, z["flux"])
d["err"].values[:] = np.where(bad, 1.0, z["err"])
d["mask"].values[:] = bad
d.to_netcdf(out + ".tmp", engine="h5netcdf")
os.replace(out + ".tmp", out)
print("written", out, "masked fraction", bad.mean())
