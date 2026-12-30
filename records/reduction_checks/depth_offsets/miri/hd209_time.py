"""HD 209458b: compare the netCDF time axis (times + t0) with our LCData time axis, integration by integration."""
import numpy as np, xarray as xr
from lsqlib import load, PAPER
nc = xr.open_dataset(PAPER + "/records/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant/transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc")
L = load("HD209458b_MIRI_LRS"); t = L["d"].time.values
th = nc.times.values + float(nc.t0.values[0])
print("t0 coord", repr(float(nc.t0.values[0])), "n ours", len(t), "n theirs", len(th))
d = (th - t[2000:2000 + len(th)]) * 86400
print(f"theirs - ours (s): mean {d.mean():.3f} std {d.std():.3f} min {d.min():.3f} max {d.max():.3f}")
