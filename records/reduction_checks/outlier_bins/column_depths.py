"""Per detector column: a rough transit depth from the Stage 3 spectra, around one suspect bin."""

import sys
import numpy as np
import xarray as xr

spec_file, lo, hi = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
ds = xr.open_dataset(spec_file, engine="h5netcdf")
flux = np.ma.masked_invalid(ds["optspec"].values)
mask = ds["optmask"].values.astype(bool) if "optmask" in ds else np.zeros(flux.shape, bool)
wave = ds["wave_1d"].values if "wave_1d" in ds else ds["x"].values
print("vars:", [v for v in ds.data_vars][:14], "shape", flux.shape)
white = np.ma.median(flux[:, (wave > 3.0) & (wave < 4.0)], axis=1)
white = white / np.ma.median(white)
# A running median, so single bad integrations do not set the transit threshold.
white = np.array([np.ma.median(white[max(0, i - 50) : i + 51]) for i in range(len(white))])
in_tr = white < 1 - 0.8 * (1 - white.min())
out_tr = white > 1 - 0.1 * (1 - white.min())
print("integrations in transit", int(in_tr.sum()), "out", int(out_tr.sum()))
pad = 4 * (hi - lo)
cols = np.flatnonzero((wave > lo - pad) & (wave < hi + pad))
for c in cols:
    f = np.ma.array(flux[:, c], mask=mask[:, c] | np.logical_not(np.isfinite(flux[:, c].filled(np.nan))))
    depth = 1 - np.ma.median(f[in_tr]) / np.ma.median(f[out_tr])
    resid = f[out_tr] / np.ma.median(f[out_tr]) - 1
    tag = "  <-- in bin" if lo <= wave[c] < hi else ""
    print(
        f"col {c} {wave[c]:.4f} um  depth {depth * 1e6:7.0f} ppm  scatter {np.ma.std(resid) * 1e6:6.0f} ppm  "
        f"masked {int(np.ma.getmaskarray(f).sum()):4d}  flux {np.ma.median(f):8.1f}{tag}"
    )
