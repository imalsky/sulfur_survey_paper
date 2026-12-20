"""Per detector row 6.55-7.30 um of our Stage 4 spectra (integrations 10000 on): point-to-point rms, masked count, sky. Shows rows 351-353 masked (static-flag column rule, S4 mask_columns)."""

import xarray as xr, numpy as np

p = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD209458b_MIRI_LRS/mirimage/Stage4_pub/S4_2026-12-18_hd209458b_miri_lrs_mirimage_run1/ap5_bg11/S4_hd209458b_miri_lrs_mirimage_ap5_bg11_SpecData.h5"
ds = xr.open_dataset(p)
w = ds.wave_1d.values
x = ds.x.values
sel = np.flatnonzero((w > 6.55) & (w < 7.30))
f = ds.optspec.values[10000:, sel].astype(float)
m = ds.optmask.values[10000:, sel]
sky = ds.skylev.values[10000:, sel].astype(float)
f = np.where(m, np.nan, f)
for j, i in enumerate(sel):
    fj = f[:, j]
    med = np.nanmedian(fj)
    d = np.diff(fj) / med / np.sqrt(2)  # point-to-point scatter
    b = np.nanmean(fj[: (len(fj) // 500) * 500].reshape(-1, 500), 1) / med
    print(
        f"row {x[i]} {w[i]:.3f} um  ptp rms {np.nanstd(d) * 1e6:7.0f} ppm  masked {m[:, j].sum():5d}  binned500 rms {np.nanstd(b) * 1e6:6.0f}  sky/flux {np.nanmedian(sky[:, j]) / med:.4f}  sky rms/flux {np.nanstd(sky[:, j]) / med * 1e6:6.0f} ppm  photon {np.nanmedian(ds.opterr.values[10000:, i]) / med * 1e6:6.0f}"
    )
