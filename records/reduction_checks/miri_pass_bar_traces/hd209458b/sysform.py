import numpy as np
import xarray as xr

R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant/"
ds = xr.open_dataset(R + "transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc")
t = ds.times.values
ts = t - t[0]
for ch in [0, 9, 16]:
    c0, c1, r0, r1 = [float(ds["systematic_coeff_" + k][ch]) for k in ["c0", "c1", "r0", "r1"]]
    s = ds.sys_models.values[ch]
    for name, m in [
        ("(c0+c1 t)(1+r0 e^-r1ts)", (c0 + c1 * t) * (1 + r0 * np.exp(-r1 * ts))),
        ("c0+c1t + r0 e^-r1ts", c0 + c1 * t + r0 * np.exp(-r1 * ts)),
        ("(c0+c1 t)(1-r0 e^-r1ts)", (c0 + c1 * t) * (1 - r0 * np.exp(-r1 * ts))),
    ]:
        print(ch, name, np.nanmax(np.abs(m - s)))
    lc = ds.light_curves.values[ch]
    om = ds.opt_models.values[ch]
    r = ds.residuals.values[ch]
    tm = ds.time_mask.values[ch]
    print(
        " lc mean",
        np.nanmean(lc),
        "opt/sys range",
        np.nanmin(om / s),
        np.nanmax(om / s),
        " resid=lc-om?",
        np.nanmax(np.abs(r - (lc - om))),
        "resid/lc-om/sys?",
        np.nanmax(np.abs(r - (lc / s - om / s))),
        "resid std ppm",
        r[tm].std() * 1e6,
        "masked idx",
        np.flatnonzero(np.logical_not(tm))[:10],
    )
