import xarray as xr
nc=xr.open_dataset("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant/transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc")
print(nc); print(nc.attrs)
