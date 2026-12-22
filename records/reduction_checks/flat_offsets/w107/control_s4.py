"""Rerun Stage 4 pub light curves (bg_hw 15 and 13) against production's: fractional flux difference per point."""
import glob, sys
import numpy as np, xarray as xr
P = glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_F444W/nrcalong/Stage4_pub/S4_*/ap*/*_LCData.h5")[0]
p = xr.open_dataset(P)
for f in sys.argv[1:]:
    d = xr.open_dataset(f)
    a, b = d.data.values, p.data.values
    fr = np.abs(a - b) / np.abs(b)
    print(f"{f.split('/')[-1]}: shape {a.shape} vs {b.shape}; |frac diff| median {np.nanmedian(fr):.2e}, max {np.nanmax(fr):.2e}; "
          f"mask differs at {int(np.sum(d.mask.values != p.mask.values))} points; wave_low equal {np.allclose(d.wave_low.values, p.wave_low.values)}")
