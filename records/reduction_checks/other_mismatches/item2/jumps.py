"""TOI-1130b 3385/2: level at the exposure boundaries, from our Stage 3 spectra (both detectors) and centroid/width/background."""
import sys, numpy as np, h5py
B = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/TOI-1130b/%s/Stage3/S3_2026-12-16_toi1130b_%s_run1/ap4_bg8/S3_toi1130b_%s_ap4_bg8_SpecData.h5'
import xarray as xr
for det in ('nrs1', 'nrs2'):
    f = B % (det, det, det)
    h = h5py.File(f)
    print(det, list(h.keys()))
    for k in h.keys():
        try: print('  ', k, h[k].shape)
        except Exception: print('  ', k, '?')
    break
