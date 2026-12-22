import glob
import h5py
import numpy as np
h = h5py.File(glob.glob('/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F444W/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5')[0], 'r')
op = h['optspec'][:2000]
w = np.nansum(op, 1)
w = w / np.median(w)
print('production white p2p scatter (first 2000 ints) ppm', np.std(np.diff(w)) / np.sqrt(2) * 1e6)
