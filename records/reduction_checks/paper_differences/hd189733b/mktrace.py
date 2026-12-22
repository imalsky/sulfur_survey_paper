import importlib.util
import numpy as np
from astropy.io import fits
spec = importlib.util.spec_from_file_location('ps', '/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/process_bg322.py')
ps = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ps)
with fits.open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal/jw01633004001_04103_00001-seg001_nrcalong_uncal.fits') as h:
    d = np.array(h['SCI'].data[100:140], dtype=float)
    print('ngroups', h[0].header['NGROUPS'], 'nints in file', h['SCI'].data.shape)
r = np.median(d[:, -1] - d[:, 0], axis=0)
yc, co = ps.trace_from(r)
print(co, yc[15], yc[800], yc[1700])
np.save('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/out/trace.npy', yc)
