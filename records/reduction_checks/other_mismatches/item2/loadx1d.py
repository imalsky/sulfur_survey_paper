import numpy as np
from astropy.io import fits
D = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/ephem_check/TOI-1130b_3385_o002/'
out = {}
for n in ('04102', '04103', '04104'):
    f = D + f'jw03385002001_{n}_00001-seg001_nrs1_x1dints.fits'
    h = fits.open(f)
    print(n, [x.name for x in h][:8], len(h))
    hd = h[0].header
    print(' ', hd.get('EXPSTART'), hd.get('EXPEND'), hd.get('NINTS'), hd.get('NGROUPS'), hd.get('INTSTART'), hd.get('INTEND'), hd.get('EXP_TYPE'), hd.get('PATT_NUM'), hd.get('EXPOSURE'))
    ex = [x for x in h if x.name == 'EXTRACT1D']
    print('  n extract1d', len(ex), ex[0].data.columns.names if ex else None)
    out[n] = h
