import numpy as np, h5py, batman
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
det='nrs1'
f = P + f'data/inhouse_reductions/TOI-1130b/{det}/Stage3/S3_2026-12-16_toi1130b_{det}_run1/ap4_bg8/S3_toi1130b_{det}_ap4_bg8_SpecData.h5'
h = h5py.File(f); t = h['time'][:]; o = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
y = o.sum(1).filled(np.nan); y/=np.median(y)
print(t[:3], t[-3:], y[:3], np.nanmin(y), np.nanmax(y))
p = batman.TransitParams(); p.t0 = 60542.563; p.per = 4.078668; p.rp = 0.0482; p.a = 14.26; p.inc = 87.81; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.12, 0.15]
m = batman.TransitModel(p, t).light_curve(p); print(m.min(), np.where(m<1)[0][[0,-1]])
