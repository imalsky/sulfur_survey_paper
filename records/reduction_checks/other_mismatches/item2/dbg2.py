import numpy as np, h5py, batman
from scipy.optimize import least_squares
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
det='nrs1'
f = P + f'data/inhouse_reductions/TOI-1130b/{det}/Stage3/S3_2026-12-16_toi1130b_{det}_run1/ap4_bg8/S3_toi1130b_{det}_ap4_bg8_SpecData.h5'
h = h5py.File(f); t = h['time'][:]; o = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
y = o.sum(1).filled(np.nan); y/=np.median(y)
p = batman.TransitParams(); p.t0 = 60542.563; p.per = 4.078668; p.rp = 0.0482; p.a = 14.26; p.inc = 87.81; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.12, 0.15]
M = batman.TransitModel(p, t)
tm = (t - t.mean()) / (t.max() - t.min())
def lin(x, order=2):
    p.t0, p.rp = x[0], x[1]; m = M.light_curve(p)
    X = np.column_stack([m * tm ** k for k in range(order + 1)]); c, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ c
for x in ([60542.563, 0.0481], [60542.563, 0.03], [60542.563, 0.02], [60542.57,0.0481]):
    print(x, np.sum(lin(x) ** 2))
for t0 in (60542.563, 60542.57):
    p.t0 = t0; m = M.light_curve(p); print(t0, m.min(), np.argmin(m), (m < 1 - 1e-4).sum(), M.t0 if hasattr(M,'t0') else None)
M2 = batman.TransitModel(p, t); m2 = M2.light_curve(p); print('fresh', m2.min(), np.argmin(m2), (m2 < 1 - 1e-4).sum())
print(t.dtype, t[1401], (m2<1-1e-5).sum(), m2[1380:1420:4])
tt = np.linspace(60542.43, 60542.69, 2673); M3 = batman.TransitModel(p, tt); m3 = M3.light_curve(p); print('linspace', (m3 < 1 - 1e-4).sum(), m3.min())
print(np.diff(t)[:3], np.unique(np.round(np.diff(t),6))[:5])
