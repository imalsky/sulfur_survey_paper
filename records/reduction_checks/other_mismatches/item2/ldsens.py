import numpy as np, h5py, batman
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
def stage3(det):
    f = P + f'data/inhouse_reductions/TOI-1130b/{det}/Stage3/S3_2026-12-16_toi1130b_{det}_run1/ap4_bg8/S3_toi1130b_{det}_ap4_bg8_SpecData.h5'
    h = h5py.File(f); t = h['time'][:].astype('<f8'); o = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
    return t, o.sum(1).filled(np.nan).astype('<f8')
def step(t, y, g, N, skip=0):
    idx = np.r_[g - N:g - skip, g + skip:g + N]
    tt = t[idx] - t[g]; X = np.column_stack([np.ones(len(idx)), tt, (idx >= g).astype(float)])
    c, *_ = np.linalg.lstsq(X, y[idx], rcond=None); r = y[idx] - X @ c
    return c[2], np.sqrt(np.linalg.inv(X.T @ X)[2, 2] * np.sum(r ** 2) / (len(idx) - 3))
for det in ('nrs1', 'nrs2'):
    t, y = stage3(det); y = y / np.median(y)
    for u in ((0.0, 0.0), (0.1, 0.1), (0.3, 0.2), (0.05, 0.3), (0.5, 0.1)):
        p = batman.TransitParams(); p.t0 = 60542.5629; p.per = 4.078668; p.rp = 0.0482; p.a = 14.26; p.inc = 87.81; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = list(u)
        m = batman.TransitModel(p, t).light_curve(p)
        yy = y / m
        out = []
        for N, skip in ((100, 0), (100, 15), (200, 0)):
            out.append(' '.join(f'{1e6*step(t, yy, g, N, skip)[0]:+.0f}' for g in (891, 1782)) + f' (N{N},skip{skip})')
        print(det, 'u', u, ' | '.join(out))
