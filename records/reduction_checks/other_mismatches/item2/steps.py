"""TOI-1130b 3385/2: do the exposure boundaries carry level steps? Fits a limb-darkened transit (batman, orbit from our production fit,
rp and t0 free) or a box, with a polynomial baseline, with and without steps at the two boundaries, on (a) the MAST x1dints white flux,
(b) our Stage 3 white flux (NRS1, NRS2). Prints step +- error, delta chi2, and the transit's own flux change across each gap."""
import numpy as np, h5py, batman
from astropy.io import fits
from scipy.optimize import least_squares
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
D = P + 'records/reduction_checks/ephem_check/TOI-1130b_3385_o002/'
PER, A, INC, RP0 = 4.078668, 14.260827, 87.80976, 0.04816
def x1d():
    T, F = [], []
    for n in ('04102', '04103', '04104'):
        h = fits.open(D + f'jw03385002001_{n}_00001-seg001_nrs1_x1dints.fits')
        d = h['EXTRACT1D'].data
        for r in d:
            w, f, dq = r['WAVELENGTH'], r['FLUX'], r['DQ']
            m = (w > 2.86) & (w < 3.72) & np.isfinite(f) & (np.abs(f) < 1.0)
            F.append(np.sum(f[m])); T.append(r['MJD-AVG'])
    return np.array(T), np.array(F)
def s3(det):
    f = P + f'data/inhouse_reductions/TOI-1130b/{det}/Stage3/S3_2026-12-16_toi1130b_{det}_run1/ap4_bg8/S3_toi1130b_{det}_ap4_bg8_SpecData.h5'
    h = h5py.File(f); t = h['time'][:]; o = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
    return t, o.sum(1).filled(np.nan)
def run(name, t, y, model='batman', t_off=None):
    t = np.asarray(t, dtype='<f8'); y = np.asarray(y, dtype='<f8'); ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]; y = y / np.median(y)
    dt = np.diff(t); gaps = np.where(dt > 3 * np.median(dt))[0] + 1
    tb = t[gaps]
    tm = t - t.mean()
    p = batman.TransitParams(); p.t0 = 60542.563; p.per = PER; p.rp = RP0; p.a = A; p.inc = INC; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.12, 0.15]
    M = batman.TransitModel(p, t)
    def tr(x):
        p.t0, p.rp = x[0], x[1]
        if model == 'box':
            half = 0.5 * 1.8374 / 24
            return np.where(np.abs(t - x[0]) < half, 1 - x[1] ** 2, 1.0)
        return M.light_curve(p)
    def lin(x, steps):
        m = tr(x)
        cols = [m, m * tm, m * tm ** 2] + ([m * (t >= b) for b in tb] if steps else [])
        X = np.column_stack(cols); c, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ c
        return r, c, X
    res = {}
    for steps in (False, True):
        f = lambda x: lin(x, steps)[0]
        best = None
        for t0 in (60542.555, 60542.563, 60542.570):
            r = least_squares(f, [t0, RP0], x_scale=[1e-3, 1e-3])
            if best is None or r.cost < best.cost: best = r
        r, c, X = lin(best.x, steps)
        s2 = np.sum(r ** 2) / (len(y) - X.shape[1] - 2)
        cov = np.linalg.inv(X.T @ X) * s2
        res[steps] = (best.x, c, np.sqrt(np.diag(cov)), np.sum(r ** 2) / s2)
    x0, c0, e0, chi0 = res[False]; x1, c1, e1, chi1 = res[True]
    tt = tr(x1)
    # transit's own flux change across each gap
    own = [(tt[g] - tt[g - 1]) * 1e6 for g in gaps]
    print(f'{name} [{model}]: n={len(y)}, boundaries at {tb}, t0 {x1[0]:.5f}, rp {x1[1]:.5f}, scatter {np.sqrt(np.sum(((y - lin(x1, True)[2] @ c1)) ** 2) / len(y)) * 1e6:.0f} ppm')
    print('   steps (ppm, +-):', [f'{1e6 * c1[3 + k]:+.0f} +- {1e6 * e1[3 + k]:.0f}' for k in range(len(gaps))],
          f'| delta chi2 (no steps -> steps) {chi0 - chi1:.1f} | transit-model flux change across each gap (ppm): {np.round(own, 0)}')
    return t, y
t, y = x1d(); np.save('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/item2/x1d_white.npy', np.array([t, y]))
for model in ('batman', 'box'):
    run('x1dints NRS1', t, y, model)
for det in ('nrs1', 'nrs2'):
    t, y = s3(det)
    t = t - 0.0  # BMJD_TDB already
    run('Stage3 ' + det, t, y, 'batman')
