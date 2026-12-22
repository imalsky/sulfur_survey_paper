"""Model-light test for a level step at the TOI-1130b exposure boundaries: divide the white flux by the best transit (our fit orbit),
then fit y = a + b (t - tg) + s H(t >= tg) in a window of N integrations each side. Compare s at the boundaries with s at pseudo-boundaries
placed inside exposures (spacing 100 integrations, so same noise)."""
import numpy as np, h5py, batman
from astropy.io import fits
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
D = P + 'records/reduction_checks/ephem_check/TOI-1130b_3385_o002/'
PER, A, INC, RP0, T0 = 4.078668, 14.260827, 87.80976, 0.0481, 60542.5629
def transit(t):
    p = batman.TransitParams(); p.t0 = T0; p.per = PER; p.rp = RP0; p.a = A; p.inc = INC; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.12, 0.15]
    return batman.TransitModel(p, np.ascontiguousarray(t, dtype='<f8')).light_curve(p)
def stage3(det):
    f = P + f'data/inhouse_reductions/TOI-1130b/{det}/Stage3/S3_2026-12-16_toi1130b_{det}_run1/ap4_bg8/S3_toi1130b_{det}_ap4_bg8_SpecData.h5'
    h = h5py.File(f); t = h['time'][:].astype('<f8'); o = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
    return t, o.sum(1).filled(np.nan).astype('<f8')
def x1d():
    T, F = [], []
    for n in ('04102', '04103', '04104'):
        d = fits.open(D + f'jw03385002001_{n}_00001-seg001_nrs1_x1dints.fits')['EXTRACT1D'].data
        for r in d:
            w, f = r['WAVELENGTH'], r['FLUX']; m = (w > 2.86) & (w < 3.72) & np.isfinite(f) & (np.abs(f) < 1.0)
            F.append(np.sum(f[m])); T.append(r['TDB-MID'])
    return np.array(T, dtype='<f8'), np.array(F, dtype='<f8')
def step(t, y, g, N):
    sl = slice(g - N, g + N)
    tt = t[sl] - t[g]; X = np.column_stack([np.ones(2 * N), tt, (np.arange(2 * N) >= N).astype(float)])
    c, *_ = np.linalg.lstsq(X, y[sl], rcond=None); r = y[sl] - X @ c
    e = np.sqrt(np.linalg.inv(X.T @ X)[2, 2] * np.sum(r ** 2) / (2 * N - 3))
    return c[2], e
for name, (t, y) in (('x1dints NRS1', x1d()), ('Stage3 nrs1', stage3('nrs1')), ('Stage3 nrs2', stage3('nrs2'))):
    ok = np.isfinite(y); t, y = t[ok], y[ok]; y = y / np.median(y); y = y / transit(t)
    dt = np.diff(t); gaps = list(np.where(dt > 3 * np.median(dt))[0] + 1)
    for N in (50, 100, 200):
        bs = [step(t, y, g, N) for g in gaps]
        # pseudo-boundaries: positions at least N+5 from any gap/edge
        pos = [g for g in range(N + 5, len(t) - N - 5, 25) if all(abs(g - q) > N + 5 for q in gaps)]
        ps = np.array([step(t, y, g, N)[0] for g in pos])
        print(f'{name} N={N}: boundary steps ' + ', '.join(f'{1e6*s:+.0f}+-{1e6*e:.0f}' for s, e in bs) + f' ppm | pseudo-boundary steps: rms {1e6*ps.std():.0f}, max |s| {1e6*np.abs(ps).max():.0f} ppm over {len(ps)} positions (overlapping)')
