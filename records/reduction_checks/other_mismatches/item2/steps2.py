"""Step sizes at the TOI-1130b exposure boundaries on our Stage 3 white flux vs baseline order, plus exposure-start ramp, centroid and sky."""
import numpy as np, h5py, batman
from scipy.optimize import least_squares
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
PER, A, INC, RP0 = 4.078668, 14.260827, 87.80976, 0.04816
for det in ('nrs1', 'nrs2'):
    f = P + f'data/inhouse_reductions/TOI-1130b/{det}/Stage3/S3_2026-12-16_toi1130b_{det}_run1/ap4_bg8/S3_toi1130b_{det}_ap4_bg8_SpecData.h5'
    h = h5py.File(f); t = h['time'][:]; o = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
    y = o.sum(1).filled(np.nan); cy = h['centroid_y'][:]; sky = np.nanmedian(h['skylev'][:], axis=1)
    t = t.astype('<f8'); y = y.astype('<f8'); cy = cy.astype('<f8'); sky = sky.astype('<f8')
    ok = np.isfinite(t) & np.isfinite(y); print(det, 'n ok', ok.sum(), 'of', len(t))
    idx = np.where(ok)[0]; t, y, cy, sky = t[ok], y[ok] / np.median(y[ok]), cy[ok], sky[ok]
    dt = np.diff(t); gaps = np.where(dt > 3 * np.median(dt))[0] + 1; tb = t[gaps]
    print('  gap lengths (s):', np.round(dt[gaps - 1] * 86400, 1), 'cadence', np.median(dt) * 86400)
    tm = (t - t.mean()) / (t.max() - t.min())
    p = batman.TransitParams(); p.t0 = 60542.563; p.per = PER; p.rp = RP0; p.a = A; p.inc = INC; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.12, 0.15]
    M = batman.TransitModel(p, t)
    for order in (1, 2, 3):
        for steps in (False, True):
            def lin(x):
                p.t0, p.rp = x[0], x[1]; m = M.light_curve(p)
                cols = [m * tm ** k for k in range(order + 1)] + ([m * (t >= b) for b in tb] if steps else [])
                X = np.column_stack(cols); c, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ c, c, X
            r = least_squares(lambda x: lin(x)[0], [60542.563, RP0], x_scale=[1e-3, 1e-3], bounds=([60542.50, 0.02], [60542.63, 0.08]))
            res, c, X = lin(r.x); s2 = np.sum(res ** 2) / (len(y) - X.shape[1] - 2); e = np.sqrt(np.diag(np.linalg.inv(X.T @ X) * s2))
            if steps:
                print(f'  order {order}: steps {[f"{1e6*c[order+1+k]:+.0f}+-{1e6*e[order+1+k]:.0f}" for k in range(len(gaps))]} ppm, rp {r.x[1]:.5f}, rms {np.sqrt(s2)*1e6:.0f}')
            else:
                print(f'  order {order}: no steps rp {r.x[1]:.5f}, rms {np.sqrt(s2)*1e6:.0f}')
                res0 = res
    # exposure-start ramp: mean residual (no-step order-2 fit) in the first 5/20/60 integrations after each gap and the last 20 before
    for k, g in enumerate(gaps):
        print(f'  boundary {k+1}: mean resid (order 2 steps-free fit) before [-60:-20], [-20:0]; after [0:5],[5:20],[20:60] (ppm):',
              [f'{1e6*np.mean(res0[a:b]):+.0f}' for a, b in ((g-60, g-20), (g-20, g), (g, g+5), (g+5, g+20), (g+20, g+60))],
              f'(err/point-ish {1e6*np.std(res0)/np.sqrt(20):.0f} for 20 pts)')
        print(f'     centroid_y before/after (px): {np.mean(cy[g-30:g]):.4f}/{np.mean(cy[g:g+30]):.4f}; sky level before/after: {np.mean(sky[g-30:g]):.4f}/{np.mean(sky[g:g+30]):.4f}; rms cy {np.std(cy[g-30:g]):.4f}')
