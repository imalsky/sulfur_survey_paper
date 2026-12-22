"""Item 1: pull of the N(0.09, 0.01) radius prior on TrES-4b spectroscopic fits (Meech et al. 2025 record).
Uses the record's saved light curves (Eureka R100/R400, with published polynomial and transit models).
Step A: invert the saved noise-free transit model to (rp, u1, u2) with the fixed orbit of S5_fit_par_nrs1.epf.
Step B: refit the data with MAP, with and without the prior."""
import sys, json
import numpy as np, h5py, batman
from scipy.optimize import minimize, least_squares

BASE = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/tres4b_lc/light_curves_and_models/eureka/'
PER, T0, INC, A = 3.55392889, 0.212876447295, 82.569502, 5.937535

def model(t, rp, u1, u2):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = T0, PER, rp, A, INC, 0., 90.
    p.limb_dark, p.u = 'quadratic', [u1, u2]
    return batman.TransitModel(p, t).light_curve(p)

def invert(t, tm):
    f = lambda x: model(t, *x) - tm
    r = least_squares(f, [0.1, 0.1, 0.1], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    return r.x, np.max(np.abs(r.fun))

def fit(t, y, e, s, prior, x0):
    tm = t - t.mean()
    def nlp(x):
        rp, u1, u2, c0, c1 = x
        if not (0 < u1 < 1 and 0 < u2 < 1 and 0 < rp < 0.5): return 1e30
        m = model(t, rp, u1, u2) * (c0 + c1 * tm)
        v = 0.5 * np.sum(((y - m) / (e * s)) ** 2)
        if prior: v += 0.5 * ((rp - 0.09) / 0.01) ** 2
        v += 0.5 * ((c0 - 1) / 0.05) ** 2 + 0.5 * (c1 / 0.01) ** 2
        return v
    best = None
    for st in (x0, x0 * np.array([1.0, 0.5, 1.5, 1, 1])):
        r = minimize(nlp, st, method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-9, maxiter=20000, maxfev=20000))
        r = minimize(nlp, r.x, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-10, maxiter=20000, maxfev=20000))
        if best is None or r.fun < best.fun: best = r
    return best.x

out = []
for tag in ('R100', 'R400'):
    h = h5py.File(BASE + f'Eureka_{tag}_lightcurves.h5')
    for det in ('NRS1', 'NRS2'):
        t = h[f'{det}_time'][:]
        wav = h[f'{det}_wavelengths(micron)'][:]
        n = len(wav)
        idx = range(n) if tag == 'R100' else range(0, n, 4)
        for i in idx:
            y = h[f'{det}_light_curves'][i]; e = h[f'{det}_light_curves_err'][i]
            tmod = h[f'{det}_transit_models'][i]; pol = h[f'{det}_polynom_models'][i]
            full = h[f'{det}_full_models'][i]
            xi, dmax = invert(t, tmod)
            c = np.polyfit(t - t.mean(), pol, 1)
            res = (y - full) / e
            s = np.sqrt(np.mean(res ** 2))
            x0 = np.array([xi[0], xi[1], xi[2], c[1], c[0]])
            xp = fit(t, y, e, s, True, x0)
            xf = fit(t, y, e, s, False, x0)
            d = lambda x: x[0] ** 2
            rec = dict(tag=tag, det=det, i=int(i), wav=float(wav[i]), rp_pub=xi[0], u1_pub=xi[1], u2_pub=xi[2], inv_maxres=dmax,
                       s=s, rp_prior=xp[0], rp_flat=xf[0], u1_prior=xp[1], u1_flat=xf[1], u2_prior=xp[2], u2_flat=xf[2],
                       dppm_prior_minus_flat=(d(xp) - d(xf)) * 1e6, dppm_pub_minus_prior=(d(xi) - d(xp)) * 1e6,
                       dppm_pub_minus_flat=(d(xi) - d(xf)) * 1e6, err_ppm=float(2 * xi[0] * 0 + 0))
            out.append(rec)
            print(json.dumps(rec), flush=True)
json.dump(out, open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/item1/prior_pull.json', 'w'), indent=1)
