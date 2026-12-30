"""Item 1, WASP-15b record (Kirk et al. 2025, Eureka_r1 R100 light curves): posterior of rp with and without N(0.09,0.01).
u1 fixed at the generated value (recovered from the saved model), u2 free U(0,1) on NRS1, fixed on NRS2; orbit fixed.
Usage: script DET START STEP"""
import sys, json
import numpy as np, h5py, batman, emcee
from scipy.optimize import least_squares
B = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_14779026/light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5'
PER = 3.75209970
det, start, step = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
NW, NS, NB = 40, 4000, 1500
h = h5py.File(B)
tall = h[f'{det}_time'][:]
wav = h[f'{det}_wavelengths(micron)'][:]
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 60336.17, PER, 0.1, 7.5, 86., 0., 90.
p.limb_dark, p.u = 'quadratic', [0.1, 0.1]
def lc(rp, u1, u2, t0=None, a=None, inc=None):
    p.rp = rp; p.u = [u1, u2]
    if t0 is not None: p.t0, p.a, p.inc = t0, a, inc
    return M.light_curve(p)
def invert(tmod):
    w = tmod < 1; tc = t[w].mean() - 60336.0
    best = None
    for a0 in (6., 7.5):
        for b in (0.3, 0.6):
            r = least_squares(lambda x: lc(x[0], x[1], x[2], 60336.0 + x[3], x[4], x[5]) - tmod,
                              [.095, .3, .2, tc, a0, np.degrees(np.arccos(b / a0))],
                              x_scale=[.01, .1, .1, .001, .5, 1.], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
            if best is None or r.cost < best.cost: best = r
    return best.x, np.abs(best.fun).max()
orb = None
free_u2 = (det == 'NRS1')
for i in range(start, len(wav), step):
    fullall = h[f'{det}_full_models'][i]
    ok = np.isfinite(tall) & (fullall != 0)   # points the published fit dropped have model 0
    t = tall[ok]; tm = t - t.mean(); M = batman.TransitModel(p, t)
    y = h[f'{det}_light_curves'][i][ok]; e = h[f'{det}_light_curves_err'][i][ok]
    xi, res = invert(h[f'{det}_transit_models'][i][ok])
    orb = (60336.0 + xi[3], xi[4], xi[5])
    pol = h[f'{det}_polynom_models'][i][ok]; c = np.polyfit(tm, pol, 1)
    full = fullall[ok]; s0 = np.sqrt(np.mean(((y - full) / e) ** 2))
    u1f, u2f = xi[1], xi[2]
    def lnp(x, prior):
        rp, u2, c0, c1, sm = x
        if not (0 < u2 < 1 and 0 < rp < 0.5 and sm > 0): return -np.inf
        if not free_u2: u2 = u2f
        m = lc(rp, u1f, u2, *orb) * (c0 + c1 * tm)
        sig = e * sm
        v = -0.5 * np.sum(((y - m) / sig) ** 2) - np.sum(np.log(sig))
        v += -0.5 * ((c0 - 1) / 0.05) ** 2 - 0.5 * (c1 / 0.01) ** 2 - 0.5 * ((sm - 1.1) / 1.0) ** 2
        if prior: v += -0.5 * ((rp - 0.09) / 0.01) ** 2
        return v
    rec = dict(det=det, i=i, wav=float(wav[i]), rp_pub=float(xi[0]), u1_pub=float(xi[1]), u2_pub=float(xi[2]), inv_res=float(res),
               t0=float(orb[0]), a=float(orb[1]), inc=float(orb[2]), s0=float(s0))
    for prior in (True, False):
        rng = np.random.default_rng(2000 + i)
        x0 = np.array([xi[0], max(xi[2], .05), c[1], c[0], s0])
        if free_u2:
            p0 = x0 + np.array([2e-4, .02, 2e-4, 5e-5, .01]) * rng.standard_normal((NW, 5))
        else:  # u2 fixed: its slot is a dummy dimension with a flat U(0,1) prior, never used
            p0 = x0 + np.array([2e-4, .02, 2e-4, 5e-5, .01]) * rng.standard_normal((NW, 5))
        p0[:, 1] = np.clip(p0[:, 1], 0.02, 0.98)
        sam = emcee.EnsembleSampler(NW, 5, lnp, args=(prior,))
        sam.run_mcmc(p0, NS, progress=False)
        ch = sam.get_chain(discard=NB, flat=True)
        k = 'prior' if prior else 'flat'
        rp = ch[:, 0]
        rec[f'rp_{k}'] = float(np.median(rp)); rec[f'rp_{k}_sd'] = float(np.std(rp))
        rec[f'dep_{k}'] = float(np.median(rp ** 2)); rec[f'dep_{k}_sd'] = float(np.std(rp ** 2))
        if not prior:
            wgt = np.exp(-0.5 * ((rp - 0.09) / 0.01) ** 2); o = np.argsort(rp ** 2); cw = np.cumsum(wgt[o]) / wgt.sum()
            rec['dep_rw'] = float((rp ** 2)[o][np.searchsorted(cw, 0.5)])   # flat chain reweighted by the prior
            rec['dep_flat_sd_mean'] = float(np.std(rp ** 2) / np.sqrt(len(rp) / 80))
        rec[f'u2_{k}'] = float(np.median(ch[:, 1]))
        try: rec[f'tau_{k}'] = float(np.max(sam.get_autocorr_time(tol=0)))
        except Exception: rec[f'tau_{k}'] = -1
    rec['dppm_rw_minus_flat'] = (rec['dep_rw'] - rec['dep_flat']) * 1e6
    rec['dppm_prior_minus_flat'] = (rec['dep_prior'] - rec['dep_flat']) * 1e6
    rec['dppm_pub_minus_prior'] = (xi[0] ** 2 - rec['dep_prior']) * 1e6
    rec['err_ppm'] = rec['dep_flat_sd'] * 1e6
    print(json.dumps(rec), flush=True)
