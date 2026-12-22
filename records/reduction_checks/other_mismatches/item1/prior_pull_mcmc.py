"""Item 1, posterior version: emcee of the spectroscopic fit (rp, u1, u2, c0, c1, scatter_mult), priors as in the
record's S5_fit_par_nrs*.epf, with and without the rp prior N(0.09,0.01). Usage: script TAG DET START STEP"""
import sys, json
import numpy as np, h5py, batman, emcee
BASE = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/tres4b_lc/light_curves_and_models/eureka/'
PER, T0, INC, A = 3.55392889, 0.212876447295, 82.569502, 5.937535
tag, det, start, step = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
NW, NS, NB = 40, 4000, 1500
h = h5py.File(BASE + f'Eureka_{tag}_lightcurves.h5')
tall = h[f'{det}_time'][:]
wav = h[f'{det}_wavelengths(micron)'][:]
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = T0, PER, 0.1, A, INC, 0., 90.
p.limb_dark, p.u = 'quadratic', [0.1, 0.1]
def lc(rp, u1, u2):
    p.rp = rp; p.u = [u1, u2]; return M.light_curve(p)
def invert(tmod):
    from scipy.optimize import least_squares
    return least_squares(lambda x: lc(*x) - tmod, [0.1, 0.1, 0.1], xtol=1e-14, ftol=1e-14, gtol=1e-14).x
out = []
for i in range(start, len(wav), step):
    fullall = h[f'{det}_full_models'][i]
    ok = np.isfinite(tall) & (fullall != 0)   # points the published fit dropped have model 0
    t = tall[ok]; tm = t - t.mean(); M = batman.TransitModel(p, t)
    y = h[f'{det}_light_curves'][i][ok]; e = h[f'{det}_light_curves_err'][i][ok]
    xi = invert(h[f'{det}_transit_models'][i][ok])
    pol = h[f'{det}_polynom_models'][i][ok]; c = np.polyfit(tm, pol, 1)
    full = fullall[ok]; s0 = np.sqrt(np.mean(((y - full) / e) ** 2))
    def lnp(x, prior):
        rp, u1, u2, c0, c1, sm = x
        if not (0 < u1 < 1 and 0 < u2 < 1 and 0 < rp < 0.5 and sm > 0): return -np.inf
        m = lc(rp, u1, u2) * (c0 + c1 * tm)
        sig = e * sm
        v = -0.5 * np.sum(((y - m) / sig) ** 2) - np.sum(np.log(sig))
        v += -0.5 * ((c0 - 1) / 0.05) ** 2 - 0.5 * (c1 / 0.01) ** 2 - 0.5 * ((sm - 1.1) / 1.0) ** 2
        if prior: v += -0.5 * ((rp - 0.09) / 0.01) ** 2
        return v
    rec = dict(tag=tag, det=det, i=i, wav=float(wav[i]), rp_pub=float(xi[0]), u1_pub=float(xi[1]), u2_pub=float(xi[2]), s0=float(s0))
    for prior in (True, False):
        rng = np.random.default_rng(1000 + i)
        x0 = np.array([xi[0], max(xi[1], .05), max(xi[2], .05), c[1], c[0], s0])
        p0 = x0 + np.array([2e-4, .02, .02, 2e-4, 5e-5, .01]) * rng.standard_normal((NW, 6))
        p0[:, 1:3] = np.clip(p0[:, 1:3], 0.02, 0.98)
        sam = emcee.EnsembleSampler(NW, 6, lnp, args=(prior,))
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
        rec[f'u1_{k}'] = float(np.median(ch[:, 1])); rec[f'u2_{k}'] = float(np.median(ch[:, 2]))
        try: rec[f'tau_{k}'] = float(np.max(sam.get_autocorr_time(tol=0)))
        except Exception: rec[f'tau_{k}'] = -1
    rec['dppm_rw_minus_flat'] = (rec['dep_rw'] - rec['dep_flat']) * 1e6
    rec['dppm_prior_minus_flat'] = (rec['dep_prior'] - rec['dep_flat']) * 1e6
    rec['dppm_pub_minus_prior'] = (xi[0] ** 2 - rec['dep_prior']) * 1e6
    rec['err_ppm'] = rec['dep_flat_sd'] * 1e6
    out.append(rec); print(json.dumps(rec), flush=True)
