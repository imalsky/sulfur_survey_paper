"""Xue et al. 2024's stated spectroscopic fit on one 0.04 um channel of SPARTA's light curves (work/data.pkl).

The pickle's cut arrays (gather_and_filter: bad integrations removed, clean_pixels applied) are put back on the full
7107-integration grid (removed integrations NaN), so fitlib's trim of the first 990 integrations applies by index as
for the Eureka! light curves. Columns with wavelength in [lo, hi) are summed; errors in quadrature. Then as item2's
fit_recipe.py: dynesty static nlive 1024 bound multi, dlogz 0.1, seed 1; batman quadratic, Kipping q1 q2 U[0,1];
c0 + c1 (t - mean t); per-point sigma = err * sm, sm U[0.5, 3]; Xue's SPARTA t0 59889.72646 (Table 1), a/R* 8.84,
i 86.74. Errors: half the 16-84 percentile width of depth = rp^2.

usage: fit_sparta_scaled.py PKL LO_UM HI_UM LABEL OUTJSONL ERR_SCALE
(copy of fit_sparta.py: per-point errors multiplied by ERR_SCALE before the fit)
"""
import json
import pickle
import sys
import time

import dynesty
import numpy as np
from dynesty.utils import resample_equal

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl  # noqa: E402

pkl, lo_um, hi_um, label, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
err_scale = float(sys.argv[6])
with open(pkl, "rb") as fh:
    d = pickle.load(fh)
nfull = len(d["uncut_times"])
assert nfull == 7107, nfull
keep = ~d["bad_rows"]
wave = d["wavelengths"]
cols = (wave >= lo_um) & (wave < hi_um)
flux = np.full(nfull, np.nan)
err = np.full(nfull, np.nan)
flux[keep] = d["data"][:, cols].sum(axis=1)
err[keep] = np.sqrt((d["errors"][:, cols] ** 2).sum(axis=1)) * err_scale
t = np.asarray(d["uncut_times"], float)
if np.nanmedian(t) > 2400000:
    t = t - 2400000.5
lc = {"t": t, "flux": flux[None], "err": err[None], "ld_quad": np.array([[0.1, 0.1]])}
orbit = dict(fl.XUE_ORBIT)
orbit["t0"] = 59889.72646
f = fl.Fitter(lc, 0, orbit=orbit, clips=fl.XUE_CLIP)
tm = f.t - f.t.mean()
names = ["rp", "c0", "c1", "sm", "q1", "q2"]
lo = np.array([0.05, 0.99, -0.1, 0.5, 0.0, 0.0])
hi = np.array([0.2, 1.01, 0.1, 3.0, 1.0, 1.0])


def ptform(u):
    return lo + u * (hi - lo)


def loglike(p):
    f.p.rp = p[0]
    f.p.u = list(fl.q_to_u(p[4], p[5]))
    s = f.e * p[3]
    r = (f.f - f.m.light_curve(f.p) * (p[1] + p[2] * tm)) / s
    return -0.5 * np.sum(r**2) - np.sum(np.log(s))


rng = np.random.default_rng(1)
t0 = time.time()
s = dynesty.NestedSampler(loglike, ptform, len(names), nlive=1024, bound="multi", sample="auto", rstate=rng)
s.run_nested(dlogz=0.1, print_progress=False)
r = s.results
w = np.exp(r.logwt - r.logz[-1])
smp = resample_equal(r.samples, w / w.sum(), rstate=rng)
dep = smp[:, 0] ** 2
p16, p50, p84 = np.percentile(dep, [16, 50, 84])
res = {"err_scale": err_scale, "label": label, "lo": lo_um, "hi": hi_um, "ncol": int(cols.sum()), "n": int(len(f.f)),
       "sec": round(time.time() - t0), "depth_ppm": p50 * 1e6, "e_ppm": 0.5 * (p84 - p16) * 1e6,
       "med": {n: float(np.median(smp[:, i])) for i, n in enumerate(names)},
       "white_err_ppm_per_point": float(np.median(f.e) * 1e6), "resid_rms_ppm": None}
pm = np.median(smp, axis=0)
f.p.rp = pm[0]
f.p.u = list(fl.q_to_u(pm[4], pm[5]))
res["resid_rms_ppm"] = float(np.std(f.f - f.m.light_curve(f.p) * (pm[1] + pm[2] * tm)) * 1e6)
with open(out, "a") as fh:
    fh.write(json.dumps(res) + "\n")
print(json.dumps(res), flush=True)
