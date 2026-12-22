"""HD 209458b F444W, one channel of one Stage 4 pub-grid LCData, sampled with dynesty 3.2.0 (static, nlive 1024,
bound multi, sample auto, dlogz 0.1, seed 1), as item4 t6_recipes.py recipe A, with options.

Model: batman quadratic (Kipping q1 q2 U[0,1] when LD free, else the LCData exotic-ld_quad held) * baseline
* (1 + A exp(-(t - t_first)/tau) if ramp), per-point sigma = err * scatter_mult (free, U[0.5, 3]).
Xue et al. 2024 orbit (t0 59889.72649, a/R* 8.84, i 86.74) and trim (first 990 integrations), fitlib.Fitter.
Baseline: polynomial in (t - mean t) of order POLY (1 = Xue's stated c0 + c1 t).

LD u01 / u11: quadratic u1 u2 free directly, uniform on [0, 1] / [-1, 1] each (not Kipping).
usage: fit_recipe2.py LABEL LCDATA CH LD(free|fixed|u01|u11) POLY RAMP(0|1) OUTJSONL
"""
import json
import sys
import time

import dynesty
import numpy as np
import xarray as xr
from dynesty.utils import resample_equal

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl  # noqa: E402

label, path, ch, ld, poly, ramp, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), sys.argv[6] == "1", sys.argv[7]


def load(p):
    d = xr.open_dataset(p)
    flux, err = d.data.values.copy(), d.err.values.copy()
    flux[d.mask.values] = np.nan
    err[d.mask.values] = np.nan
    o = {"t": d.time.values.copy(), "flux": flux, "err": err, "wave_low": d.wave_low.values.copy(),
         "wave_hi": d.wave_hi.values.copy(), "ld_quad": d["exotic-ld_quad"].values.copy()}
    d.close()
    return o


lc = load(path)
f = fl.Fitter(lc, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP)
tm = f.t - f.t.mean()
dt = f.t - f.t[0]
names = ["rp"] + [f"c{k}" for k in range(poly + 1)] + ["sm"]
lo = [0.05, 0.99] + [-0.1] * poly + [0.5]
hi = [0.2, 1.01] + [0.1] * poly + [3.0]
if ld == "free":
    names += ["q1", "q2"]; lo += [0, 0]; hi += [1, 1]
elif ld == "u01":
    names += ["u1", "u2"]; lo += [0, 0]; hi += [1, 1]
elif ld == "u11":
    names += ["u1", "u2"]; lo += [-1, -1]; hi += [1, 1]
if ramp:
    names += ["A", "tau"]; lo += [-0.02, 1e-3]; hi += [0.02, 0.1]
lo, hi = np.array(lo), np.array(hi)
nd = len(names)
ix = {n: i for i, n in enumerate(names)}


def ptform(u):
    return lo + u * (hi - lo)


def loglike(p):
    f.p.rp = p[0]
    f.p.u = list(fl.q_to_u(p[ix["q1"]], p[ix["q2"]])) if ld == "free" else ([p[ix["u1"]], p[ix["u2"]]] if ld in ("u01", "u11") else list(f.u))
    base = sum(p[ix[f"c{k}"]] * tm**k for k in range(poly + 1))
    if ramp:
        base = base * (1 + p[ix["A"]] * np.exp(-dt / p[ix["tau"]]))
    s = f.e * p[ix["sm"]]
    r = (f.f - f.m.light_curve(f.p) * base) / s
    return -0.5 * np.sum(r**2) - np.sum(np.log(s))


rng = np.random.default_rng(1)
t0 = time.time()
s = dynesty.NestedSampler(loglike, ptform, nd, nlive=1024, bound="multi", sample="auto", rstate=rng)
s.run_nested(dlogz=0.1, print_progress=False)
r = s.results
w = np.exp(r.logwt - r.logz[-1])
smp = resample_equal(r.samples, w / w.sum(), rstate=rng)
dep = smp[:, 0] ** 2
p16, p50, p84 = np.percentile(dep, [16, 50, 84])
best = r.samples[np.argmax(r.logl)]
res = {"label": label, "ch": ch, "ld": ld, "poly": poly, "ramp": int(ramp), "n": int(len(f.f)),
       "wave": float(0.5 * (lc["wave_low"][ch] + lc["wave_hi"][ch])), "sec": round(time.time() - t0),
       "logz": float(r.logz[-1]), "logz_err": float(r.logzerr[-1]), "maxlogl": float(np.max(r.logl)),
       "depth_ppm": p50 * 1e6, "e_ppm": 0.5 * (p84 - p16) * 1e6, "e_std_ppm": float(np.std(dep) * 1e6),
       "e_lo": (p50 - p16) * 1e6, "e_hi": (p84 - p50) * 1e6,
       "rp50": float(np.median(smp[:, 0])), "rp_e": float(0.5 * np.diff(np.percentile(smp[:, 0], [16, 84]))[0]),
       "med": {n: float(np.median(smp[:, i])) for i, n in enumerate(names)},
       "best": {n: float(best[i]) for i, n in enumerate(names)}}
with open(out, "a") as fh:
    fh.write(json.dumps(res) + "\n")
print(json.dumps(res), flush=True)
