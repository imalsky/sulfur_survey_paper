"""HD 209458b with the full forward model: does the short-ramp law (its size from WASP-80b and WASP-107b) take the place of the MIRI offset
and of the silicate cloud? Fixed solved columns of the finished run; free radius, haze, silicate cloud, H2O/CO2/SO2 amounts; offsets solved exactly.
refit209.py DRAW (from the vulcan-retrieval root, CPU). Writes evidence/refit209_DRAW.csv."""
import dataclasses, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json
draw = int(sys.argv[1]); run = Path("output/survey/hd209458b_all_nautilus").resolve(); OUT = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/unknowns/evidence")
cfg = config_from_json(run / "config.json"); cfg = dataclasses.replace(cfg, out_dir=OUT, obs_dir=Path("data/survey/hd209b").resolve(), cold_lanes=1); C.export_network(cfg)
from retrieval_framework import hardware  # noqa: E402
hardware.choose_solver()
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402
import vulcan3.chem_funs as cf  # noqa: E402
sp = list(cf.spec_list); post = np.load(run / "nautilus_posterior.npz"); names = [str(n) for n in post["param_names"]]; pipe = P.build_pipeline(cfg)
q = np.load(f"scratch/survey_figures/hd209458b_new/chem_{draw:03d}.npz"); Y0, th0 = q["Y"][0], post["theta"][q["idx"][0]].copy()
o = np.load(run / "observations.npz"); d, s, g = o["depth"] * 1e6, o["sigma"] * 1e6, o["group"].astype(str); w = o["wl"]; L = np.linalg.cholesky(np.linalg.inv(o["correlation"] * np.outer(s, s))).T
z = np.load("/scratch/imalsky/unknowns/bfe/short_law.npz"); mi = g == "MIRI"; law = np.where(mi, np.interp(w, z["wl"] + .125, z["bias_pct"]) / 100 * 14600, 0.0); f4 = (g == "F444W").astype(float); mo = mi.astype(float)
free = ["lnR0", "log10kappa_cloud", "cloud_alpha", "log10X_mie", "log10r_mie"]; gas = ["H2O", "CO2", "SO2"]; ig = [sp.index(k) for k in gas]; it = [names.index(k) for k in free]
lo = np.array([-.22, -7, 0, -11, -3, -2, -2, -3.]); hi = np.array([.18, 1, 12, 0, 1, 2, 2, 3.]); step = np.array([1e-4, .02, .05, .02, .02, .02, .02, .02])
def spectra(X):
    Y = np.repeat(Y0[None], len(X), 0); T = np.repeat(th0[None], len(X), 0); T[:, it] = X[:, :5]
    for j, i in enumerate(ig): Y[:, :, i] *= 10 ** X[:, 5 + j][:, None]
    return np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(Y), jnp.asarray(T)), float) * 1e6
t = time.time(); N = 9; m0 = spectra(np.repeat(np.r_[th0[it], 0, 0, 0][None], N, 0)); t1 = time.time(); spectra(np.repeat(np.r_[th0[it], 0, 0, .1][None], N, 0)); print("compile", t1 - t, "batch of 9", time.time() - t1, flush=True)
def fit(kfix, linear, mie, x0):
    """Variable projection: linear terms (offsets, law size) solved exactly, plus weak priors that keep the gas factors near the solved column (0.5 dex)."""
    A = L @ np.stack(linear, 1) if linear else None; on = np.arange(8) if mie else np.array([0, 1, 2, 5, 6, 7])
    def full(v): x = np.r_[x0[:3], -11.0, x0[4], 0, 0, 0]; x[on] = v; return x
    def reduced(M):
        r = (L @ (M + kfix * law[None] - d[None]).T).T
        if A is None: return r, np.zeros((len(M), 0))
        c = np.linalg.lstsq(A, -r.T, rcond=None)[0]; return r + (A @ c).T, c.T
    cache = {}
    def ev(v):
        key = v.tobytes()
        if key not in cache:
            X = np.repeat(full(v)[None], N, 0)
            for i, j in enumerate(on): X[i + 1, j] += step[j] if X[i + 1, j] + step[j] < hi[j] else -step[j]
            r, c = reduced(spectra(X)); dx = np.array([X[i + 1, j] - X[0, j] for i, j in enumerate(on)]); J = ((r[1:len(on) + 1] - r[0]) / dx[:, None]).T
            pr = np.zeros((3, len(on))); pr[np.arange(3), -3 + np.arange(3)] = 2.0; cache[key] = (np.r_[r[0], full(v)[5:] * 2.0], np.r_[J, pr], c[0])
        return cache[key]
    r = least_squares(lambda v: ev(v)[0], np.clip(x0, lo + 1e-6, hi - 1e-6)[on], jac=lambda v: ev(v)[1], bounds=(lo[on], hi[on]), x_scale=np.array([.005, 1, 2, .5, .5, .3, .3, .3])[on], max_nfev=40, ftol=1e-4, xtol=1e-5)
    f, _, c = ev(r.x); n = len(d); AtA = np.linalg.inv(A.T @ A) if A is not None else np.zeros((0, 0)); return 2 * r.cost, (f[:n]**2).sum(), full(r.x), c, np.sqrt(np.diag(AtA)), f
CASES = {"offsets, silicate (the run's model)": (0, [f4, mo], 1), "offsets, no silicate": (0, [f4, mo], 0), "law at full size, no MIRI offset, no silicate": (1, [f4], 0),
         "law at full size, no MIRI offset, silicate": (1, [f4], 1), "law free, no MIRI offset, no silicate": (0, [f4, law], 0), "law free, no MIRI offset, silicate": (0, [f4, law], 1),
         "law at full size, offset, silicate": (1, [f4, mo], 1), "law free, offset, silicate": (0, [f4, mo, law], 1)}
rows = []; b = np.r_[th0[it], 0, 0, 0]; starts = [b, np.r_[b[0], -2.5, 1.5, -3.2, -1.9, 0, 0, 0], np.r_[b[0], -3.5, 6.0, -3.5, -.5, 0, 0, 0]]
for name, (k, lin, mie) in CASES.items():
    best = min((fit(k, lin, mie, x) for x in starts), key=lambda r: r[0]); c2, cd, x, c, e, f = best
    rows.append(dict(draw=draw, case=name, chi2_with_priors=round(c2, 1), chi2=round(cd, 1), linear=" ".join(f"{a:.2f}" for a in c), linear_err=" ".join(f"{a:.2f}" for a in e), **dict(zip(free + gas, np.round(x, 3)))))
    print(rows[-1], round(time.time() - t), "s", flush=True); pd.DataFrame(rows).to_csv(OUT / f"refit209_{draw:03d}.csv", index=False)
