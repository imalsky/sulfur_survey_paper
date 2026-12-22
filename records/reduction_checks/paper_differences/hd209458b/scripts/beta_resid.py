"""Time-correlated noise of the residuals of fit_recipe.py best fits (max-likelihood sample of each channel).

beta (Winn et al. 2008 time-averaging): for bin sizes N (integrations) the ratio of the binned rms to the
white expectation sigma1/sqrt(N) * sqrt(M/(M-1)), M = number of bins; beta = median of that ratio over N in
NLIST (about 5 to 30 min at 4.05 s per integration). Also the rms-vs-bin ratio at each N, median over channels,
and the error ratio to Xue after multiplying ours by beta.
usage: beta_resid.py JSONL LABEL LCDATA
"""
import json
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD209458b_checks/f444w_errors")
import fitlib as fl  # noqa: E402

NLIST = [64, 128, 192, 256, 384, 448]
rows = {x["ch"]: x for x in map(json.loads, open(sys.argv[1])) if x["label"] == sys.argv[2]}
d = xr.open_dataset(sys.argv[3])
flux, err = d.data.values.copy(), d.err.values.copy()
flux[d.mask.values] = np.nan
err[d.mask.values] = np.nan
lc = {"t": d.time.values.copy(), "flux": flux, "err": err, "ld_quad": d["exotic-ld_quad"].values.copy()}
d.close()
_, _, e_pub = fl.reference()
betas, curves, ratios = [], [], []
for ch in sorted(rows):
    r = rows[ch]
    b = r["best"]
    f = fl.Fitter(lc, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP)
    tm = f.t - f.t.mean()
    dt = f.t - f.t[0]
    f.p.rp = b["rp"]
    f.p.u = list(fl.q_to_u(b["q1"], b["q2"])) if "q1" in b else list(f.u)
    base = sum(b[f"c{k}"] * tm**k for k in range(r["poly"] + 1))
    if r["ramp"]:
        base = base * (1 + b["A"] * np.exp(-dt / b["tau"]))
    res = f.f - f.m.light_curve(f.p) * base
    s1 = np.std(res)
    rr = []
    for n in NLIST:
        m = res.size // n
        bb = res[: m * n].reshape(m, n).mean(1)
        rr.append(np.std(bb) / (s1 / np.sqrt(n) * np.sqrt(m / (m - 1))))
    betas.append(np.median(rr))
    curves.append(rr)
    ratios.append(r["e_ppm"] / e_pub[ch])
betas, curves, ratios = np.array(betas), np.array(curves), np.array(ratios)
print(f"{sys.argv[2]}: n {len(betas)}; beta median {np.median(betas):.3f} (range {betas.min():.3f}-{betas.max():.3f})")
print("  rms/white by bin size (integrations): " + ", ".join(f"{n}: {np.median(curves[:, i]):.3f}" for i, n in enumerate(NLIST)))
print(f"  err/Xue median {np.median(ratios):.3f}; with errors times beta {np.median(ratios * betas):.3f} "
      f"(range {np.min(ratios * betas):.3f}-{np.max(ratios * betas):.3f}); corr(beta, Xue/ours) "
      f"{np.corrcoef(betas, 1 / ratios)[0, 1]:+.2f}")
for ch, bt, ra in zip(sorted(rows), betas, ratios):
    print(f"  ch {ch:2d} beta {bt:.3f} err/Xue {ra:.3f} needed factor {1/ra:.3f}")
