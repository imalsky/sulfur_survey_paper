"""HD 209458b: the first (unfinished) fit's rows rescored with the final spectra, one group at a time, at the first engine's mixing."""
import json
import sys
from pathlib import Path

import numpy as np

H = Path("scratch/survey_checks").resolve()
sys.path.insert(0, str(H))
import hfit  # noqa: E402
import spots as S  # noqa: E402

r, x = np.load(H / "runs/hd209458b_big/rows.npz"), np.load(H / "runs/hd209458b_big/spectra.npz")
old, new = dict(np.load(H / "split209/obs_asrun.npz")), dict(np.load("output/survey/hd209458b_all_nautilus/observations.npz"))
g = new["group"].astype(str)
i = np.flatnonzero(np.abs(old["wl_lo"] - new["wl_lo"]) + np.abs(old["wl_hi"] - new["wl_hi"]) > 1e-6)
print("bins with moved edges:", [(g[j], round(float(old["wl_lo"][j]), 4), round(float(new["wl_lo"][j]), 4), round(float(old["wl_hi"][j]), 4), round(float(new["wl_hi"][j]), 4)) for j in i])
n = len(x["mu"])
f0 = np.load(H / "runs/hd209458b_end_check/nautilus_posterior.npz")
names = [str(a) for a in f0["param_names"]]
run = S.Run.__new__(S.Run)
run.mu, run.h, run.th, run.names, run.iw = x["mu"], x["dmu"] - 2 * x["mu"], (x if "theta" in x.files else r)["theta"][:n], names, r["iw"][:n] / r["iw"][:n].sum()
run.d, run.sig, run.g, run.groups = old["depth"], old["sigma"], g, list(dict.fromkeys(g))
run.ref = json.loads((H / "runs/hd209458b_big/config.nas.json").read_text())["offset_reference"]
off = np.stack([(g == k).astype(float) for k in run.groups if k != run.ref], 1)


def log_l(d, cov):
    chol = np.linalg.cholesky(cov)
    q, _ = np.linalg.qr(np.linalg.solve(chol, off))
    white = lambda a: (lambda b: b - q @ (q.T @ b))(np.linalg.solve(chol, a))  # noqa: E731
    res, t = white((d - run.mu).T), white(x["dmu"].T)
    tt, rt, rr = (t * t).sum(0), (res * t).sum(0), (res * res).sum(0)
    return -0.5 * (rr - rt**2 / tt) - 0.5 * np.log(tt), rr - rt**2 / tt


P = {k: names.index(k) for k in ("lnZ", "c_o", "s_o", "lnKzz", "Tirr", "log10X_mie")}
m0 = {k: run.iw @ run.th[:, j] for k, j in P.items()}
s0 = {k: np.sqrt(run.iw @ (run.th[:, j] - m0[k]) ** 2) for k, j in P.items()}


def show(tag, w, chi2=None):
    w = w / w.sum()
    print(f"{tag:34s} ESS {1 / (w**2).sum():6.0f} " + " ".join(f"{k} {(w @ run.th[:, j] - m0[k]) / s0[k]:+.2f}" for k, j in P.items()) + ("" if chi2 is None else f"  chi2 {chi2.min():.1f}"))


miri, none, one = g == "MIRI", np.zeros(len(g), bool), np.eye(len(g))
base, c0 = log_l(old["depth"], np.diag(old["sigma"] ** 2))
print(n, "rows; saved ln L less the integrated one, spread", np.std((r["log_l"][:n] - base)[r["iw"][:n] > 0]))
show("first fit", run.iw, c0)
for tag, use, corr in (("final MIRI", miri, one), ("first MIRI depths, final errors", None, one), ("final NIRCam", np.logical_not(miri), one), ("all final", np.logical_not(none), one), ("all final, shared noise", np.logical_not(none), new["correlation"])):
    if use is None:
        d, s = old["depth"], np.where(miri, new["sigma"], old["sigma"])
    else:
        d, s = np.where(use, new["depth"], old["depth"]), np.where(use, new["sigma"], old["sigma"])
    ll, c = log_l(d, np.outer(s, s) * corr)
    lw = ll - base
    show(tag, run.iw * np.exp(lw - lw.max()), c)
f = np.load("output/survey/hd209458b_all_nautilus/nautilus_posterior.npz")
fn, w = [str(a) for a in f["param_names"]], np.exp(f["log_w"] - f["log_w"].max())
w /= w.sum()
print("new fit" + " " * 38 + " ".join(f"{k} {(w @ f['theta'][:, fn.index(k)] - m0[k]) / s0[k]:+.2f}" for k in P))

# the misfit by MIRI bin: weighted mean residual over the rescored rows, for the first and the final data
for tag, dat, corr in (("first", old, one), ("final", new, one)):
    s = dat["sigma"]
    ll, c = log_l(dat["depth"], np.diag(s**2))
    lw = ll - base
    ww = run.iw * np.exp(lw - lw.max())
    ww /= ww.sum()
    k = np.argmin(c)
    rs, t = (dat["depth"] - run.mu[k]) / s, x["dmu"][k] / s
    a = np.column_stack([t, *(off.T / s)])
    b = np.linalg.lstsq(a, rs, rcond=None)[0]
    z = rs - a @ b
    print(tag, "best row, offsets ppm", np.round(1e6 * b[1:], 0), "chi2 by group", {q: round(float((z[g == q] ** 2).sum()), 1) for q in run.groups})
    print("   ", " ".join(f"{new['wl'][j]:.2f}:{z[j]:+.1f}" for j in np.flatnonzero(miri)))
