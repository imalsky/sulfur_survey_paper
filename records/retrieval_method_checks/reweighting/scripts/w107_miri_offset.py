"""WASP-107b's detector offsets, data minus model, on the earlier fit's spectra: old data and reference, then the new run file's."""
from pathlib import Path

import numpy as np
import pandas as pd

RUN = Path("scratch/survey_checks/runs/wasp107b_all_nautilus_temper")
NEW = Path("data/survey/w107b")
FILES = {"F322W2": "F322W2_NRCALONG_R100_total_err.csv", "F444W": "F444W_NRCALONG_R100_total_err.csv",
         "NRS1": "G395H_NRS1_R100.csv", "MIRI": "MIRI_LRS_MIRIMAGE_R100_total_err.csv"}

s, r, o, new = np.load(RUN / "spectra.npz"), np.load(RUN / "rows.npz"), np.load(RUN / "observations.npz"), np.load(NEW / "bin_correlation.npz")
w = r["iw"] / r["iw"].sum()
g, ng = o["group"].astype(str), new["group"].astype(str)


def level(resid, cov):
    """Return the best constant [nrow] of residuals [nrow, nbin] with covariance [nbin, nbin]."""
    a = np.linalg.solve(cov, np.ones(len(cov)))
    return resid @ a / a.sum()


def say(label, x):
    q = np.sort(x)
    c = np.cumsum(w[np.argsort(x)])
    lo, mid, hi = np.interp([0.0015, 0.5, 0.9985], c, q)
    print(f"{label:34s} median {1e6 * mid:+7.0f}  99.7% {1e6 * lo:+7.0f} to {1e6 * hi:+7.0f}")


old = {k: level(o["depth"][g == k] - s["mu"][:, g == k], np.diag(o["sigma"][g == k] ** 2)) for k in dict.fromkeys(g)}
for k in old:
    say(f"old data, radius as fitted: {k}", old[k])
for k in ("F444W", "NRS1", "MIRI"):
    say(f"old data, from F322W2: {k}", old[k] - old["F322W2"])
got = {}
for k, f in FILES.items():
    d = pd.read_csv(NEW / f, comment="#")
    lo, hi, sig = (new[x][ng == k] for x in ("wl_lo", "wl_hi", "sigma"))
    cen = 0.5 * (lo + hi)
    j = np.array([np.argmin(np.abs(d["wave"].to_numpy() - c)) for c in cen])
    depth = d["rp/rs"].to_numpy()[j] ** 2
    m = np.array([np.argmin(np.abs(o["wl"] - c) + 10 * (g != k)) for c in cen])
    ok = (np.abs(o["wl"][m] - cen) < 0.2 * (hi - lo)) & (g[m] == k)
    cov = new["correlation"][np.ix_(ng == k, ng == k)] * sig[:, None] * sig
    got[k] = level(depth[ok] - s["mu"][:, m[ok]], cov[np.ix_(ok, ok)])
    oldd = o["depth"][m[ok]]
    print(f"{k}: {ok.sum()} of {len(cen)} bins matched, new minus old data {1e6 * np.average(depth[ok] - oldd, weights=1 / sig[ok] ** 2):+.0f} ppm")
for k in ("F444W", "NRS1", "MIRI"):
    say(f"new data, from F322W2: {k}", got[k] - got["F322W2"])
top = np.argsort(r["log_l"])[::-1][:100]
print("100 best-fitting rows, MIRI: old, from NIRISS", np.round(1e6 * np.percentile(old["MIRI"][top], [0, 50, 100])),
      " new, from F322W2", np.round(1e6 * np.percentile((got["MIRI"] - got["F322W2"])[top], [0, 50, 100])))
allv = 1e6 * (got["MIRI"] - got["F322W2"])
print("all rows, new, from F322W2:", allv.min().round(), allv.max().round(), "; posterior share beyond 500:", w[np.abs(allv) > 500].sum())
