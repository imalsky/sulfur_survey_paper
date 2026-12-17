"""Weighted posterior summary of a run: per-parameter mean, sd, 16/50/84 %, the best row and its neighbours.

Usage: post_summary.py RUN_DIR OUT_JSON
"""

import json
import sys
from pathlib import Path

import numpy as np


def wquant(x, w, q):
    """Weighted quantile q of x with weights w."""
    o = np.argsort(x)
    c = np.cumsum(w[o]) - 0.5 * w[o]
    return np.interp(q, c / c[-1], x[o])


def main():
    """Write and print the posterior summary."""
    run, out = Path(sys.argv[1]), Path(sys.argv[2])
    d = np.load(run / "nautilus_posterior.npz")
    names = [str(s) for s in d["param_names"]]
    th, lw, ll = np.asarray(d["theta"], float), d["log_w"], d["log_l"]
    w = np.exp(lw - lw.max())
    w /= w.sum()
    res = {"names": names, "n_rows": len(w), "n_eff_kish": float(1 / np.sum(w**2))}
    mean = w @ th
    sd = np.sqrt(w @ (th - mean) ** 2)
    cov = ((th - mean) * w[:, None]).T @ (th - mean)
    res["mean"], res["sd"] = mean.tolist(), sd.tolist()
    res["q16_50_84"] = [wquant(th[:, j], w, [0.16, 0.5, 0.84]).tolist() for j in range(len(names))]
    res["cov"] = cov.tolist()
    fin = np.where(np.isfinite(ll), ll, -np.inf)
    ib = int(np.argmax(fin))
    res["best_row"], res["best_logL"], res["best_theta"] = ib, float(ll[ib]), th[ib].tolist()
    top = np.argsort(-fin)[:10]
    res["top10_rows"] = top.tolist()
    res["top10_logL"] = ll[top].tolist()
    if "nuisance" in d.files:
        nu = np.asarray(d["nuisance"], float)
        ok = np.isfinite(nu).all(axis=1)
        wn = w[ok] / w[ok].sum()
        res["nuisance_names"] = [str(s) for s in d["nuisance_names"]]
        res["nuisance_mean"] = (wn @ nu[ok]).tolist()
        res["nuisance_sd"] = np.sqrt(wn @ (nu[ok] - wn @ nu[ok]) ** 2).tolist()
        res["best_nuisance"] = nu[ib].tolist()
    out.write_text(json.dumps(res, indent=1))
    for j, n in enumerate(names):
        q = res["q16_50_84"][j]
        print(
            f"{n:18s} mean {mean[j]:10.4f} sd {sd[j]:9.4f}  q16/50/84 {q[0]:9.4f} {q[1]:9.4f} {q[2]:9.4f}  "
            f"best {th[ib, j]:9.4f}"
        )
    print("best row", ib, "logL", ll[ib], "top10 logL", np.round(ll[top], 3))
    if "nuisance" in d.files:
        print("nuisance", res["nuisance_names"], np.round(res["nuisance_mean"], 1), np.round(res["nuisance_sd"], 1))


if __name__ == "__main__":
    main()
