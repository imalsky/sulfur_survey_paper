"""Shift of each run's posterior under other stellar UV files, from the re-solved rows of nas/uv_solve.py.

    python uv_shift.py NAME [NAME ...]      after fetch_npz.sh; writes runs/<NAME>/uv_shift.json and prints a table

A row's weight under a file is its weight in the run times L(file) / L(run's file), both re-solved the same way and both
integrated over lnR0 and the offsets (spots.Run), so the radius adjusts to the new chemistry. A row
that certifies under one file only counts as lost, and its weight is printed. Shifts are in posterior standard deviations
with bootstrap errors. dSO2: change of log10 SO2 averaged over 0.01-10 mbar at fixed parameters (median, 16 and 84 %).
"""
import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.special import logsumexp

from spots import Run

HERE = Path(__file__).resolve().parent
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz", "Tirr": "Tirr"}


def wq(x, w, q):
    """Return weighted quantiles."""
    o = np.argsort(x)
    return np.interp(q, np.cumsum(w[o]) / w.sum(), x[o])


for name in sys.argv[1:]:
    run, uv = HERE / "runs" / name, HERE / "runs" / "_uv" / name
    r, base = np.load(run / "rows.npz"), np.load(uv / "base.npz")
    y = yaml.safe_load((run / "vulcan_cfg.yaml").read_text())
    p = np.logspace(np.log10(float(y["P_b"])), np.log10(float(y["P_t"])), base["ymix"].shape[1]) / 1e3  # mbar
    lay = (p > 0.01) & (p < 10.0)
    iw = r["iw"][base["pick"]]
    names, th = [str(k) for k in base["names"]], base["theta"]
    d0 = (base["logL"] - r["log_l"][base["pick"]])[base["ok"]]
    so2 = [str(s) for s in base["species"]].index("SO2")
    print(f"\n{name}: rows {len(iw)}, ESS {iw.sum() ** 2 / (iw**2).sum():.0f}, base certified {base['ok'].sum()}, "
          f"base minus run's ln L 16-84 % {np.percentile(d0, 16):+.3f} {np.percentile(d0, 84):+.3f}")
    res, rng = {}, np.random.default_rng(0)
    model = Run(name)
    h, one = model.h[base["pick"]], np.ones(len(model.d))

    def log_l(mu, rows):
        """ln L integrated over lnR0 and the offsets."""
        model.mu, model.h = mu, h[rows]
        return model.fixed(one)

    for f in sorted(uv.glob("*.npz"), key=lambda f: (f.stem.startswith(("star", "comp")), f.stem)):
        if f.stem == "base":
            continue
        v = np.load(f)
        at = np.searchsorted(base["pick"], v["pick"])  # the cold set is half the rows
        both = base["ok"][at] & v["ok"] & np.isfinite(base["logL"][at]) & np.isfinite(v["logL"])
        lost = [float(iw[at][np.logical_and(base["ok"][at], np.logical_not(v["ok"]))].sum() / iw[at].sum())]
        i, w0 = at[both], iw[at][both] / iw[at][both].sum()
        lw = np.log(w0) + log_l(v["mu"][both], i) - log_l(base["mu"][i], i)
        lnb = logsumexp(lw)
        w = np.exp(lw - lnb)
        dy = (np.log10(np.maximum(v["ymix"][both][:, lay, so2], 1e-30)) - np.log10(np.maximum(base["ymix"][i][:, lay, so2], 1e-30))).mean(1)
        q = wq(dy, w0, [0.16, 0.5, 0.84])
        boot = rng.integers(0, len(w), (300, len(w)))
        out = {"lnB": float(lnb), "ess": float(1 / (w**2).sum()), "ess0": float(1 / (w0**2).sum()), "lost": lost[0], "dSO2": q.tolist()}
        for lab, k in PAR.items():
            x = th[i, names.index(k)]
            m0 = w0 @ x
            sd = np.sqrt(w0 @ (x - m0) ** 2)
            b = np.std([(w[j] @ x[j]) / w[j].sum() - (w0[j] @ x[j]) / w0[j].sum() for j in boot]) / sd
            out[lab] = [float((w @ x - m0) / sd), float(b), float(np.sqrt(w @ (x - w @ x) ** 2) / sd)]
        res[f.stem] = out
        print(f"  {f.stem:16s} ln B {lnb:+6.2f}  ESS {out['ess']:4.0f}/{out['ess0']:.0f}  lost {lost[0]:.3f}  dSO2 {q[1]:+.2f} ({q[0]:+.2f},{q[2]:+.2f})  "
              + "  ".join(f"{k} {out[k][0]:+.2f}+-{out[k][1]:.2f}" for k in PAR))
    (run / "uv_shift.json").write_text(json.dumps(res, indent=1))
