"""S/O (and the rest) from the rows of a MIRI run whose Mie cloud changes no bin, and with the Mie term switched off.

    python mie.py NAME [NAME ...]      after spectra.npz (with mu_nomie)
"""
import json
import sys
from pathlib import Path

import numpy as np
from miri_bin import log_l, wmed
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz"}
for name in sys.argv[1:]:
    run = HERE / "runs" / name
    s, r, o = np.load(run / "spectra.npz"), np.load(run / "rows.npz"), np.load(run / "observations.npz")
    ref = json.loads((run / "config.nas.json").read_text())["offset_reference"]
    th, names = (s["theta"], s["names"]) if "theta" in s.files else (r["theta"], r["names"])
    names, iw = [str(k) for k in names], r["iw"] / r["iw"].sum()
    d, sig, g = o["depth"], o["sigma"], o["group"].astype(str)
    every = np.ones(len(d), bool)
    diff = np.abs(s["mu_nomie"] - s["mu"]) / sig
    dl = log_l(s["mu_nomie"], d, sig, g, ref, every) - log_l(s["mu"], d, sig, g, ref, every)
    lw = np.log(iw) + dl
    print(f"\n{name}: ESS {1 / (iw**2).sum():.0f}; weight with no bin changed by more than 0.1, 0.5, 1 sigma:",
          [f"{iw[diff.max(1) < t].sum():.3f}" for t in (0.1, 0.5, 1.0)], "; median ln L lost without Mie", round(float(wmed(-dl, iw)), 2))
    X = th[:, names.index("log10X_mie")]
    print("   log10 X_mie 16/50/84", np.interp([0.16, 0.5, 0.84], np.cumsum(iw[np.argsort(X)]), np.sort(X)).round(2))
    for lab, w in [(f"Mie changes no bin by {t} sigma", iw * (diff.max(1) < t)) for t in (0.1, 0.5, 1.0)] + [("Mie switched off (reweighted)", np.exp(lw - logsumexp(lw)))]:
        if w.sum() == 0:
            print(f"   {lab:36s} no rows")
            continue
        w = w / w.sum()
        txt = []
        for q, k in PAR.items():
            x = th[:, names.index(k)]
            m0 = iw @ x
            txt.append(f"{q} {(w @ x - m0) / np.sqrt(iw @ (x - m0) ** 2):+.2f} ({wmed(x, iw):+.2f}->{wmed(x, w):+.2f})")
        print(f"   {lab:36s} ESS {1 / (w**2).sum():5.0f}  " + "  ".join(txt))
