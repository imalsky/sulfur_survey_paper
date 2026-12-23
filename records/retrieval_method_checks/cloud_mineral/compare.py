"""Shift of a MIRI run's posterior when its cloud mineral is swapped: python compare.py NAME [NAME ...]

A row keeps its chemistry, T-P and power-law cloud. Its weight under another mineral is the likelihood integrated over the Mie
cloud's two parameters (the run's flat priors), lnR0 and the offsets, over the same integral for the run's own mineral.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz", "Tirr": "Tirr"}


def trapz(x):
    w = np.zeros(len(x))
    w[1:] += np.diff(x) / 2
    w[:-1] += np.diff(x) / 2
    return w


def q3(x, w, p=(0.16, 0.5, 0.84)):
    i = np.argsort(x)
    return np.interp(p, np.cumsum(w[i]), x[i])


for name in sys.argv[1:]:
    z = np.load(HERE / f"{name}.npz")
    o = z if "wl" in z.files else np.load(HERE.parent / "runs" / name / "observations.npz")
    th, names, iw = z["theta"], [str(k) for k in z["names"]], z["count"] / z["count"].sum()
    mins, own = [str(m) for m in z["minerals"]], str(z["own_mineral"])
    wt = trapz(z["lx"])[:, None] * trapz(z["lr"])
    lnl = z["lnl"]
    marg = logsumexp(lnl, axis=(2, 3), b=wt)
    chi = z["chi2"].min((2, 3))
    k0 = mins.index(own)
    print(f"\n{name}: {len(th)} rows (effective {1 / (iw**2).sum():.0f}), {len(o['wl'])} bins; own mineral {own}, chi2 at its rows median {np.median(z['own_chi2']):.1f}")
    rng = np.random.default_rng(0)
    for k, m in enumerate(mins):
        dl = marg[:, k] - marg[:, k0]
        w = iw * np.exp(dl - dl.max())
        lnb = np.log(w.sum()) + dl.max()
        w /= w.sum()
        p = np.exp(lnl[:, k] - marg[:, k][:, None, None]) * wt
        q = np.einsum("i,ijk->jk", w, p)
        cx, cr = np.cumsum(q.sum(1)), np.cumsum(q.sum(0))
        print(f"  {m:24s} ln B {lnb:+6.2f}  best chi2 {chi[:, k].min():.1f}  effective rows {1 / (w**2).sum():.0f}  log X {np.interp([0.16, 0.5, 0.84], cx, z['lx']).round(2)}  log r {np.interp([0.16, 0.5, 0.84], cr, z['lr']).round(2)}  weight at X edge {q[-1].sum():.3f}")
        txt = []
        for lab, par in PAR.items():
            if par not in names:
                continue
            v = th[:, names.index(par)] / (1 if par == "Tirr" else np.log(10))
            a = iw @ v
            s = np.sqrt(iw @ (v - a) ** 2)
            boot = []
            for _ in range(200):
                c = np.bincount(rng.integers(len(v), size=len(v)), minlength=len(v))
                boot.append(((w * c) @ v / (w @ c) - (iw * c) @ v / (iw @ c)) / s)
            lo, mid, hi = q3(v, w)
            txt.append(f"{lab} {(w @ v - a) / s:+.2f}+-{np.std(boot):.2f} ({mid:+.2f} [{lo:+.2f}, {hi:+.2f}])")
        print("      " + "  ".join(txt))
        if k != k0:
            df = np.median(z["best"][:, k] - z["best"][:, k0], axis=0)
            j = np.argsort(-np.abs(df / o["sigma"]))[:5]
            print("      best spectrum less own mineral's:", "; ".join(f"{o['wl'][i]:.2f} um {df[i] * 1e6:+.0f} ppm ({df[i] / o['sigma'][i]:+.1f} sigma)" for i in j))
