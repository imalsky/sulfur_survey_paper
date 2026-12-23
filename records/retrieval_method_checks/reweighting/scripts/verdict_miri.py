"""What an added MIRI error does to the verdict of a run's rows: verdict_miri.py NAME [NAME ...]

The rows get the final spectra (newdata_final), then the same with FRAC of the depth added in quadrature to each MIRI bin.
Prints the rule's numbers of correct.py: shifts, effective rows, Pareto shape, and the best row's chi-square per group.
"""
import sys
from argparse import Namespace

import numpy as np
import spotcube
import spots as S
from correct import smooth

for name in sys.argv[1:]:
    first = None
    for frac in (0.0, 0.0035):
        run, old = spotcube.load(name, Namespace(data=S.HERE / "newdata_final", add=[], soss=False))
        if run.names[0] == "p0":
            z = np.load(S.HERE / "runs" / name / "spectra.npz")
            run.th, run.names = z["theta"], [str(k) for k in z["names"]]
        q = run.g == "MIRI"
        run.sig = np.where(q, np.hypot(run.sig, frac * run.d), run.sig)
        base = run.fixed(np.ones(len(run.d)))
        ok = np.isfinite(base - old)
        lw, k = smooth((np.log(run.iw) + base - old)[ok])
        w = np.zeros(len(ok))
        w[ok] = np.exp(lw)
        out = []
        for lab, p in S.PAR.items():
            v = run.th[:, run.names.index(p)]
            a, b = run.iw @ v, w @ v
            s = np.sqrt(run.iw @ (v - a) ** 2)
            out.append(f"{lab} {(b - a) / s:+.2f} (x{np.sqrt(w @ (v - b) ** 2) / s:.2f})")
            if lab == "S/O":
                so = [np.exp(np.interp(c, np.cumsum(w[np.argsort(v)]), np.sort(v))) for c in (0.16, 0.5, 0.84)]
            if lab == "C/O":
                co = [np.exp(np.interp(c, np.cumsum(w[np.argsort(v)]), np.sort(v))) for c in (0.16, 0.5, 0.84)]
        t = [run.group_terms(g, np.ones((run.g == g).sum()), np.zeros(len(run.mu))) for g in run.groups]
        dx = sum(j[1] for j in t) / sum(j[2] for j in t)
        c = np.stack([rr - 2 * rt * dx + tt * dx**2 for rr, rt, tt, _ in t], 1)
        i = np.nanargmin(c.sum(1))
        print(f"{name} MIRI +{100 * frac:.2f} %: ESS {1 / (run.iw**2).sum():.0f} -> {1 / (w**2).sum():.0f}, k {k:.2f} | " + "  ".join(out))
        print(f"    C/O {np.round(co, 3)}  S/O {np.round(so, 2)}  best chi2 {c[i].sum():.1f}/{np.isfinite(run.sig).sum()}  " + " ".join(f"{g} {x:.1f}/{(np.isfinite(run.sig) & (run.g == g)).sum()}" for g, x in zip(run.groups, c[i])), flush=True)
