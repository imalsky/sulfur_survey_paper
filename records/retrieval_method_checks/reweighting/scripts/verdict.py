"""Shifts, effective rows and best chi-square of a run's rows under new spectra: verdict.py NAME DATA_DIR[:soss] ..."""
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import spotcube
import spots as S
from scipy.special import logsumexp

for a in sys.argv[2:]:
    folder, soss = Path(a.split(":")[0]), a.endswith(":soss")
    run, old = spotcube.load(sys.argv[1], Namespace(data=folder, add=[], soss=soss))
    if run.names[0] == "p0":  # rows of an unfinished run
        z = np.load(S.HERE / "runs" / sys.argv[1] / "spectra.npz")
        run.th, run.names = z["theta"], [str(k) for k in z["names"]]
    base = run.fixed(np.ones(len(run.d)))
    dl = np.where(np.isfinite(base - old), base - old, -np.inf)
    lw = np.log(run.iw) + dl
    w = np.exp(lw - logsumexp(lw))
    v = S.shifts(run, dl, np.random.default_rng(0))
    print(f"{a}: ESS {1 / (run.iw**2).sum():.0f} -> {1 / (w**2).sum():.0f} |", " ".join(f"{k} {v[k][0]:+.2f}+-{v[k][1]:.2f} (x{v[k][2]:.2f})" for k in S.PAR))
    t = [run.group_terms(g, np.ones((run.g == g).sum()), np.zeros(len(run.mu))) for g in run.groups]
    dx = sum(k[1] for k in t) / sum(k[2] for k in t)
    c = np.stack([rr - 2 * rt * dx + tt * dx**2 for rr, rt, tt, _ in t], 1)
    i = np.nanargmin(c.sum(1))
    print("   best chi2", c[i].sum().round(1), {g: (float(x.round(1)), int((run.g == g).sum())) for g, x in zip(run.groups, c[i])})
