"""pick.py for the unfinished HD 209458b run, whose saved spectra name no parameters.

The depths are the corrected ones.
"""

import argparse
import sys
from pathlib import Path
import numpy as np

D = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
W = D.parent / "hubble_test"
sys.path.insert(0, str(D))
import hfit, spotcube
import spots as S

name = "hd209458b_all_nautilus_partial2"
x, s = np.load(D / "exact/out" / f"{name}.npz"), np.load(D / "runs" / name / "spectra.npz")
np.savez(W / "shim/exact/out" / f"{name}.npz", mu=x["mu"], dmu=x["dmu"], theta=s["theta"], names=s["names"])
S.HERE = W / "shim"
run, old = spotcube.load(name, argparse.Namespace(data=D / "newdata_final", add=[], soss=False))
lw = np.log(run.iw) + hfit.conditional(run)[0] - old
lw = np.where(np.isfinite(lw), lw, -np.inf)
w = np.exp(lw - lw.max())
w /= w.sum()
j = np.flatnonzero(lw > lw.max() - 14)
iw = w[j] / w[j].sum()
np.savez(
    W / "out/hd209458b_pick.npz",
    idx=j,
    iw=iw,
    Y=np.load(D / "runs" / name / "rows.npz")["Y"][j],
    names=run.names,
    d=run.d,
    sig=run.sig,
    g=run.g,
    ref=run.ref,
    wl=run.obs["wl"],
    mu=run.mu[j],
    h=run.h[j],
    th=run.th[j],
)
print(
    "hd209458b ESS all",
    int(1 / (w**2).sum()),
    "rows",
    len(j),
    "ESS picked",
    int(1 / (iw**2).sum()),
    "bins used",
    int(np.isfinite(run.sig).sum()),
)
