"""The saved WASP-107b rows, and their best chi-square with the radius and the offsets free."""

import os
from argparse import Namespace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CHECKS = HERE.parents[3] / "vulcan-retrieval/scratch/survey_checks"
os.chdir(CHECKS)  # spotcube reads paths relative to its folder
import spotcube


def load(data):
    """Return the binned rows (`mu`, `h`, `th`) of the stopped run beside the spectra in `data` (`d`, `sig`, `g`)."""
    return spotcube.load("wasp107b_wide", Namespace(data=data, add=[], soss=True))[0]


def fit(run, use, d=None, s=None):
    """Return each row's chi-square and residuals (sigma) on the bins `use`, with lnR0 and one offset a group free."""
    d, s, g = (run.d if d is None else d)[use], (run.sig if s is None else s)[use], run.g[use]
    groups = list(dict.fromkeys(g))
    ref = run.ref if run.ref in groups else groups[0]
    columns = [(g == x) / s for x in groups if x != ref]
    q = np.linalg.qr(np.array(columns).T)[0] if columns else np.zeros((use.sum(), 0))
    x = np.zeros(len(run.mu))
    for i in range(6):
        e = np.exp(2 * x)[:, None]
        m = e * (run.mu[:, use] + x[:, None] * run.h[:, use])
        r, t = (d - m) / s, (2 * m + e * run.h[:, use]) / s
        r, t = r - (r @ q) @ q.T, t - (t @ q) @ q.T
        if i < 5:
            x = np.clip(x + (r * t).sum(1) / (t * t).sum(1), -0.3, 0.3)
    c = (r * r).sum(1)
    return np.where(np.isfinite(c), c, 1e9), r


def refitted(run, z, case, own_errors):
    """Return the depths and errors with the change of one light-curve refit (`refit.npz`) put on them."""
    d, s = run.d.copy(), run.sig.copy()
    for g in ("NIRISS", "NRS1", "F322W2", "F444W"):
        r = z["R_" + g]
        for i in np.flatnonzero(run.g == g):
            gap = abs(z["lo_" + g] - run.obs["wl_lo"][i]) + abs(z["hi_" + g] - run.obs["wl_hi"][i])
            k = int(np.argmin(gap))
            if gap[k] > 2e-4:
                raise ValueError(f"{g} bin {i}: no refitted bin at its edges")
            d[i] += r[case, k, 0] - r[0, k, 0]
            if own_errors:
                s[i] *= r[case, k, 1] / r[0, k, 1]
    return d, s
