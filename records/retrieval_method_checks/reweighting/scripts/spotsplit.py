"""Chi-square by instrument of the best saved row with and without spots, at one cover and spot temperature.

    python spotsplit.py NAME COVER T_SPOT [--data DIR] [--soss]

lnR0 and the offsets are at their best values for each row and case.
"""
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import spotcube
import spots as S
from retrieval_framework import stellar

name, cover, t_spot = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
data = Path(sys.argv[sys.argv.index("--data") + 1]) if "--data" in sys.argv else None
run, _ = spotcube.load(name, Namespace(data=data, add=[], soss="--soss" in sys.argv))
grid = stellar.load_grid(stellar.grid_path())
teff, logg, _ = S.HOSTS[run.key]
log_s = S.bin_log_s(grid, run.obs, logg)
eps = {"no spots": np.ones(len(run.d)), f"{100 * cover:.1f} % at {t_spot:.0f} K": S.eps_of(cover, t_spot, teff, grid, log_s)}


def split(e):
    """Return each row's chi-square per group at its best lnR0 and offsets."""
    q = run.g == run.ref
    x0 = np.full(len(run.mu), -0.5 * np.log(np.average(e[q], weights=1 / run.sig[q] ** 2)))
    t = [run.group_terms(g, e[run.g == g], x0) for g in run.groups]
    dx = sum(k[1] for k in t) / sum(k[2] for k in t)
    return np.stack([rr - 2 * rt * dx + tt * dx**2 for rr, rt, tt, _ in t], 1)


print(name, "bins", {g: int((run.g == g).sum()) for g in run.groups})
for lab, e in eps.items():
    c = split(e)
    i = np.argmin(c.sum(1))
    print(f"  {lab:18s} best row {i}: total {c[i].sum():7.1f}  " + "  ".join(f"{g} {v:6.1f}" for g, v in zip(run.groups, c[i])))
    print("    ", " ".join(f"{k} {v:.2f}" for k, v in zip(run.names, run.th[i])))
