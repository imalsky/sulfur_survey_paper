"""Shift of each fitted value when a neighbouring star's light is subtracted, by the linear approximation of the finished fit.

    linear_shift.py PLANET CHANGES.csv ...      (vulcan-retrieval root; CHANGES.csv: group,wl_lo,wl_hi,dppm,escale)

The spectra are linear in the parameters about the posterior mean, the priors Gaussian with their own variance, the free offsets integrated out.
It needs no overlap with the finished posterior, so it holds where reweighting fails. The rule subtracts the light where any shift can pass 0.25 sigma.
"""
import csv
import sys
from argparse import Namespace
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import spotcube
RUN = {"wasp39b": "wasp39b_wide", "wasp96b": "wasp96b_final", "toi1130b": "toi1130b_final", "wasp166b": "wasp166b_final", "wasp107b": "wasp107b_wide", "hatp12b": "hatp12b_wide"}
OFFSET_SD, TOL = 1200e-6 / np.sqrt(12), 1e-5  # the +-600 ppm offset prior; um
for planet, path in zip(sys.argv[1::2], sys.argv[2::2]):
    run, _ = spotcube.load(RUN[planet], Namespace(data=None, add=[], soss=False)); o = run.obs
    good = np.isfinite(run.sig); sg, g, mu = run.sig[good], run.g[good], run.mu[:, good]; lo, hi = o["wl_lo"][good], o["wl_hi"][good]
    ok = np.isfinite(mu).all(1) & np.isfinite(run.iw); mu, th, w = mu[ok], run.th[ok], run.iw[ok] / run.iw[ok].sum()
    P = np.ptp(th, 0) ** 2 / 12; A = np.hstack([np.ones((len(th), 1)), (th - w @ th) / np.sqrt(P)]); s = np.sqrt(w)[:, None]
    J = np.linalg.solve((A * s).T @ (A * s) + 1e-8 * np.eye(A.shape[1]), (A * s).T @ (mu * s))[1:].T
    C = np.diag(sg**2) + sum((OFFSET_SD**2 * np.outer(g == x, g == x) for x in run.groups if x != run.ref), np.zeros((len(sg), len(sg))))
    W = np.linalg.inv(C); S = np.linalg.inv(J.T @ W @ J + np.eye(J.shape[1])); d = np.zeros(len(sg)); n = 0
    for r in csv.DictReader(open(path)):
        q = (g == r["group"]) & (abs(lo - float(r["wl_lo"])) < TOL) & (abs(hi - float(r["wl_hi"])) < TOL)
        if q.sum() == 1: d[q] = float(r["dppm"]) * 1e-6; n += 1
    z = S @ J.T @ W @ d / np.sqrt(np.diag(S))
    print(planet, path.split("/")[-1], f"| {n} bins, largest change {abs(d).max() * 1e6:.0f} ppm |", ", ".join(f"{k} {v:+.2f}" for k, v in zip(run.names, z)))
