"""(i) Combined Stagger/Kurucz shape amplitude; (ii) post hoc: the a1 prior widened; (iii) exact nonlinear injection check."""
import glob
import json
import re

import numpy as np
from core import CONTROL, FLAGGED, HERE, OTHER, Fit, grids, load
from scipy.stats import chi2
import t4_rules as T4

rows = []
for f in sorted(glob.glob(f"{HERE}/t3b_[0-3].log")):
    for ln in open(f):
        m = re.match(r"(\S+)\s+(\S+)\s+(\d+) beta", ln)
        for g in ("stag", "kuru"):
            q = re.search(rf"{g} A \S+ shape-only ([+-][\d.]+)\+-([\d.]+)", ln)
            if m and q:
                rows.append((m[1], m[2], int(m[3]), g, float(q[1]), float(q[2])))
new = [k[0] + k[1] for k in FLAGGED]
for g in ("stag", "kuru"):
    for nm, sel in (("all", lambda r: True), ("Teff<5100", lambda r: r[2] < 5100), ("Teff>5400", lambda r: r[2] > 5400),
                    ("not the five flagged", lambda r: r[0] + r[1] not in new), ("3.8-5.2 um detectors", lambda r: "F444W" in r[0] or r[1] == "nrs2")):
        q = np.array([r[4:] for r in rows if r[3] == g and sel(r)])
        w = q[:, 1] ** -2
        m = (w * q[:, 0]).sum() / w.sum()
        c = (w * (q[:, 0] - m) ** 2).sum()
        print(f"{g} shape amplitude {nm:22s} n {len(q):2d} mean {m:+.2f}+-{w.sum() ** -0.5:.2f} chi2 {c:.1f} p {chi2.sf(c, len(q) - 1):.3f};"
              f" chi2(A=0) {(w * q[:, 0] ** 2).sum():.1f} chi2(A=1) {(w * (q[:, 0] - 1) ** 2).sum():.1f}", flush=True)
G = grids()
P0 = json.load(open(f"{HERE}/prior.json"))
for key in FLAGGED + OTHER[1:3] + CONTROL[:4]:
    f = Fit(load(key))
    s = f"{key[0]} {key[1]}:"
    for k in (1, 2, 4):
        T4.PRIOR = {q: list(np.array(v) * k) for q, v in P0.items()}
        R = T4.Rules(f, G[key], np.random.default_rng(11))
        L, S = R.L, f.s[:, 0, None] * R.A
        W, V = R.post[0]
        ab = R.M[0] @ f.du[0]
        bias = []
        for n in ("stagger", "kurucz_tri"):
            dU = R.dU[n]
            sig = -np.einsum("jit,ij->it", R.Z, dU)  # linear; the sign of shape is flux deficit
            d0, a1, _, _ = R.project(-sig if False else sig)
            bias.append(((L @ d0), L @ (d0 + S @ (W @ a1))))
        eq, eh = np.sqrt(L @ R.Cq @ L), np.sqrt(L @ R.Chonest @ L)
        v = L @ S @ V @ S.T @ L
        s += f"\n   prior x{k}: dslope {L @ S @ (W @ ab):+.0f}, err {eq:.0f}->{np.sqrt(eq**2 + v):.0f} (honest {eh:.0f}->{np.sqrt(eh**2 + v):.0f}); bias stagger {bias[0][0]:+.0f}->{bias[0][1]:+.0f}, kurucz {bias[1][0]:+.0f}->{bias[1][1]:+.0f}"
    print(s, flush=True)
