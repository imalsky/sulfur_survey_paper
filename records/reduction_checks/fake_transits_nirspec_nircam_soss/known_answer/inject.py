"""Known truth plus real noise, recovered by the linear approximation of each finished fit, with and without the error matrix (rule.txt).

    inject.py DIPS_DIR [all|far|null]    (vulcan-retrieval root, JAX_PLATFORMS=cpu; far: only dips clear of the transit; null: white noise in place of the dips)
"""
import pickle
import sys
from argparse import Namespace
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import spotcube
HERE, CASE = sys.argv[1] + "/", (sys.argv + ["all"])[2]
C_ = "nrcalong"
def nir(p, *g): return {x: [f"{p}_{x}_{C_}"] for x in g}
def spec(p, *g): return {x: [f"{p}_{'nrs1' if x == 'G395M' else x.lower()}"] for x in g}
def soss(p, *o): return {"NIRISS": [f"{p}_SOSS_order{k}" for k in o]}
RUNS = {
 "gj3470b_full": nir("GJ3470b", "F322W2", "F444W"), "hd189733b_wide+hd189733b_more": nir("HD189733b", "F322W2", "F444W"),
 "hd209458b_all_nautilus_partial2": nir("HD209458b", "F322W2", "F444W"), "wasp80b_full": nir("WASP-80b", "F322W2", "F444W"),
 "wasp107b_wide": {**soss("WASP-107b", 1, 2), **nir("WASP-107b", "F322W2", "F444W"), **spec("WASP-107b_G395H", "NRS1")},
 "wasp39b_wide": {**soss("WASP-39b", 1, 2), **nir("WASP-39b", "F322W2"), **spec("WASP-39b", "NRS1", "NRS2")},
 "hatp12b_wide": {**soss("HAT-P-12b", 1, 2), **spec("HAT-P-12b", "G395M")}, "wasp166b_final": {**soss("WASP-166b", 1), **spec("WASP-166b", "G395M")},
 "wasp96b_final": {**soss("WASP-96b", 1, 2), **spec("WASP-96b", "NRS1", "NRS2")}, "toi1130b_final": {**soss("TOI-1130b", 1, 2), **spec("TOI-1130b", "NRS1", "NRS2")},
 "hatp1b_full": spec("HAT-P-1b", "NRS1", "NRS2"), "hatp26b_full": spec("HAT-P-26b", "NRS1", "NRS2"), "hatp30b_full": spec("HAT-P-30b", "NRS1", "NRS2"),
 "ngts2b_full": spec("NGTS-2b", "NRS1", "NRS2"), "wasp15b_full": spec("WASP-15b", "NRS1", "NRS2")}
def kind(f): return "NIRCam" if C_ in f else "SOSS" if "order" in f else "NIRSpec"
PAR, OFF, SCH = ["lnZ", "c_o", "s_o", "lnKzz"], 1200e-6 / np.sqrt(12), ("independent", "matrix", "raw", "shrunk", "scaled")
MIE = "lnZ c_o lnKzz s_o lnM Tirr log10kappa log10gamma Tint lnR0 log10kappa_cloud cloud_alpha log10X_mie log10r_mie".split()  # an unfinished run stores no names; the order is its config's
SCALE = 1.2  # the one factor of the "scaled" column
rng = np.random.default_rng(3)
def logp(n, C):
    """ln probability of a dip spectrum, a constant offset integrated out."""
    W = np.linalg.inv(C); o = np.ones(len(n)); v = W @ o; M = W - np.outer(v, v) / (o @ v)
    return -.5 * n @ M @ n - .5 * np.linalg.slogdet(C)[1] - .5 * np.log(o @ v)
out, scores = [], []
for name, maps in RUNS.items():
    run, _ = spotcube.load(name, Namespace(data=None, add=[], soss=False)); o = run.obs
    good = np.isfinite(run.sig); wl = ((o["wl_lo"] + o["wl_hi"]) / 2)[good]; sg, g, mu = run.sig[good], run.g[good], run.mu[:, good]
    ok = np.isfinite(mu).all(1) & np.isfinite(run.iw); mu, th, w = mu[ok], run.th[ok], run.iw[ok] / run.iw[ok].sum()
    P = np.ptp(th, 0) ** 2 / 12; A = np.hstack([np.ones((len(th), 1)), (th - w @ th) / np.sqrt(P)]); s = np.sqrt(w)[:, None]
    B = np.linalg.solve((A * s).T @ (A * s) + 1e-8 * np.eye(A.shape[1]), (A * s).T @ (mu * s)); J = B[1:].T  # depth per prior width
    miss = np.sqrt((w[:, None] * (mu - A @ B) ** 2).sum(0)) / sg
    src = {}
    for gr, fs in maps.items():
        free = g == gr
        for f in fs:
            z = np.load(f"{HERE}dips_{f}.npz"); q = np.flatnonzero(free)
            keep = abs(z["places"]) >= (.99 if CASE == "far" else 0)
            if not len(q): continue
            j = np.array([np.argmin(abs(z["wl"] - v)) for v in wl[q]]); near = abs(z["wl"][j] - wl[q]) / wl[q] < .004
            j, k = np.unique(j[near], return_index=True); q = q[near][k]
            if len(q): free[q] = False; src[f] = q, j, {k: z[k][keep] if CASE != "null" or k != "z" else rng.standard_normal(z["z"].shape) for k in ("z", "smo", "raw", "shr")}
    Cfix = sum((OFF**2 * np.outer(g == x, g == x) for x in run.groups if x != run.ref), np.zeros((len(wl), len(wl))))
    npl = max(len(v[2]["z"]) for v in src.values()); names = MIE if run.names[0] == "p0" else run.names; idx = [names.index(p) for p in PAR]
    for rep in range(4):
        order = {f: rng.permutation(len(v[2]["z"])) for f, v in src.items()}
        for i in range(npl):
            n, white = np.zeros(len(wl)), np.ones(len(wl), bool); pick = {f: order[f][i % len(order[f])] for f in src}
            for f, (q, j, z) in src.items(): n[q] = z["z"][pick[f]][j] * sg[q]; white[q] = False
            for a, sch in enumerate(SCH):
                C = np.diag(sg**2)
                for f, (q, j, z) in src.items():
                    if sch == "scaled": R = SCALE**2 * np.eye(len(j))
                    elif sch == "independent": R = np.eye(len(j))
                    else: R = z[{"matrix": "smo", "raw": "raw", "shrunk": "shr"}[sch]][pick[f]][np.ix_(j, j)]
                    C[np.ix_(q, q)] = R * np.outer(sg[q], sg[q])
                    if rep == 0 and i < len(z["z"]): scores.append((kind(f), sch, f, i, logp(n[q], C[np.ix_(q, q)])))
                W = np.linalg.inv(C + Cfix); S = np.linalg.inv(J.T @ W @ J + np.eye(J.shape[1])); K = S @ J.T @ W; D = np.eye(len(S)) - K @ J
                e = K @ n; v = (D**2).sum(1) + K[:, white] ** 2 @ sg[white] ** 2 + np.einsum("ij,jk,ik->i", K, Cfix, K)  # real noise; the rest in expectation
                for p, h in enumerate(idx): out.append((name, a, p, i, (e[h] ** 2 + v[h]) / S[h, h], np.sqrt(S[h, h]), np.sqrt(e[h] ** 2 + v[h]), np.sqrt(v[h]), e[h]))
    print(f"{name:34s} linear misfit of the spectra, median {np.median(miss):.2f} of an error | bins {[(f, len(v[0])) for f, v in src.items()]} | white-noise bins {white.sum()}", flush=True)
pickle.dump((out, scores), open(HERE + "inject_" + CASE + ".pkl", "wb"))
