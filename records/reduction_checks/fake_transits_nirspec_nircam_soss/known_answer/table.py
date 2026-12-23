"""Tables of inject.py against rule.txt: table.py INJECT.pkl"""
import pickle
import sys
import numpy as np
from scipy.stats import norm
out, scores = pickle.load(open(sys.argv[1], "rb")); SCH = ("independent", "matrix", "raw", "shrunk", "scaled"); PAR = ("O/H", "C/O", "S/O", "Kzz")
nm = np.array([r[0] for r in out]); sc, pa = (np.array([r[k] for r in out]) for k in (1, 2)); p2, sd, act, vn, e = (np.array([r[k] for r in out]) for k in range(4, 9))
rng = np.random.default_rng(0)
GR = {"NIRCam only": ["gj3470b_full", "hd189733b_wide+hd189733b_more", "hd209458b_all_nautilus_partial2", "wasp80b_full"], "with SOSS": ["wasp107b_wide", "wasp39b_wide", "hatp12b_wide", "wasp166b_final", "wasp96b_final", "toi1130b_final"]}
GR["NIRSpec only"] = [x for x in dict.fromkeys(nm) if x not in sum(GR.values(), [])]; GR["NIRCam or SOSS"] = GR["NIRCam only"] + GR["with SOSS"]
def cover(q, z): return np.mean(norm.cdf((z * sd[q] - e[q]) / vn[q]) - norm.cdf((-z * sd[q] - e[q]) / vn[q]))
for G, L in GR.items():
    print("==", G, len(L), "planets"); q0 = np.isin(nm, L) & (sc == 0)
    for a, s in enumerate(SCH):
        q = np.isin(nm, L) & (sc == a); par = ", ".join(f"{PAR[p]} {np.sqrt(p2[q & (pa == p)].mean()):.2f}" for p in range(4))
        print(f"  {s:12s} rms pull {np.sqrt(p2[q].mean()):.2f} ({par}); inside 1 sigma {cover(q, 1):.0%}, 2 sigma {cover(q, 2):.0%}; reported error x{np.exp(np.mean(np.log(sd[q] / sd[q0]))):.2f}, actual error x{np.sqrt(np.mean((act[q] / sd[q0]) ** 2) / np.mean((act[q0] / sd[q0]) ** 2)):.3f}")
    r = {(x, a): p2[(nm == x) & (sc == a)].mean() for x in L for a in range(5)}; b = []
    for _ in range(4000):
        k = rng.choice(L, len(L)); d = [abs(np.log(np.sqrt(np.mean([r[x, a] for x in k])))) for a in (0, 1, 3)]; b.append((d[1] < d[0], d[2] < d[0]))
    print(f"  closer to 1: matrix {np.mean(b, 0)[0]:.1%}, shrunk {np.mean(b, 0)[1]:.1%} of bootstraps; independent -> matrix by planet:", ", ".join(f"{x.split('_')[0]} {np.sqrt(r[x, 0]):.2f}->{np.sqrt(r[x, 1]):.2f}/{np.sqrt(r[x, 3]):.2f}" for x in L))
print("== log probability of the dip spectra less that of independent bins, per dip")
S = {(f, i, s): v for k, s, f, i, v in scores}
for k in ("NIRCam", "SOSS", "NIRSpec"):
    fs = sorted({r[2] for r in scores if r[0] == k}); D = {s: {f: np.mean([S[ff, i, s] - S[ff, i, "independent"] for (ff, i, ss) in S if ff == f and ss == s]) for f in fs} for s in SCH[1:]}
    m = list(D["matrix"].values()); bs = [np.mean(rng.choice(m, len(m))) for _ in range(4000)]
    print(f"  {k}: matrix {np.mean(m):+.2f} (95 % {np.percentile(bs, 2.5):+.2f} to {np.percentile(bs, 97.5):+.2f}), raw {np.mean(list(D['raw'].values())):+.2f}, shrunk {np.mean(list(D['shrunk'].values())):+.2f}, scaled {np.mean(list(D['scaled'].values())):+.2f} |", ", ".join(f"{f.replace('_nrcalong', '')} {v:+.1f}" for f, v in D["matrix"].items()), "|| shrunk", ", ".join(f"{f.replace('_nrcalong', '')} {v:+.1f}" for f, v in D["shrunk"].items()))
