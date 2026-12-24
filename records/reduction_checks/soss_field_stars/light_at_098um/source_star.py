"""Is the light at WASP-39b's 0.98 um a zeroth order? One shift from a star's offset to its zeroth order must place stars at all three known blobs."""
import sys; sys.path.insert(0, sys.argv[1]); sys.argv[1:] = []
from geom import *
B = [("WASP-39b", 1897, 27), ("WASP-39b", 840, None), ("WASP-96b", 790, None)]
S = {}
for v in ("WASP-39b", "WASP-96b"):
    q = header(v)
    if q is None:
        # raw files deleted: the angle that gives the field star's header offset kept in targets.toml, (-944.8, -46.0) px
        best = []
        for pa in np.arange(0, 360, 0.05):
            ids, x, y, r, t = offsets(v, pa, 2022.57); k = ids.index("3643098772089343104"); best.append((np.hypot(x[k] + 944.8, y[k] + 46.0), pa))
        q = (min(best)[1], 2022.57, min(best)[0])
    print(v, q)
    ids, x, y, r, t = offsets(v, q[0], q[1]); rp = r["phot_rp_mean_mag"]; S[v] = [(ids[i], x[i], y[i], rp[i] if np.isfinite(rp[i]) else r["phot_g_mean_mag"][i]) for i in range(len(ids)) if i != t]
    print(len(ids), "Gaia stars, host RP", rp[t])
import itertools
out = []
for a in S["WASP-39b"]:
    X = 1897 - a[1]; Y = 27 - a[2]
    if not 1500 < X < 3500: continue
    b = min(S["WASP-39b"], key=lambda q: abs(q[1] + X - 840) + (0 if -60 < q[2] + Y < 200 else 1e4)); c = min(S["WASP-96b"], key=lambda q: abs(q[1] + X - 790) + (0 if -60 < q[2] + Y < 200 else 1e4))
    out.append((abs(b[1] + X - 840) + abs(c[1] + X - 790), X, Y, a, b[1] + X, b[2] + Y, b[3], c[1] + X, c[2] + Y, c[3]))
for o in sorted(out, key=lambda q: q[0])[:12]: print("miss %.0f px: shift (%.0f, %.0f), star %s RP %.1f; other WASP-39b at col %.0f row %.0f RP %.1f; WASP-96b col %.0f row %.0f RP %.1f" % (o[0], o[1], o[2], o[3][0], o[3][3], *o[4:]))
