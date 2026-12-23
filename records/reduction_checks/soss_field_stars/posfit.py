"""Fit a neighbour's position (dx, dy from the target, px) and one brightness factor k in the deep frame; amp.py's chunks and nuisance terms.

    posfit.py B_DIR VISIT GAIA_ID REFERENCE_VISIT CHUNK_WL_LO CHUNK_WL_HI
"""
import sys
src = open(sys.argv[1] + "/amp.py").read().split('if __name__')[0]
exec(src)
from scipy.optimize import minimize
v, gid, ref, wlo, whi = sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), float(sys.argv[6])
f_ = fr[v]; ids, DX0, DY0 = f_.off[0], f_.off[1], f_.off[2]; i = list(ids).index(gid); x0, y0 = float(DX0[i]), float(DY0[i])
CC = [(a, b) for a, b in CH if wlo < f_.wl1[(a + b) // 2] < whi]
prep = []
for a, b in CC:
    y, p = chunk(P[v], a, b), chunk(P[ref], a, b)
    up = f_.cen[2][(a + b) // 2] - f_.cen[1][(a + b) // 2]
    ok = np.isfinite(y) & np.isfinite(p) & np.isfinite(np.gradient(p)) & (np.abs(U) > 14) & (U > -58) & (U < min(40, (up if np.isfinite(up) else 200) - 24))
    prep.append((a, b, y, p, ok))
def solve(dx, dy, sel=None):
    f_.off[1][i], f_.off[2][i] = dx, dy
    C = prof(f_.image(i)[0], f_.cen[1], f_.F); num = den = 0; rr = []
    for n, (a, b, y, p, ok) in enumerate(prep):
        if sel is not None and n not in sel: continue
        if ok.sum() < 20: continue
        c = np.nan_to_num(np.nanmean(C[a:b], 0)); w = 1 / np.sqrt(y[ok].clip(1e-7) + 2e-5)
        G = np.stack([p, np.gradient(p), np.ones(U.size), U / 50.0], 1)[ok] * w[:, None]; Q, _ = np.linalg.qr(G)
        yy, cc = y[ok] * w, c[ok] * w; yy = yy - Q @ (Q.T @ yy); cc = cc - Q @ (Q.T @ cc)
        num += cc @ yy; den += cc @ cc; rr.append((yy, cc))
    k = num / den if den > 0 else 0.0
    return sum(((yy - k * cc) ** 2).sum() for yy, cc in rr), k, sum((yy**2).sum() for yy, _ in rr), sum(len(yy) for yy, _ in rr)
def best(sel=None):
    g = min(((solve(x0 + a, y0 + b, sel)[0], x0 + a, y0 + b) for a in range(-16, 17, 4) for b in range(-12, 13, 3)))
    r = minimize(lambda q: solve(q[0], q[1], sel)[0], g[1:], method="Nelder-Mead", options=dict(xatol=.05, fatol=1e-9, initial_simplex=[[g[1], g[2]], [g[1] + 2, g[2]], [g[1], g[2] + 1.5]]))
    return r.x, solve(*r.x, sel)
x, (c, k, c0, n) = best(); ch, kh = solve(x0, y0)[:2]
print(f"{v} {gid} ref {ref}: {len(prep)} chunks; start ({x0:.1f}, {y0:.1f}) k {kh:.2f}, residual/no star {ch / c0:.3f}; best ({x[0]:.1f}, {x[1]:.1f}) k {k:.2f}, residual/no star {c / c0:.3f}")
rng = np.random.default_rng(1); J = []
for s in range(12):
    q = rng.integers(0, len(prep), len(prep)); keep = sorted(set(q.tolist())); xb, sb = best(keep); J.append((*xb, sb[1]))
J = np.array(J); print("  scatter over 12 random chunk subsets: dx %.1f dy %.1f k %.2f; median (%.1f, %.1f) k %.2f" % (*J.std(0), *np.median(J, 0)))
