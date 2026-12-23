"""fast.py LCKEY OUT VARIANTS [CH,CH]: as sample.py, vectorised over walkers. The quadratic-law transit is exact in (u1,u2) from three
batman curves and quadratic in rp from three nodes (0.115, 0.12, 0.125). Baseline terms marginalised with flat priors."""
import json, sys
from lib import *
key, out, var = sys.argv[1:4]; L = load(key); S = L["trim"] - TRIM[key[0]] if False else 0
chs = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else range(len(L["lo"]))
RN = np.array([.115, .12, .125])
def basis(c):
    G = []
    for r in RN:
        f = lambda u: (1 - c.tr(r, u)) * (1 - u[0] / 3 - u[1] / 6)
        a0 = f([0., 0.]); G.append([a0, (f([.3, 0.]) - a0) / .3, (f([0., .3]) - a0) / .3])
    return np.array(G)                                           # rp node, u term, time
def T(G, rp, u1, u2):
    l = np.stack([(rp - RN[1]) * (rp - RN[2]) / ((RN[0] - RN[1]) * (RN[0] - RN[2])), (rp - RN[0]) * (rp - RN[2]) / ((RN[1] - RN[0]) * (RN[1] - RN[2])),
                  (rp - RN[0]) * (rp - RN[1]) / ((RN[2] - RN[0]) * (RN[2] - RN[1]))], 1)
    U = np.stack([np.ones_like(u1), u1, u2], 1) / (1 - u1 / 3 - u2 / 6)[:, None]
    return 1 - np.einsum("wr,wk,rkt->wt", l, U, G, optimize=True)
# variant: (LD kind, ramp, dec, power of time, tau range)
V = {"fix": ("fix",), "K": ("K",), "Kq2m1": ("Km",), "U11": ("U",), "G01": ("G.1",), "K_dec": ("K", 0, 1), "Kq2m1_dec": ("Km", 0, 1), "K_ramp": ("K", 1), "Kq2m1_ramp": ("Km", 1),
     "G01_ramp_dec": ("G.1", 1, 1), "K_c2": ("K", 0, 0, 2), "K_ramp_dec": ("K", 1, 1), "fix_ramp": ("fix", 1), "K_beanramp": ("K", 1, 0, 1, (5 / 1440, 140 / 1440)), "K_ramp_shorttau": ("K", 1, 0, 1, (1e-3, .02))}
for ch in chs:
    c = Ch(L, ch); G = basis(c); w = 1 / c.sig; Y = c.y * w
    dec = [x / np.nanstd(x) for x in c.dec.values()]
    for v in var.split(","):
        ld, ramp, dc, pw, tr = (V[v] + (0, 0, 1, (1e-3, .1))[len(V[v]) - 1:])[:5]
        fx = [np.ones_like(c.tl), c.tl * 10] + ([c.tl**2 * 100] if pw > 1 else []) + (dec if dc else [])
        nld = 0 if ld == "fix" else 2; nd = 1 + nld + ramp; nw = 64
        def lp(X):
            rp = X[:, 0]; ok = (rp > .05) & (rp < .2); pr = np.zeros(len(X)); u1 = np.full(len(X), c.u0[0]); u2 = np.full(len(X), c.u0[1])
            if nld:
                a, b = X[:, 1], X[:, 2]
                if ld[0] == "K":
                    ok &= (a > 0) & (a < 1) & (b > (-1 if ld == "Km" else 0)) & (b < 1); u1, u2 = fl.q_to_u(np.clip(a, 1e-12, None), b)
                else:
                    ok &= (abs(a) < 1) & (abs(b) < 1); u1, u2 = a, b
                    if ld[0] == "G": pr = -.5 * ((a - c.u0[0])**2 + (b - c.u0[1])**2) / float(ld[1:])**2
            if ramp: tau = X[:, -1]; ok &= (tau > tr[0]) & (tau < tr[1])
            r = np.full(len(X), -np.inf)
            if not ok.any(): return r
            M = T(G, rp[ok], u1[ok], u2[ok]) * w; F = np.repeat(np.stack(fx)[None], ok.sum(), 0)
            if ramp: F = np.concatenate([F, np.exp(-c.dt / tau[ok][:, None])[:, None]], 1)
            A = F * M[:, None]; C = A @ A.transpose(0, 2, 1); b = A @ Y
            z = np.linalg.solve(C, b[..., None])[..., 0]; sg, ldet = np.linalg.slogdet(C)
            r[ok] = pr[ok] + .5 * (z * b).sum(1) - .5 * ldet; return r
        rng = np.random.default_rng(ch); np.random.seed(ch)
        p0 = np.concatenate([.12 + 1e-4 * rng.normal(size=(nw, 1))] + ([np.clip(.036 + .008 * rng.normal(size=(nw, 1)), 1e-3, 1), rng.uniform(.05, .4, (nw, 1))] if ld[0] == "K" else []) + ([.05 + .02 * rng.normal(size=(nw, 1)), .12 + .03 * rng.normal(size=(nw, 1))] if ld[0] in "UG" else []) + ([rng.uniform(tr[0] * 1.2, tr[1] * .9, (nw, 1))] if ramp else []), 1)
        s = emcee.EnsembleSampler(nw, nd, lp, vectorize=True, moves=[(emcee.moves.StretchMove(), .4), (emcee.moves.DEMove(), .5), (emcee.moves.DESnookerMove(), .1)])
        s.run_mcmc(p0, 5000); X = s.get_chain(discard=1000, flat=True); act = float(np.max(s.get_autocorr_time(quiet=True, discard=1000))); d = X[:, 0]**2 * 1e6; q = np.percentile(d, [16, 50, 84])
        o = dict(key=key, v=v, ch=ch, wl=float(L["lo"][ch] + L["hi"][ch]) / 2, depth=q[1], e=(q[2] - q[0]) / 2, elo=q[1] - q[0], ehi=q[2] - q[1], estd=float(d.std()), sm=float(c.sm), sig1=float(c.sig1 * 1e6), med=np.median(X, 0).tolist(), act=act, neff=len(X) / act)
        open(out, "a").write(json.dumps(o) + "\n")
