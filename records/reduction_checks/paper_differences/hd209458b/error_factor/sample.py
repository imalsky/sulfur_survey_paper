"""sample.py LCKEY OUT VARIANT[,VARIANT] CH[,CH|all]: depth posterior of each variant; baseline terms marginalised with
flat priors, the rest sampled with emcee."""
import json, sys, time
from lib import *

key, out, var, chs = sys.argv[1:5]
L = load(key)
chs = range(len(L["lo"])) if chs == "all" else [int(x) for x in chs.split(",")]
TH = {"rp": (.05, .2), "q1": (0, 1), "q2": (0, 1), "u1": (-1, 1), "u2": (-1, 1), "a": (8., 9.6), "inc": (85.5, 89), "dt0": (-.01, .01),
      "tau": (1e-3, .1), "s1": (-3, 3), "s2": (-3, 3), "c": (-3, 3), "d": (-3, 3), "n1": (-1, 1), "n2": (-1, 1), "n3": (-1, 1), "n4": (-1, 1),
      "w1": (-3, 3), "w2": (-3, 3), "k1": (0, 1), "k2": (-3, 3), "p1": (0, 1), "p2": (0, 1), "m1": (0, 1), "m2": (-1, 1)}
V = {"fix": [], "K": ["q1", "q2"], "U11": ["u1", "u2"], "U33": ["w1", "w2"], "U01": ["p1", "p2"], "K_ai": ["q1", "q2", "a", "inc"],
     "K_aiprior": ["q1", "q2", "a", "inc"], "K_t0": ["q1", "q2", "dt0"], "K_dec": ["q1", "q2"], "K_ramp": ["q1", "q2", "tau"],
     "U11_dec": ["u1", "u2"], "K_c2": ["q1", "q2"], "U11_ai": ["u1", "u2", "a", "inc"], "G01": ["u1", "u2"], "G02": ["u1", "u2"],
     "sqrt": ["s1", "s2"], "log": ["c", "d"], "nl4": ["n1", "n2", "n3", "n4"], "fix_ai": ["a", "inc"], "Kq2wide": ["k1", "k2"],
     "U11_ramp": ["u1", "u2", "tau"], "G01_ramp_dec": ["u1", "u2", "tau"], "Kq2m1": ["m1", "m2"], "Kq2m1_dec": ["m1", "m2"], "Kq2m1_ramp": ["m1", "m2", "tau"]}
START = {"q1": .036, "q2": .2, "u1": .05, "u2": .12, "w1": .05, "w2": .12, "p1": .05, "p2": .12, "a": 8.84, "inc": 86.74, "dt0": 0.,
         "tau": .03, "s1": 0., "s2": .2, "c": .1, "d": .05, "n1": .1, "n2": .1, "n3": 0., "n4": 0., "k1": .036, "k2": .2, "m1": .036, "m2": .2}
WID = {"rp": 1e-4, "a": .02, "inc": .03, "dt0": 1e-5, "tau": .01, "q1": .008, "k1": .008, "m1": .008}
for v in var.split(","):
    par = ["rp"] + V[v]
    lo = np.array([TH[k][0] for k in par], float)
    hi = np.array([TH[k][1] for k in par], float)
    for ch in chs:
        t0 = time.time()
        c = Ch(L, ch)
        if v in ("sqrt", "log", "nl4"):
            c.p.limb_dark = {"sqrt": "squareroot", "log": "logarithmic", "nl4": "nonlinear"}[v]
            c.u0 = np.zeros(4 if v == "nl4" else 2) + .1
            c.p.u = list(c.u0)
            c.m = batman.TransitModel(c.p, c.t, supersample_factor=3, exp_time=c.nb * c.cad)
        cols = [x / np.nanstd(x) for x in c.dec.values()] if v.endswith("_dec") else []
        if v.endswith("_c2"):
            cols = [c.tl**2 * 100]
        Y = c.y / c.sig

        def lp(x):
            if np.any(x < lo) or np.any(x > hi):
                return -np.inf, np.nan
            d = dict(zip(par, x))
            pr = 0.
            if "q1" in d:
                u = fl.q_to_u(d["q1"], d["q2"])
            elif "k1" in d:
                u = fl.q_to_u(d["k1"], d["k2"])
            elif "m1" in d:
                u = fl.q_to_u(d["m1"], d["m2"])
            elif len(par) > 1 and par[1] in ("u1", "w1", "p1", "s1", "c"):
                u = [x[1], x[2]]
            elif "n1" in d:
                u = x[1:5]
            else:
                u = None
            if v[0] == "G":
                pr -= .5 * np.sum((np.array(u) - c.u0)**2) / {"G01": .1, "G02": .2}[v[:3]]**2
            if v == "K_aiprior":
                pr -= .5 * ((d["a"] - 8.84) / .02)**2 + .5 * ((d["inc"] - 86.74) / .04)**2
            T = c.tr(x[0], u, d.get("a", 8.84), d.get("inc", 86.74), d.get("dt0", 0.))
            A = c.design(T, cols + ([np.exp(-c.dt / d["tau"])] if "tau" in d else [])) / c.sig[:, None]
            b = A.T @ Y
            try:
                C = np.linalg.cholesky(A.T @ A)
            except np.linalg.LinAlgError:
                return -np.inf, np.nan
            z = np.linalg.solve(C, b)
            r = pr + .5 * (z @ z) - np.log(np.diag(C)).sum()
            return (r if np.isfinite(r) else -np.inf), .5 * (z @ z - Y @ Y)

        nd = len(par)
        rng = np.random.default_rng(ch)
        np.random.seed(ch)
        nw = max(40, 6 * nd)
        p0 = np.array([.12] + [START[k] for k in par[1:]]) + rng.normal(size=(nw, nd)) * np.array([WID.get(k, .02) for k in par])
        p0 = np.clip(p0, lo + 1e-6, hi - 1e-6)
        ns = 1500 + 700 * nd
        mv = [(emcee.moves.StretchMove(), .4), (emcee.moves.DEMove(), .5), (emcee.moves.DESnookerMove(), .1)]
        s = emcee.EnsembleSampler(nw, nd, lp, moves=mv)
        s.run_mcmc(p0, ns)
        X = s.get_chain(discard=ns // 4, flat=True)
        act = float(np.max(s.get_autocorr_time(quiet=True, discard=ns // 4)))
        dep = X[:, 0]**2 * 1e6
        q = np.percentile(dep, [16, 50, 84])
        bl = s.get_blobs(flat=True).astype(float)
        o = dict(key=key, v=v, ch=ch, wl=float(L["lo"][ch] + L["hi"][ch]) / 2, depth=q[1], e=(q[2] - q[0]) / 2, estd=float(dep.std()),
                 sm=float(c.sm), sig1=float(c.sig1 * 1e6), chi2=float(-2 * np.nanmax(bl)), ndata=len(c.y),
                 med={k: float(np.median(X[:, i])) for i, k in enumerate(par)}, act=act, neff=float(len(X) / act), sec=round(time.time() - t0))
        with open(out, "a") as fh:
            fh.write(json.dumps(o) + "\n")
