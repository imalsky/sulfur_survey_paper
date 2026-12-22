"""Apply rules a1, a2, b, c to the real spectra, then inject transits of known limb darkening and score every rule."""
import json
import pickle
import sys

import numpy as np
from core import CONTROL, FLAGGED, HERE, OTHER, Fit, delta_u, dshape, grids, load, slope_row

NB, ND = 400, 300
G = grids()
PRIOR = json.load(open(f"{HERE}/prior.json"))
GRIDS = ("stagger", "kurucz_tri", "mps2_tri")


class Rules:
    """Linear estimators of one detector; each rule maps residual projections to a depth shift and a covariance."""

    def __init__(s, f, g, rng):
        s.f, nb = f, len(f.x)
        s.A = np.c_[np.ones(nb), f.x]
        s.L = slope_row(f.v.w, f.err)
        s.M, s.K = [], None
        for j in (0, 1):
            W = 1 / f.eu[j] ** 2
            s.M.append(np.linalg.solve(s.A.T @ (s.A * W[:, None]), s.A.T * W))
        s.dU = {n: delta_u(g, n) for n in GRIDS}
        s.Z = np.zeros((2, *f.res.shape))
        K, n = np.zeros(f.res.shape), 0.0
        for i in range(nb):
            ok = f.ok[i]
            t = f.t[ok]
            X = f.v.design(t, f.dep[i] * 1e-6, f.v.ld[i], f.r1[i])
            for j in (0, 1):
                s.Z[j, i, ok] = dshape(f.v, t, f.dep[i] * 1e-6, f.v.ld[i], j)
            z = s.dU["stagger"][i] @ s.Z[:, i, ok]
            z = z - X @ (np.linalg.pinv(X) @ z)
            s2 = f.res[i][ok].var()
            K[i, ok] = z / s2
            n += z @ z / s2
        s.K = K / n
        draws = [s.project(r) for r in f.noise(NB, rng)]
        s.Cab = [np.cov(np.array([d[1 + j] for d in draws]).T) for j in (0, 1)]
        s.vA = np.var([d[3] for d in draws])
        D = np.array([d[0] for d in draws])
        s.Chonest = np.cov(D.T)  # noisy but only used through s.L, one number
        s.Cq = np.diag(f.err**2)
        s.post = []
        for j in (0, 1):
            L0 = np.diag(1 / np.array(PRIOR[f"u{j + 1}"]) ** 2)
            V = np.linalg.inv(np.linalg.inv(s.Cab[j]) + L0)
            s.post.append((V @ np.linalg.inv(s.Cab[j]), V))
        s.sysb = sum(np.outer(d, d) for d in (s.shift(x) for x in s.dU.values())) / len(s.dU)

    def shift(s, dU):
        """Depth change when the coefficients move by dU."""
        return (s.f.s * dU).sum(1)

    def project(s, r):
        f = s.f
        return ((f.pd * r).sum(1), s.M[0] @ (f.pu[0] * r).sum(1), s.M[1] @ (f.pu[1] * r).sum(1), (s.K * r).sum())

    def apply(s, r):
        """Per rule: depth change against the fixed-LD depths of residuals r, and the covariance added."""
        d0, a1, a2, A = s.project(r)
        out = {"fixed": (d0, 0), "b": (d0, s.sysb)}
        for j, ab in ((0, a1), (1, a2)):
            W, V = s.post[j]
            S = f_s = s.f.s[:, j, None] * s.A
            out[f"a{j + 1}"] = (d0 + S @ (W @ ab), f_s @ V @ S.T)
        w = 1 / (1 + s.vA)
        c = s.shift(s.dU["stagger"])
        out["c"] = (d0 + c * A * w, np.outer(c, c) * w * s.vA)
        return out


def main():
    keys = FLAGGED + OTHER + CONTROL
    for key in keys[int(sys.argv[1]) :: int(sys.argv[2])]:
        rng = np.random.default_rng(11)
        f = Fit(load(key))
        R = Rules(f, G[key], rng)
        L = R.L
        eq, eh = np.sqrt(L @ R.Cq @ L), np.sqrt(L @ R.Chonest @ L)
        real = R.apply(f.res)
        rec = {"key": key, "slope": L @ f.dep, "eq": eq, "eh": eh, "w": f.v.w, "err": f.err, "dep": f.dep, "rules": {}, "inj": {},
               "wapply": {k: v for k, v in real.items()}}
        print(f"== {key[0]} {key[1]}: slope {L @ f.dep:+.1f}, error quoted {eq:.1f}, block bootstrap {eh:.1f} ppm/um", flush=True)
        for k, (d, C) in real.items():
            ds = L @ d
            v = L @ C @ L if np.ndim(C) else 0.0
            pe = np.median(np.sqrt(np.diag(R.Cq) + (np.diag(C) if np.ndim(C) else 0)) / f.err)
            rec["rules"][k] = (ds, np.sqrt(eq**2 + v), np.sqrt(eh**2 + v), pe, d.mean())
            print(f"   {k:5s} dslope {ds:+6.1f}  mean {np.average(d, weights=f.err**-2):+6.1f}  slope err quoted {np.sqrt(eq**2 + v):5.1f} (x{np.sqrt(eq**2 + v) / eq:.2f})"
                  f" honest {np.sqrt(eh**2 + v):5.1f}  bin err x{pe:.2f}", flush=True)
        raw = np.array([R.M[j] @ f.du[j] for j in (0, 1)])
        T = {"correct": np.zeros((len(f.x), 2)), "stagger": R.dU["stagger"], "kurucz": R.dU["kurucz_tri"],
             "tilt": np.c_[R.A @ raw[0], np.zeros(len(f.x))]}
        for tn, dU in T.items():
            sig = np.zeros(f.res.shape)
            for i in range(len(f.x)):  # exact difference of the two light curves at the injected depth
                ok = f.ok[i]
                rp = np.sqrt(f.dep[i] * 1e-6)
                sig[i, ok] = f.v.shape(f.t[ok], rp, f.v.ld[i]) - f.v.shape(f.t[ok], rp, f.v.ld[i] + dU[i])
            for nn, sh in (("block", False), ("shift", True)):
                E = {k: [] for k in real}
                for r in f.noise(ND, rng, shift=sh):
                    for k, (d, _) in R.apply(sig + np.where(f.ok, r, 0)).items():
                        E[k].append(L @ d)
                s = []
                for k in real:
                    e = np.array(E[k])
                    q, h = rec["rules"][k][1], rec["rules"][k][2]
                    rec["inj"][(tn, nn, k)] = (e.mean(), e.std(), np.mean(np.abs(e) < q), np.mean(np.abs(e) < h))
                    s.append(f"{k} {e.mean():+.1f}+-{e.std():.1f} [{np.mean(np.abs(e) < q):.2f},{np.mean(np.abs(e) < h):.2f}]")
                print(f"   inj {tn:8s}{nn:6s} " + " | ".join(s), flush=True)
        pickle.dump(rec, open(f"{HERE}/rules_{key[0]}_{key[1]}.pkl", "wb"))


if __name__ == "__main__":
    main()
