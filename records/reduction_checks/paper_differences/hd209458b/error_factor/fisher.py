"""Linear-regime (unbounded, Gaussian) depth-error factor of each added free parameter, both filters, 3 channels."""
import sys; from lib import *
for key in ("444xue", "322prod"):
    L = load(key); print(key, len(L["lo"]), "channels", L["lo"][0], L["hi"][-1], [k for k in L])
    for ch in (0, len(L["lo"]) // 2, len(L["lo"]) - 1):
        c = Ch(L, ch); u = c.u0
        def D(k, h):
            kw = dict(rp=.12, u=u.copy(), a=8.84, inc=86.74, dt0=0.); lo = dict(kw, u=u.copy())
            if k in ("u1", "u2"): i = int(k[1]) - 1; kw["u"][i] += h; lo["u"][i] -= h
            else: kw[k] += h; lo[k] -= h
            return (c.tr(**kw) - c.tr(**lo)) / (2 * h)
        T = c.tr(); B = {"rp": D("rp", 1e-3), "c0": T, "c1": T * c.tl, "c2": T * c.tl**2, "u1": D("u1", .02), "u2": D("u2", .02), "a": D("a", .02), "inc": D("inc", .02), "dt0": D("dt0", 3e-4)}
        for k in c.dec: B[k] = c.dec[k] / np.nanstd(c.dec[k])
        for tau in (.005, .01, .02, .04): B[f"r{tau}"] = np.exp(-c.dt / tau)
        def err(ks, pri={}):
            A = np.stack([B[k] / c.sig for k in ks], 1); F = A.T @ A
            for k, v in pri.items(): F[ks.index(k), ks.index(k)] += 1 / v**2
            return 2 * .12 * 1e6 * np.sqrt(np.linalg.inv(F)[0, 0])
        b = ["rp", "c0", "c1"]; e0 = err(b); q = b + ["u1", "u2"]; e1 = err(q); dec = [k for k in c.dec]
        out = {"u1": err(b + ["u1"]), "u12": e1, "u12+a,i": err(q + ["a", "inc"]), "u12+a,i,t0": err(q + ["a", "inc", "dt0"]), "u12+a,i prior": err(q + ["a", "inc"], {"a": .02, "inc": .04}),
               "u12+t0": err(q + ["dt0"]), "u12+dec": err(q + dec) if dec else np.nan, "u12+c2": err(q + ["c2"]), "fix+a,i": err(b + ["a", "inc"])}
        for tau in (.005, .01, .02, .04): out[f"u12+ramp{tau}"] = err(q + [f"r{tau}"])
        print(f"ch {ch} wl {L['lo'][ch]:.3f} u {np.round(u,3)} sig1 {c.sig1*1e6:.0f} sm {c.sm:.3f} fixed {e0:.1f} | " + " ".join(f"{k} {v/e0:.3f}" for k, v in out.items()))
