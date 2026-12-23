"""Which standard light-curve term removes the tilt? Fits on 5-minute means, the design matrix averaged the same way."""
src = open("tilt.py").read(); i = src.index("def lsq("); exec(compile(src[:i], "tilt", "exec"))
MIN = 5; m = max(1, int(round(MIN / 1440 / dt))); grp = np.arange(n) // m; G = grp.max() + 1
def ldder(k, sh, j):
    o = list(ld[k]); h = 0.02; f = []
    for sgn in (1, -1):
        u = o.copy(); u[j] += sgn * h; p.rp, p.u = rp[k], u; f.append(batman.TransitModel(p, t - sh, supersample_factor=3, exp_time=dt).light_curve(p))
    return (f[0] - f[1]) / (2 * h) / rp[k] ** 2
def std(v):
    v = np.asarray(v, float).copy(); q = np.isfinite(v) & keep; v[np.logical_not(q)] = np.nanmedian(v[q]); lo, hi = np.percentile(v[q], [.3, 99.7]); v = np.clip(v, lo, hi); return (v - v[q].mean()) / v[q].std()
trace = [std(d[c].values) for c in ("centroid_y", "centroid_sy") if c in d]
xx = x / np.ptp(x[keep])
u = (wl - wl.min()) / np.ptp(wl) - .5
def matern(dtm, a, l): q = np.sqrt(3) * abs(dtm) / l; return a**2 * (1 + q) * np.exp(-q)
def bind(g, M): 
    c = np.bincount(grp[g], minlength=G).astype(float); ok = c > 0.3 * m
    return np.stack([np.bincount(grp[g], M[g, j], minlength=G)[ok] / c[ok] for j in range(M.shape[1])], 1), c[ok], ok
def terms(k, v):
    e = [np.ones(n), xx] + ramp
    if "trace" in v: e += trace
    if "ld" in v: e += [ldder(k, 0, 0), ldder(k, 0, 1)]
    if "quad" in v: e += [xx**2]
    return e
def gls(A, y, C):
    L = np.linalg.cholesky(C); Al, yl = np.linalg.solve(L, A), np.linalg.solve(L, y); N = np.linalg.inv(Al.T @ Al); b = N @ (Al.T @ yl)
    r = yl - Al @ b; return b, np.sqrt(np.diag(N)), -.5 * r @ r - np.log(np.diag(L)).sum() + .5 * np.linalg.slogdet(N)[1]
tm = np.bincount(grp, t, minlength=G) / np.bincount(grp, minlength=G)
# white light: length and amplitude of its correlated noise
Y = np.array([np.where(g, y, np.nan) for g, y, _ in data]); wt = np.array([1 / q**2 for *_, q in data])[:, None]
gw = np.isfinite(Y).any(0); wy = np.nansum(Y * wt, 0) / np.maximum((np.isfinite(Y) * wt).sum(0), 1e-30); sw = 1 / np.sqrt(wt.sum())
M, c, okk = bind(gw, np.stack([dip(nb // 2, 0)] + terms(nb // 2, "") + [wy], 1)); T2 = tm[okk][:, None] - tm[okk][None]
best = max(((gls(M[:, :-1], M[:, -1], np.diag(sw**2 / c) + matern(T2, a * 1e-6, l / 1440))[2], a, l) for a in (0, 10, 20, 30, 45, 60, 90, 130, 200, 300, 450) for l in (8, 15, 30, 60, 120)))
la, ll = best[1], best[2]
print("==", name, det, f"white light correlated noise {la} ppm, {ll} min; trace terms {len(trace)}")
def run(v):
    A_, E_ = [], []; gpa = []
    for sh in [None] + places:
        am, er = [], []
        for k, (g, y, s) in enumerate(data):
            if (k, v) not in cache:
                cols = [dip(k, 0)] + terms(k, v); cache[k, v] = bind(g, np.stack(cols + [y], 1))
            B, c, okk = cache[k, v]
            if sh is not None:
                if (k, sh) not in dc: dc[k, sh] = bind(g, dip(k, sh * dur)[:, None])[0]
                D = np.concatenate([dc[k, sh], B[:, :-1]], 1)
            else: D = B[:, :-1]
            C = np.diag(s**2 / c)
            if "gp" in v:
                T2 = tm[okk][:, None] - tm[okk][None]
                if (k, v, "a") not in cache:
                    L = [(gls(B[:, :-1], B[:, -1], C + matern(T2, a * 1e-6, ll / 1440))[2], a) for a in (0, 10, 20, 35, 50, 70, 100, 150, 220, 320, 500)]
                    cache[k, v, "a"] = max(L)[1]; gpa.append(max(L)[1])
                C = C + matern(T2, cache[k, v, "a"] * 1e-6, ll / 1440)
            b, e, _ = gls(D, B[:, -1], C); am.append(b[0] * 1e6); er.append(e[0] * 1e6)
        A_.append(am); E_.append(er)
    a, e = np.array(A_), np.array(E_); S = []
    for i in range(1, len(a)):
        r = []
        for deg in (1, 2):
            U = np.stack([u**j for j in range(deg + 1)], 1); W = 1 / e[i] ** 2; N = np.linalg.inv(U.T @ (U * W[:, None])); r.append((N @ (U.T @ (a[i] * W)))[deg] / np.sqrt(N[deg, deg]))
        w = 1 / e[i] ** 2; mm = (w * a[i]).sum() / w.sum(); r.append(np.sqrt((((a[i] - mm) / e[i]) ** 2).sum() / (nb - 1))); S.append(r)
    S = np.array(S); far = np.abs(places) >= 1; rm = lambda q: np.sqrt((q**2).mean()) if len(q) else np.nan
    d0 = a[0] - ref[0] if ref else np.zeros(nb); w = 1 / e[0] ** 2; N = np.polyfit(u, d0, 1, w=1 / e[0])[0]
    if not ref: ref.append(a[0])
    print(f"  {v or 'base':9s} slope rms {rm(S[:,0]):.2f} (near the transit {rm(S[np.logical_not(far),0]):.2f}, clear of it {rm(S[far,0]):.2f}) curve {rm(S[:,1]):.2f} score {S[:,2].mean():.2f} | depth error {np.median(e[0]):.0f} ppm; tilt of the real spectrum against base {N:+.0f} ppm" + (f"; GP on in {np.mean(np.array(gpa) > 0):.0%} of bins, median {np.median(gpa):.0f} ppm" if gpa else ""))
cache, dc, ref = {}, {}, []
for v in ["", "ld", "quad", "gp"] + (["trace", "trace ld"] if trace else []): run(v)
