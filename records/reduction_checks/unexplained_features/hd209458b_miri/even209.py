"""HD 209458b's MIRI visit, broad bands in 60 s bins: depth and fit quality of each baseline, and what a fit of all bands at once says about an even change."""
exec(open("trunc.py").read().split('if __name__')[0]); np.seterr(all="ignore")
L = lib.load("HD209458b"); o = L["orb"]; o["t0"] += np.round((np.median(L["t"]) - o["t0"]) / o["per"]) * o["per"]; T0 = o["t0"]; c1 = T0 - 3.10 / 48; n = 47
def fitb(T, Y, ld, shape, r=None):
    p = lib.batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = T0, o["per"], .12, o["a"], o["inc"], o["ecc"], o["w"]; p.limb_dark, p.u = "quadratic", list(ld); bm = lib.batman.TransitModel(p, T, supersample_factor=3, exp_time=60 / 86400); u = T - T[0]; v = (u - u.mean()) / np.ptp(u); d = np.diff(Y[T < c1]); s = np.std(d) / 2**.5; rp = .12
    for _ in range(6):
        p.rp = rp; m = bm.light_curve(p); p.rp = rp + 1e-4; dm = (bm.light_curve(p) - m) / 1e-4; B = [m] + [m * v**k for k in range(1, 1 + {"lin": 1, "quad": 2, "cub": 3}[shape])]
        if r: B.append(m * np.exp(-r * u))
        A = np.array(B + [dm]).T; q, *_ = np.linalg.lstsq(A, Y, rcond=None); rp = rp + q[-1] / q[0]
    res = Y - A @ q; cov = np.linalg.inv(A.T @ A) * s**2; b8 = res[:len(res) // 8 * 8].reshape(-1, 8).mean(1); return rp**2 * 1e6, 2e6 * rp * cov[-1, -1]**.5, res @ res / s**2, len(Y) - A.shape[1], b8.std() / s * 8**.5, s
R_ = np.geomspace(2, 100, 25)
for lo, hi in ((5, 10), (5, 6), (6, 7.5), (7.5, 9), (9, 10)):
    t, y, ld, ix = series(L, lo, hi); N = len(t) // n; T, Y = t[:N * n].reshape(N, n).mean(1), np.median(y[:N * n].reshape(N, n), 1); print(f"\n{lo}-{hi} um, {N} bins, first contact {24 * (c1 - T[0]):.1f} h after the start")
    for cut in (0, .5, 1, 2):
        k = T > T[0] + cut / 24; out = []
        for sh in ("lin", "quad", "cub"):
            a = fitb(T[k], Y[k], ld, sh); e = min(((fitb(T[k], Y[k], ld, sh, r), r) for r in R_), key=lambda q: q[0][2]) if sh != "cub" else None; out.append(f"{sh} {a[0]:.0f}+-{a[1]:.0f} chi2 {a[2]:.0f}" + (f"; {sh}+exp {e[0][0]:.0f}+-{e[0][1]:.0f} chi2 {e[0][2]:.0f} (rate {e[1]:.0f}/d, noise in 8-min bins {e[0][4]:.2f}x)" if e else ""))
        print(f"  first {cut} h cut, dof {a[3]}: " + " | ".join(out))
