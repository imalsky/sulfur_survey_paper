"""White-light F322W2: covariance of (a, i) with LD and t0 free (linear regime), scaled to Table 1's sigmas; then the channel depth factor with that
correlated prior (linear regime, unbounded LD) against fixed orbit."""
from lib import *
L = load("322prod"); L["f"] = np.nansum(L["f"], 0)[None] ; L["e"] = np.sqrt(np.nansum(L["e"]**2, 0))[None]; L["ld"] = L["ld"].mean(0)[None]
c = Ch(L, 0); print("white scatter ppm", c.sig1 * 1e6, "sm", c.sm)
def B(c):
    u = c.u0; g = lambda **k: c.tr(**{**dict(rp=.12, u=u), **k}); d = lambda k, h, x0: (g(**{k: x0 + h}) - g(**{k: x0 - h})) / 2 / h; e = np.eye(2) * .02
    return np.stack([d("rp", 1e-3, .12), g(), g() * c.tl, (g(u=u + e[0]) - g(u=u - e[0])) / .04, (g(u=u + e[1]) - g(u=u - e[1])) / .04, d("a", .02, 8.84), d("inc", .02, 86.74), d("dt0", 3e-4, 0.)], 1)
A = B(c) / c.sig[:, None]; C = np.linalg.inv(A.T @ A); s = np.sqrt(np.diag(C)); rho = C[5, 6] / s[5] / s[6]
print("white: sigma a %.4f, i %.4f, t0 %.6f, rho(a,i) %.4f; depth err %.1f" % (s[5], s[6], s[7], rho, 2 * .12e6 * s[0]))
sc = np.array([.02, .04]); 
for key in ("444xue", "322prod"):
    M = load(key)
    for ch in (0, len(M["lo"]) // 2, len(M["lo"]) - 1):
        q = Ch(M, ch); A = B(q)[:, :7] / q.sig[:, None]; F = A.T @ A
        e0 = np.linalg.inv(F[:5, :5])[0, 0]**.5
        for nm, cv in (("own cov", C[5:7, 5:7]), ("Table1 sig, rho", np.array([[1, rho], [rho, 1]]) * np.outer(sc, sc))):
            G = F.copy(); G[5:7, 5:7] += np.linalg.inv(cv); e = np.linalg.inv(G)[0, 0]**.5; print(key, ch, nm, "factor %.3f" % (e / e0))
np.save("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/xue_errors/logs/rho.npy", rho)
