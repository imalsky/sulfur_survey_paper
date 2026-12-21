"""Is the HAT-P-12b settling an exponential, or a slow curvature? Quadratic-in-time baseline (no ramp) against the
production ramp, same points (production cut), white light and channels."""
import numpy as np
from scipy.optimize import least_squares
from lib import VISITS, Fitter, load, fit_one


def quad(F):
    def model(x):
        F.p.rp = x[0]
        return F.bm.light_curve(F.p) * (x[1] + x[2] * F.tl + x[3] * F.tl**2)
    r = least_squares(lambda x: (F.f - model(x)) / F.e, [0.12, 1, 0, 0], x_scale="jac", xtol=1e-12, ftol=1e-12)
    chi2 = float(np.sum(r.fun**2)); s2 = chi2 / (F.n - 4)
    cov = np.linalg.inv(r.jac.T @ r.jac)
    return r.x[0]**2, 2 * r.x[0] * np.sqrt(cov[0, 0] * s2), chi2


def bic(c, n, k):
    return n * np.log(c / n) + k * np.log(n)


for p in VISITS:
    L = load(p)
    cut = [c for c in L["clip"] if c[0] == 0][0][1]
    F = Fitter(L, None, cut)
    rw, nw = F.ramp(), F.noramp()
    qd, qe, qc = quad(F)
    print(f"{p} cut {cut}: white BIC quad-ramp {bic(qc,F.n,4)-bic(rw['chi2'],F.n,5):+.1f}, quad-linear "
          f"{bic(qc,F.n,4)-bic(nw['chi2'],F.n,3):+.1f}; depth ramp {rw['depth']*1e6:.0f} quad {qd*1e6:.0f} lin {nw['depth']*1e6:.0f}")
    ctrl = np.array([fit_one(L, c, cut, L["ramp"])["depth"] for c in range(20)]) * 1e6
    q = np.array([quad(Fitter(L, c, cut))[0] for c in range(20)]) * 1e6
    d = q - ctrl; x = L["wave"] - 7.5; w = 1 / (L["err_sci"] * 1e6) ** 2
    A = np.vander(x, 2, increasing=True); pr = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * d))
    print(f"   channels quad - production: offset {pr[0]:+.0f} ppm slope {pr[1]:+.1f} ppm/um; per bin "
          f"{np.round(d).astype(int).tolist()}")
