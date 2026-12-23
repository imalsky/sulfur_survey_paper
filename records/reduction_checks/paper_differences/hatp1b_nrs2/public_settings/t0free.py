"""Figure and our white curves with t0 (and then t0, a, inc) free, our LD, c0 + c1 t: fitted mid-times in seconds
and depths. Matched integrations as wl_compare.py."""
import sys
import batman
import numpy as np
from scipy.optimize import least_squares
for DET in ("nrs1", "nrs2"):
    sys.argv = ["x", DET, "1", "40"]
    g = {}
    exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/wl_compare.py").read().split("log = open")[0], g)
    t, f = g["white"](g["fl"].lcfile(DET))
    j, ok = g["match"](t)
    keep = ok & np.isfinite(f[j])
    T, A, B = g["tf"][keep], g["ff"][keep], f[j[keep]]
    O = g["ORB"]; U = g["U"]
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = O["t0"], O["per"], 0.118, O["a"], O["inc"], 0, 90, "quadratic", list(U)
    m = batman.TransitModel(p, T)
    tl = T - T.mean()
    def run(y, free):
        y = y / np.median(y)
        def model(x):
            p.rp, p.t0 = x[0], O["t0"] + (x[3] - 100.0) / 86400
            if free == "orbit":
                p.a, p.inc = x[4], x[5]
            else:
                p.a, p.inc = O["a"], O["inc"]
            return m.light_curve(p) * (x[1] + x[2] * tl)
        x0 = [0.118, np.median(y), 1e-4, 101.0] + ([O["a"], O["inc"]] if free == "orbit" else [])
        r = least_squares(lambda x: y - model(x), x0, x_scale="jac", diff_step=1e-3, xtol=1e-12, ftol=1e-12, gtol=1e-12)
        J = r.jac
        cov = np.linalg.inv(J.T @ J) * np.sum(r.fun**2) / (len(y) - len(x0))
        return r.x, np.sqrt(np.diag(cov))
    for free in ("t0", "orbit"):
        xa, ea = run(A, free); xb, eb = run(B, free)
        extra = f" a {xa[4]:.3f}/{xb[4]:.3f} inc {xa[5]:.3f}/{xb[5]:.3f}" if free == "orbit" else ""
        print(f"{DET} free {free}: dt0 fig {xa[3]-100:+.1f} +- {ea[3]:.1f} s, ours {xb[3]-100:+.1f} +- {eb[3]:.1f} s; "
              f"depth fig {xa[0]**2*1e6:.1f} ours {xb[0]**2*1e6:.1f} diff {(xa[0]**2-xb[0]**2)*1e6:+.1f}{extra}")
