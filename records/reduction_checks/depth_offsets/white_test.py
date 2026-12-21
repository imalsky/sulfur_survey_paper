"""Does our white-light orbit differ from the paper's because of the limb darkening held in the white-light fit?

Fit our white light curve (Stage 4 pub LCData flux_white) with orbit (a/R*, inc, t0), rp, line and steps free,
once with our white coefficients (exotic-ld_quad_white; must return orbit.json) and once with the paper's white
coefficients. Then refit the channels with each resulting orbit (our channel LD held) to get the depth change.
usage: white_test.py TARGET DET U1 U2 PAPER_A PAPER_INC
"""

import sys

import batman
import h5py
import glob
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402


def white_fit(t, f, e, mask, o, u, steps, clip):
    good = np.isfinite(f) & np.logical_not(mask)
    for a, b in clip:
        good[a:b] = False
    t, f, e = t[good], f[good] / np.median(f[good]), e[good] / np.median(f[good])
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u, q.rp = o["t0"], o["per"], o["a"], o["inc"], 0, 90, "quadratic", list(u), 0.1
    m = batman.TransitModel(q, t)
    tm = t.mean()

    def r(p):
        q.rp, q.a, q.inc, q.t0 = p[0], p[1], p[2], p[3]
        lc = m.light_curve(q) * (p[4] + p[5] * (t - tm))
        for k, ts in enumerate(steps):
            lc = lc * np.where(t > ts, 1 + p[6 + k], 1.0)
        return (lc - f) / e

    s = least_squares(r, [0.12, o["a"], o["inc"], o["t0"], 1.0, 0.0] + [0.0] * len(steps),
                      x_scale=[1e-3, 1e-2, 1e-2, 1e-5, 1e-4, 1e-4] + [1e-4] * len(steps), xtol=1e-12, ftol=1e-12)
    return dict(t0=s.x[3], per=o["per"], a=s.x[1], inc=s.x[2]), s.x[0] ** 2


def main():
    target, det = sys.argv[1], sys.argv[2]
    u_p = (float(sys.argv[3]), float(sys.argv[4]))
    pa, pinc = float(sys.argv[5]), float(sys.argv[6])
    v = L.our_visit(target, det)
    lcf = glob.glob(str(L.R.topdir_of(target) / det / "Stage4_pub" / "S4_*" / "ap*" / "*LCData.h5"))[0]
    with h5py.File(lcf) as h:
        t = h["time"][()].astype(float)
        fw, ew = h["flux_white"][()].astype(float).ravel(), h["err_white"][()].astype(float).ravel()
        mw = h["mask_white"][()].astype(bool).ravel()
        uw = h["exotic-ld_quad_white"][()].astype(float).ravel()[:2]
    o_ours, d_ours = white_fit(t, fw, ew, mw, v["orbit"], uw, v["steps"], v["clip"])
    o_pap, d_pap = white_fit(t, fw, ew, mw, v["orbit"], u_p, v["steps"], v["clip"])
    b = lambda o: o["a"] * np.cos(np.radians(o["inc"]))  # noqa: E731
    print(f"{target} {det}: white LD ours {uw.round(4)} paper {u_p}")
    print(f"  orbit.json             a {v['orbit']['a']:.4f} inc {v['orbit']['inc']:.4f} b {b(v['orbit']):.4f}")
    print(f"  lsq, our white LD      a {o_ours['a']:.4f} inc {o_ours['inc']:.4f} b {b(o_ours):.4f} depth {d_ours*1e6:.1f}")
    print(f"  lsq, paper white LD    a {o_pap['a']:.4f} inc {o_pap['inc']:.4f} b {b(o_pap):.4f} depth {d_pap*1e6:.1f}")
    print(f"  paper orbit            a {pa:.4f} inc {pinc:.4f} b {pa*np.cos(np.radians(pinc)):.4f}")
    kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
    a = (v["time"], v["flux"], v["err"], v["mask"])
    d1 = L.fit_all(*a, o_ours, v["ld"], **kw)[0]
    d2 = L.fit_all(*a, o_pap, v["ld"], **kw)[0]
    dm, de = L.delta(d2, d1, v["e_ours"], v["e_pub"])
    print(f"  channel depths (our channel LD), orbit from paper-LD white fit minus orbit from our-LD white fit: "
          f"{dm:+.1f} +- {de:.1f} ppm")


if __name__ == "__main__":
    main()
