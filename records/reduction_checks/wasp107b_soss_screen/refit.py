"""Least-squares white-light refits of WASP-107b SOSS (scratch): fixed vs free quadratic limb darkening,
and the residual step statistic of each (the frozen white_fit.py step_sigma)."""

import sys

import batman
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/c02a19f/code/reduction_pipeline")
from white_fit import step_sigma  # noqa: E402

P = 5.7214875
LD = {"order1": (0.24446962796786012, 0.2523328568192145), "order2": (0.5553026344710241, 0.12076558340673028)}
d = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step/resid.npz")
import glob  # noqa: E402
from astropy.table import Table  # noqa: E402

TOP = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_SOSS"


def model(p, t, ld):
    t0, rp, a, inc, c0, c1 = p[:6]
    u = list(p[6:8]) if ld is None else list(ld)
    pm = batman.TransitParams()
    pm.t0, pm.per, pm.rp, pm.a, pm.inc, pm.ecc, pm.w = t0, P, rp, a, inc, 0.0, 90.0
    pm.limb_dark, pm.u = "quadratic", u
    m = batman.TransitModel(pm, t)
    return m.light_curve(pm) * (c0 + c1 * (t - t.mean()))


def contacts(t0, a, inc, rp):
    b = a * np.cos(np.radians(inc))
    dur = [P / np.pi * np.arcsin(np.sqrt(k**2 - b**2) / (a * np.sin(np.radians(inc)))) for k in (1 + rp, 1 - rp)]
    return t0 - dur[0] / 2, t0 - dur[1] / 2, t0 + dur[1] / 2, t0 + dur[0] / 2


def report(tag, t, y, p, ld):
    r = y - model(p, t, ld)
    s = step_sigma(r)
    i = int(np.nanargmax(s))
    c = contacts(p[0], p[2], p[3], p[1])
    print(
        f"  {tag}: t0={p[0]:.6f} rp={p[1]:.5f} a={p[2]:.3f} inc={p[3]:.3f} b={p[2] * np.cos(np.radians(p[3])):.3f}"
        + (f" u1={p[6]:.3f} u2={p[7]:.3f}" if ld is None else "")
        + f" rms={np.std(r) * 1e6:.1f} ppm chi2/pt(rms-normalised)={np.sum(r**2):.4e}"
    )
    print(f"     contacts T1..T4 (BMJD-60106) {c[0]:.5f} {c[1]:.5f} {c[2]:.5f} {c[3]:.5f}")
    print(
        f"     max step sigma {s[i]:.2f} at t={t[i]:.5f} ({(t[i] - p[0]) * 24:+.3f} h; T2 is {(c[1] - p[0]) * 24:+.3f} h)"
    )
    return r


for det in ("order1", "order2"):
    f = glob.glob(f"{TOP}/{det}/Stage5_white/S5_*/ap0_bg0/S5_*_Table_Save_white.txt")[0]
    tab = Table.read(f, format="ascii.ecsv")
    t = np.asarray(tab["time"], float)
    y = np.ma.filled(np.ma.asarray(tab["lcdata"], dtype=float), np.nan)
    m_e = np.asarray(tab["model"], float)
    ok = np.isfinite(y)
    t, y, m_e = t[ok], y[ok], m_e[ok]
    print(det, f"n={t.size}")
    p0 = [1.00587, 0.144, 18.0, 89.59, 1.0085, 0.0002]
    fx = least_squares(lambda p: y - model(p, t, LD[det]), p0, x_scale="jac")
    rf = report("fixed LD (ExoTiC-LD)", t, y, fx.x, LD[det])
    print(
        f"     max |our fixed-LD model - Eureka model| = {np.max(np.abs(model(fx.x, t, LD[det]) - m_e)) * 1e6:.1f} ppm"
    )
    fr = least_squares(lambda p: y - model(p, t, None), list(fx.x) + list(LD[det]), x_scale="jac")
    rr = report("free LD", t, y, fr.x, None)
    n = t.size
    for tag, res, k in (("fixed", rf, 6), ("free", rr, 8)):
        bic = n * np.log(np.sum(res**2) / n) + k * np.log(n)
        print(f"     BIC({tag}) = {bic:.1f}")
    # Krishnamurthy et al. order-1 fit-free (juliet, free LD); no spot window: how much of the step stays
    np.save(
        f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_soss_step/resid_freeLD_{det}.npy",
        np.vstack([t, rf, rr]),
    )
