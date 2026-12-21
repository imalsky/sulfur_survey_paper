"""Fixed-orbit depth fit (copy of records/.../red_drop/scripts/lcfit.py) extended to all five in-house MIRI visits."""
import json, glob
from pathlib import Path
import numpy as np
import batman
from scipy.optimize import minimize_scalar

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
VISITS = {
    "W39": dict(target="WASP-39b_MIRI_LRS", period=4.0552941, spots=[]),
    "H12": dict(target="HAT-P-12b_MIRI_LRS", period=3.2130598, spots=[]),
    "W80": dict(target="WASP-80b_MIRI_LRS", period=3.06785234, spots=[(59846.202213, 59846.207459), (59846.227504, 59846.255334)]),
    "H209": dict(target="HD209458b_MIRI_LRS", period=3.52474859, spots=[]),
    "W107": dict(target="WASP-107b_MIRI_LRS", period=5.7214742, spots=[]),
}
U_FIXED = (0.08, 0.10)
TRIM_S = 144.0

def s3file(key):
    return glob.glob(f"{PAPER}/data/inhouse_reductions/{VISITS[key]['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]

def orbit(key):
    v = VISITS[key]
    d = json.load(open(f"{PAPER}/data/inhouse_reductions/{v['target']}/orbit.json"))["detectors"]["mirimage"]
    return dict(t0=d["t0_bmjd"], a=d["a_rs"], inc=d["inc"], per=v["period"], rp=d["rp"],
                r1=d["baseline"]["r1"] if d["baseline"]["ramp"] else None, spots=v["spots"])

class Fitter:
    def __init__(self, t_bmjd, key, trim_s=TRIM_S):
        o = orbit(key); self.o = o
        keep = (t_bmjd - t_bmjd[0]) * 86400 >= trim_s - 1e-6
        for a, b in o["spots"]:
            keep &= ~((t_bmjd >= a) & (t_bmjd <= b))
        self.keep = keep; self.t = t_bmjd[keep]
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc = o["t0"], o["per"], o["rp"], o["a"], o["inc"]
        p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(U_FIXED), "quadratic"
        self.p = p; self.m = batman.TransitModel(p, self.t)
        tm = self.t - self.t.mean()
        cols = [np.ones_like(tm), tm]
        if o["r1"] is not None:
            cols.append(np.exp(-o["r1"] * (self.t - t_bmjd[0])))
        self.A = np.vstack(cols).T
    def transit(self, rp):
        self.p.rp = rp
        return self.m.light_curve(self.p)
    def chi2(self, rp, f, w):
        tr = self.transit(rp); A = self.A * tr[:, None]
        c, *_ = np.linalg.lstsq(A[w], f[w], rcond=None)
        r = f[w] - A[w] @ c
        return float(r @ r)
    def fit(self, flux, clip=5.0):
        f = np.asarray(flux, float)[self.keep]
        f = f / np.nanmedian(f)
        w = np.isfinite(f)
        for _ in range(3):
            res = minimize_scalar(lambda r: self.chi2(r, f, w), bounds=(0.05, 0.25), method="bounded", options=dict(xatol=1e-7))
            tr = self.transit(res.x); A = self.A * tr[:, None]
            c, *_ = np.linalg.lstsq(A[w], f[w], rcond=None)
            r = f - A @ c
            s = 1.4826 * np.nanmedian(np.abs(r[w] - np.nanmedian(r[w])))
            nw = np.isfinite(f) & (np.abs(r) < clip * s)
            if (nw == w).all(): break
            w = nw
        rp = res.x
        sig2 = np.nanvar(r[w]); h = 2e-4
        c0, cp, cm = self.chi2(rp, f, w), self.chi2(rp + h, f, w), self.chi2(rp - h, f, w)
        curv = (cp + cm - 2 * c0) / h**2 / sig2
        rp_err = np.sqrt(2.0 / curv) if curv > 0 else np.nan
        return rp**2 * 1e6, 2 * rp * rp_err * 1e6, float(np.sqrt(sig2) * 1e6)
