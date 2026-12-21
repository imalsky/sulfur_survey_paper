"""Least-squares refits of a visit's Stage 4 pub light curves with Eureka! 1.4's Stage 5 model forms
(batman quadratic transit x (c0 + c1 (t - mean t) [+ c2 ...]) [x (1 + ypos y)(1 + ywidth sy)]).
Generalised from records/reduction_checks/WASP-107b_checks/f322w2_slope/fitlib.py and
HD209458b_checks/f444w_errors/fitlib.py; reads only. Clips use manual_clip slice semantics (zero-based, half-open)."""
import glob, json
import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"


def top(target):
    return f"{PAPER}/data/inhouse_reductions/{target}"


def our_orbit(target, per):
    d = json.load(open(f"{top(target)}/orbit.json"))["detectors"]["nrcalong"]
    return {"t0": d["t0_bmjd"], "per": per, "a": d["a_rs"], "inc": d["inc"], "ecc": 0.0, "w": 90.0}


def load(target):
    f = glob.glob(f"{top(target)}/nrcalong/Stage4_pub/S4_*/ap*/*_LCData.h5")
    assert len(f) == 1, f
    d = xr.open_dataset(f[0])
    flux, err, mask = d.data.values.copy(), d.err.values.copy(), d.mask.values.copy()
    flux[mask] = np.nan
    err[mask] = np.nan
    out = {"t": d.time.values.copy(), "flux": flux, "err": err, "wave_low": d.wave_low.values.copy(),
           "wave_hi": d.wave_hi.values.copy(), "ld_quad": d["exotic-ld_quad"].values.copy(),
           "y": d.centroid_y.values.copy(), "sy": d.centroid_sy.values.copy(), "file": f[0]}
    d.close()
    return out


def production(target):
    rows = []
    for f in glob.glob(f"{top(target)}/nrcalong/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp, lo, hi = t.loc["rp", "50th"], t.loc["rp", "16th"], t.loc["rp", "84th"]
        rows.append({"ch": ch, "d": rp**2 * 1e6, "e": 2 * rp * 0.5 * (hi - lo) * 1e6})
    return pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)


def q_to_u(q1, q2):
    s = np.sqrt(q1)
    return 2 * s * q2, s * (1 - 2 * q2)


def u_to_q(u1, u2):
    tot = u1 + u2
    return tot**2, u1 / (2 * tot)


class Fitter:
    def __init__(self, lc, ch, u, orbit, clips, ypos=False, ywidth=False, quad=False):
        nint = len(lc["t"])
        k = np.ones(nint, bool)
        for a, b in clips:
            k[a:b] = False
        good = k & np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch])
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - lc["t"][k].mean()
        self.quad = quad
        self.y = (lc["y"] - lc["y"][k].mean())[good] if ypos else None
        self.sy = (lc["sy"] - lc["sy"][k].mean())[good] if ywidth else None
        self.u = np.array(u, float)
        self.p = batman.TransitParams()
        for key in ("t0", "per", "a", "inc", "ecc", "w"):
            setattr(self.p, key, orbit[key])
        self.p.rp, self.p.limb_dark, self.p.u = 0.12, "quadratic", list(self.u)
        self.m = batman.TransitModel(self.p, self.t)

    def model(self, v):
        self.p.rp = v["rp"]
        if "q1" in v:
            self.p.u = list(q_to_u(v["q1"], v["q2"]))
        s = v["c0"] + v["c1"] * self.tl
        if self.quad:
            s = s + v["c2"] * self.tl**2
        if self.y is not None:
            s = s * (1 + v["ypos"] * self.y)
        if self.sy is not None:
            s = s * (1 + v["ywidth"] * self.sy)
        return self.m.light_curve(self.p) * s

    def fit(self, rp0, fit_q=False):
        names = ["rp", "c0", "c1"] + (["c2"] if self.quad else []) + (["ypos"] if self.y is not None else []) \
            + (["ywidth"] if self.sy is not None else []) + (["q1", "q2"] if fit_q else [])
        q0 = np.clip(u_to_q(*self.u), 1e-3, 1 - 1e-3)
        x0 = {"rp": rp0, "c0": 1.0, "c1": 0.0, "c2": 0.0, "ypos": 0.0, "ywidth": 0.0, "q1": q0[0], "q2": q0[1]}
        lo = {"rp": 0.03, "c0": 0.9, "c1": -1, "c2": -10, "ypos": -10, "ywidth": -10, "q1": 0, "q2": 0}
        hi = {"rp": 0.3, "c0": 1.1, "c1": 1, "c2": 10, "ypos": 10, "ywidth": 10, "q1": 1, "q2": 1}
        r = least_squares(lambda x: (self.f - self.model(dict(zip(names, x)))) / self.e, [x0[k] for k in names],
                          bounds=([lo[k] for k in names], [hi[k] for k in names]), x_scale="jac",
                          xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=20000)
        v = dict(zip(names, r.x))
        v["chi2"], v["n"] = float(np.sum(r.fun**2)), len(self.f)
        return v


def bar_offset(d, d_pub, e_ours, e_pub):
    w = 1 / (e_ours**2 + e_pub**2)
    return float(np.sum(w * (d - d_pub)) / np.sum(w))


def report(name, d, base, d_pub, e_ours, e_pub, tab_off, tab_err):
    w = 1 / (e_ours**2 + e_pub**2)
    ch = d - base
    delta = float(np.sum(w * ch) / np.sum(w))
    derr = float(np.std(ch, ddof=1) / np.sqrt(len(ch)))
    return dict(case=name, case_offset=bar_offset(d, d_pub, e_ours, e_pub), delta=delta, delta_err=derr,
                remainder=tab_off + delta, remainder_err=tab_err, median_diff=float(np.median(d - d_pub)))
