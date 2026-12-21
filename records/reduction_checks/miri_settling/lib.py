"""Least-squares copy of the production MIRI Stage 5 model (batman quadratic x (c0 + c1 t) x (1 + r0 exp(-r1 t'))),
on the Stage4_sci light curves, with the start-of-visit treatment as a variable.

Ramp arms are profiled over a fixed r1 grid in the production bounds (5-100 per day) and combined with
likelihood x Laplace weights (uniform prior in r1), which stands in for the emcee marginal over r1.
The orbit is held at the production white-light values unless `orbit` is given.
"""
import glob
import json
import re

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
VISITS = ["HAT-P-12b", "HD209458b", "WASP-107b", "WASP-39b", "WASP-80b"]
R1_GRID = np.geomspace(5.0, 100.0, 21)       # production bounds, per day
R1_WIDE = np.geomspace(1.0, 3000.0, 41)      # white-light characterisation only


def read_epf(path):
    p = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if not line:
            continue
        f = line.split()
        try:
            p[f[0]] = float(f[1])
        except ValueError:
            p[f[0]] = f[1]
    return p


def load(planet):
    top = f"{PAPER}/data/inhouse_reductions/{planet}_MIRI_LRS"
    lc = glob.glob(f"{top}/mirimage/Stage4_sci/*/*/*LCData.h5")
    assert len(lc) == 1, lc
    d = xr.open_dataset(lc[0])
    s5 = sorted(glob.glob(f"{top}/mirimage/Stage5_sci/chunk*/S5_*/ap*"))
    epf = read_epf(s5[0] + "/S5_fit_par.epf")
    ecf = open(glob.glob(s5[0] + "/*.ecf")[0]).read()
    clip = eval(re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M).group(1))
    funcs = [x.strip() for x in re.search(r"^run_myfuncs\s+\[(.*?)\]", ecf, re.M).group(1).split(",")]
    em = {}
    for d5 in s5:
        for f in glob.glob(d5 + "/S5_emcee_fitparams_ch*.csv"):
            ch = int(re.search(r"_ch(\d+)\.csv", f).group(1))
            em[ch] = pd.read_csv(f).set_index("Parameter")["50th"]
    em = pd.DataFrame(em).T.sort_index()
    spec = pd.read_csv(f"{top}/spectrum/MIRI_LRS_MIRIMAGE_R100.csv")
    rp = spec["rp/rs"].to_numpy()
    rperr = 0.5 * (spec["rp/rs_err_low"] + spec["rp/rs_err_hih"]).to_numpy()
    toff = epf["time_offset"]
    orb = dict(t0=epf["t0"] + toff, per=epf["per"], a=epf["a"], inc=epf["inc"], ecc=epf["ecc"], w=epf["w"])
    o = json.load(open(f"{top}/orbit.json"))["detectors"]["mirimage"]
    t = d.time.values.astype(float)
    assert np.nanmedian(t) > 1e4
    assert np.allclose(spec.wave.to_numpy(), d.wavelength.values), "spectrum and LCData bins differ"
    return dict(planet=planet, d=d, t=t, clip=clip, ramp="expramp" in funcs, orb=orb, em=em,
                ld=d["exotic-ld_quad"].values, ldw=d["exotic-ld_quad_white"].values[0], wave=d.wavelength.values,
                depth_sci=rp**2, err_sci=2 * rp * rperr, white=o, dt_s=float(np.median(np.diff(t)) * 86400))


def clip_list(L, cut):
    """Production clip list with only the start entry replaced by [0, cut] (spot windows kept)."""
    rest = [c for c in L["clip"] if c[0] != 0]
    return ([[0, cut]] if cut > 0 else []) + rest


def series(L, ch, cut):
    """Flux, error, time of one channel (ch=None: white light) after the clip and the masks."""
    d, t = L["d"], L["t"]
    if ch is None:
        f, e, m = d.flux_white.values, d.err_white.values, d.mask_white.values
    else:
        f, e, m = d.data.values[ch], d.err.values[ch], d.mask.values[ch]
    f, e = f.astype(float), e.astype(float)
    keep = ~m.astype(bool) & np.isfinite(f) & np.isfinite(e)
    idx = np.arange(len(t))
    for a, b in clip_list(L, cut):
        keep &= ~((idx >= a) & (idx < b))
    tt = t[keep]
    norm = np.median(f[keep])
    return tt, f[keep] / norm, e[keep] / norm


class Fitter:
    def __init__(self, L, ch, cut, orbit=None):
        self.t, self.f, self.e = series(L, ch, cut)
        o = {**L["orb"], **(orbit or {})}
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0"], o["per"], 0.12, o["a"], o["inc"], o["ecc"], o["w"]
        p.limb_dark = "quadratic"
        p.u = list(L["ldw"] if ch is None else L["ld"][ch])
        self.p, self.bm = p, batman.TransitModel(p, self.t)
        self.tl = self.t - self.t.mean()
        self.ts = self.t - self.t[0]
        self.n = len(self.t)

    def model(self, x, r1=None):
        self.p.rp = x[0]
        s = x[1] + x[2] * self.tl
        if r1 is not None:
            s = s * (1 + x[3] * np.exp(-r1 * self.ts))
        return self.bm.light_curve(self.p) * s

    def fit(self, r1=None, x0=None):
        x0 = list(x0) if x0 is not None else [0.12, 1.0, 0.0] + ([0.0] if r1 is not None else [])
        lo = [0.01, 0.5, -1.0] + ([-0.05] if r1 is not None else [])
        hi = [0.5, 1.5, 1.0] + ([0.05] if r1 is not None else [])
        x0 = np.clip(x0, np.array(lo) + 1e-9, np.array(hi) - 1e-9)
        r = least_squares(lambda x: (self.f - self.model(x, r1)) / self.e, x0, bounds=(lo, hi), x_scale="jac",
                          xtol=1e-12, ftol=1e-12, gtol=1e-12)
        chi2 = float(np.sum(r.fun**2))
        cov = np.linalg.inv(r.jac.T @ r.jac)  # in units of the input errors
        return dict(x=r.x, chi2=chi2, cov=cov, resid=self.f - self.model(r.x, r1))

    def noramp(self):
        r = self.fit()
        k = 3
        s2 = r["chi2"] / (self.n - k)
        rp = r["x"][0]
        return dict(depth=rp**2, err=2 * rp * np.sqrt(r["cov"][0, 0] * s2), chi2=r["chi2"], n=self.n, k=k,
                    s2=s2, resid=r["resid"], r1=np.nan, r0=np.nan, w_edge_lo=np.nan, w_edge_hi=np.nan)

    def ramp(self, grid=R1_GRID):
        prof, x0 = [], None
        for r1 in grid[::-1]:  # from fast to slow, warm start
            r = self.fit(r1, x0)
            # a second start from r0 = 0 guards against a local minimum
            r2 = self.fit(r1, [r["x"][0], r["x"][1], r["x"][2], 0.0])
            if r2["chi2"] < r["chi2"] - 1e-9:
                r = r2
            x0 = r["x"]
            prof.append((r1, r))
        prof = prof[::-1]
        chi2 = np.array([r["chi2"] for _, r in prof])
        k = 5
        s2 = chi2.min() / (self.n - k)
        logdet = np.array([np.linalg.slogdet(r["cov"] * s2)[1] for _, r in prof])
        lw = -0.5 * (chi2 - chi2.min()) / s2 + 0.5 * logdet + np.log(grid)  # uniform prior in r1, log grid
        w = np.exp(lw - lw.max())
        w /= w.sum()
        rp = np.array([r["x"][0] for _, r in prof])
        dep = rp**2
        var = np.array([(2 * r["x"][0]) ** 2 * r["cov"][0, 0] * s2 for _, r in prof])
        mean = float(np.sum(w * dep))
        err = float(np.sqrt(np.sum(w * (var + dep**2)) - mean**2))
        ib = int(np.argmin(chi2))
        return dict(depth=mean, err=err, chi2=float(chi2.min()), n=self.n, k=k, s2=s2, resid=prof[ib][1]["resid"],
                    r1=float(grid[ib]), r0=float(prof[ib][1]["x"][3]), r1_mean=float(np.exp(np.sum(w * np.log(grid)))),
                    w_edge_lo=float(w[0]), w_edge_hi=float(w[-1]), depth_best=float(dep[ib]))


def fit_one(L, ch, cut, ramp, orbit=None):
    F = Fitter(L, ch, cut, orbit)
    return F.ramp() if ramp else F.noramp()


def white_orbit_fit(L, cut, ramp, r1=None):
    """Free t0, a/R*, inc on the white light (ramp at a fixed r1 if ramp): for the orbit bound only."""
    t, f, e = series(L, None, cut)
    o = L["orb"]
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0"], o["per"], 0.12, o["a"], o["inc"], o["ecc"], o["w"]
    p.limb_dark, p.u = "quadratic", list(L["ldw"])
    bm = batman.TransitModel(p, t)
    tl, ts = t - t.mean(), t - t[0]

    def model(x):
        p.t0, p.a, p.inc, p.rp = x[0], x[1], x[2], x[3]
        s = x[4] + x[5] * tl
        if ramp:
            s = s * (1 + x[6] * np.exp(-r1 * ts))
        return bm.light_curve(p) * s

    x0 = [o["t0"], o["a"], o["inc"], np.sqrt(np.median(L["depth_sci"])), 1.0, 0.0] + ([0.0] if ramp else [])
    lo = [o["t0"] - 0.05, 3, 75, 0.01, 0.5, -1] + ([-0.05] if ramp else [])
    hi = [o["t0"] + 0.05, 40, 90, 0.5, 1.5, 1] + ([0.05] if ramp else [])
    r = least_squares(lambda x: (f - model(x)) / e, x0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12)
    return dict(t0=r.x[0], a=r.x[1], inc=r.x[2])
