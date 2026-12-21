"""Least-squares copy of the production Stage 5 channel model (batman quadratic x polynomial x expramp) on Stage 4 pub LCData."""
import glob
import re
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
OUT = Path(PAPER + "/scratch/depth_offsets/miri")


def read_epf(path):
    p = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if not line:
            continue
        f = line.split()
        try:
            p[f[0]] = (float(f[1]), f[2].strip("'"), [float(x) for x in f[3:5]])
        except ValueError:
            p[f[0]] = (f[1].strip("'"), f[2].strip("'") if len(f) > 2 else None, None)
    return p


def load(target):
    top = f"{PAPER}/data/inhouse_reductions/{target}/mirimage"
    lc = glob.glob(f"{top}/Stage4_pub/*/*/*LCData.h5")
    assert len(lc) == 1, lc
    d = xr.open_dataset(lc[0])
    s5 = sorted(glob.glob(f"{top}/Stage5_pub/chunk*/S5_*/ap*"))
    epf = read_epf(glob.glob(s5[0] + "/S5_fit_par.epf")[0])
    ecf = open(glob.glob(s5[0] + "/*.ecf")[0]).read()
    clip = eval(re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M).group(1))
    funcs = re.search(r"^run_myfuncs\s+\[(.*?)\]", ecf, re.M).group(1).split(",")
    em = {}
    for d5 in s5:
        for f in glob.glob(d5 + "/S5_emcee_fitparams_ch*.csv"):
            ch = int(re.search(r"_ch(\d+)\.csv", f).group(1))
            em[ch] = pd.read_csv(f).set_index("Parameter")["50th"]
    em = pd.DataFrame(em).T.sort_index()
    toff = epf["time_offset"][0]
    orb = dict(t0=epf["t0"][0] + toff, per=epf["per"][0], a=epf["a"][0], inc=epf["inc"][0],
               ecc=epf["ecc"][0], w=epf["w"][0])
    return dict(d=d, clip=clip, ramp="expramp" in [x.strip() for x in funcs], orb=orb, em=em,
                ld=d["exotic-ld_quad"].values, wave=d.wavelength.values, epf=epf)


def fit_channel(L, ch, orb=None, ld=None, cut=None, ramp=None, r0r1=None, quad=False):
    """ramp: None (production setting), 'free', 'fixed' (at the emcee medians, or r0r1), 'none'."""
    d = L["d"]
    o = {**L["orb"], **(orb or {})}
    t = d.time.values.astype(float)
    if np.nanmedian(t) < 1e4:  # relative time axis
        t = t + L["epf"]["time_offset"][0]
    f = d.data.values[ch].astype(float)
    e = d.err.values[ch].astype(float)
    keep = ~d.mask.values[ch] & np.isfinite(f) & np.isfinite(e)
    idx = np.arange(len(t))
    clipped = np.zeros(len(t), bool)
    for a, b in (L["clip"] if cut is None else [[0, cut]]):
        clipped[(idx >= a) & (idx < b)] = True
    first = t[~clipped][0]
    keep &= ~clipped
    t, f, e = t[keep], f[keep], e[keep]
    norm = np.median(f)
    f, e = f / norm, e / norm
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0"], o["per"], 0.12, o["a"], o["inc"], o["ecc"], o["w"]
    p.limb_dark = "quadratic"
    p.u = list(L["ld"][ch] if ld is None else ld[ch])
    bm = batman.TransitModel(p, t)
    tl = t - t.mean()
    ts = t - first
    mode = ramp or ("free" if L["ramp"] else "none")
    if mode == "fixed":
        r0f, r1f = r0r1[ch] if r0r1 is not None else (L["em"].loc[ch, "r0"], L["em"].loc[ch, "r1"])

    def model(x):
        p.rp = x[0]
        s = x[1] + x[2] * tl + (x[3] * tl**2 if quad else 0)
        k = 4 if quad else 3
        if mode == "free":
            s = s * (1 + x[k] * np.exp(-x[k + 1] * ts))
        elif mode == "fixed":
            s = s * (1 + r0f * np.exp(-r1f * ts))
        return bm.light_curve(p) * s

    x0 = [float(L["em"].loc[ch, "rp"]) if "rp" in L["em"] else 0.12, 1.0, 0.0] + ([0.0] if quad else [])
    lo = [0.01, 0.5, -1.0] + ([-1.0] if quad else [])
    hi = [0.5, 1.5, 1.0] + ([1.0] if quad else [])
    if mode == "free":
        x0 += [float(L["em"].loc[ch, "r0"]), float(L["em"].loc[ch, "r1"])]
        lo += [-0.05, 5.0]
        hi += [0.05, 100.0]
    r = least_squares(lambda x: (f - model(x)) / e, x0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
    cov = np.linalg.inv(r.jac.T @ r.jac) * np.sum(r.fun**2) / (len(f) - len(x0))
    return dict(depth=r.x[0] ** 2, err=2 * r.x[0] * np.sqrt(cov[0, 0]), rp=r.x[0], n=len(f),
                r1=(r.x[-1] if mode == "free" else np.nan))


def run(L, **kw):
    return pd.DataFrame([fit_channel(L, ch, **kw) for ch in range(len(L["wave"]))])


def offset_change(base, depth_var, depth_ctrl):
    """Offset of a variant on the production bar weights: production depth + (variant - control) per bin."""
    delta = (np.asarray(depth_var) - np.asarray(depth_ctrl)) * 1e6
    w = base.w.to_numpy()
    new = base.diff_ppm.to_numpy() + delta
    off = float(np.sum(w * new) / np.sum(w))
    off0 = float(np.sum(w * base.diff_ppm) / np.sum(w))
    return dict(offset=off, change=off - off0, change_err=float(np.std(delta, ddof=1) / np.sqrt(len(delta))),
                median_delta=float(np.median(delta)), median_new_diff=float(np.median(new)))
